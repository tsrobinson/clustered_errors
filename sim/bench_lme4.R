#!/usr/bin/env Rscript
# Task 5a: Benchmark C4 (sigma_tau^2 and T) against R lme4 random-slope mixed model.
# Fits lmer(Y ~ D + (1 + D | resp), REML = TRUE) and LRT vs random-intercept-only
# model lmer(Y ~ D + (1 | resp), REML = FALSE) with 50:50 chi^2_1:chi^2_2 boundary-
# corrected p-value (Self & Liang 1987; Stram & Lee 1994) AND standard chi^2_2 p-value.
#
# Supports chunked parallel worker sharding via VMPARALLEL_* environment variables
# (exact moment aggregation across chunks in --reduce-shards) so every cell runs
# at >= 5,000 replications deterministically, plus standalone single-command execution.

suppressPackageStartupMessages({
  library(lme4)
})

args <- commandArgs(trailingOnly = TRUE)
mode <- "run"
n_reps <- 5000L
chunks_per_cell <- 4L
reduce_dir <- NULL
out_file <- "sim/results/benchmarks_lme4.csv"
parallel_flag <- FALSE

i <- 1L
while (i <= length(args)) {
  if (args[i] == "--reps") {
    n_reps <- as.integer(args[i + 1L]); i <- i + 2L
  } else if (args[i] == "--chunks-per-cell") {
    chunks_per_cell <- as.integer(args[i + 1L]); i <- i + 2L
  } else if (args[i] == "--parallel") {
    parallel_flag <- TRUE; i <- i + 1L
  } else if (args[i] == "--reduce-shards") {
    mode <- "reduce"; reduce_dir <- args[i + 1L]; i <- i + 2L
  } else if (args[i] == "--out") {
    out_file <- args[i + 1L]; i <- i + 2L
  } else {
    i <- i + 1L
  }
}

# Focused 16-cell benchmark grid covering null size (Gaussian + heteroskedastic within-noise),
# moderate heterogeneity power/RMSE/singularity (J=5,10), and strong non-Gaussian heterogeneity:
build_grid <- function() {
  rows <- list(
    # Null size control: standard vs heteroskedastic within-respondent noise (6 cells)
    data.frame(N = 500L, J = 3L,  sigma_tau = 0.00, dgp = "normal",       stringsAsFactors = FALSE),
    data.frame(N = 500L, J = 5L,  sigma_tau = 0.00, dgp = "normal",       stringsAsFactors = FALSE),
    data.frame(N = 500L, J = 10L, sigma_tau = 0.00, dgp = "normal",       stringsAsFactors = FALSE),
    data.frame(N = 500L, J = 3L,  sigma_tau = 0.00, dgp = "within_noise", stringsAsFactors = FALSE),
    data.frame(N = 500L, J = 5L,  sigma_tau = 0.00, dgp = "within_noise", stringsAsFactors = FALSE),
    data.frame(N = 500L, J = 10L, sigma_tau = 0.00, dgp = "within_noise", stringsAsFactors = FALSE),
    # Moderate heterogeneity (sigma_tau = 0.25): normal, skewed, within_noise at J=5 and J=10 (6 cells)
    data.frame(N = 500L, J = 5L,  sigma_tau = 0.25, dgp = "normal",       stringsAsFactors = FALSE),
    data.frame(N = 500L, J = 5L,  sigma_tau = 0.25, dgp = "skewed",       stringsAsFactors = FALSE),
    data.frame(N = 500L, J = 5L,  sigma_tau = 0.25, dgp = "within_noise", stringsAsFactors = FALSE),
    data.frame(N = 500L, J = 10L, sigma_tau = 0.25, dgp = "normal",       stringsAsFactors = FALSE),
    data.frame(N = 500L, J = 10L, sigma_tau = 0.25, dgp = "skewed",       stringsAsFactors = FALSE),
    data.frame(N = 500L, J = 10L, sigma_tau = 0.25, dgp = "within_noise", stringsAsFactors = FALSE),
    # Strong heterogeneity (sigma_tau = 0.50) at J=5 across 4 DGPs (4 cells)
    data.frame(N = 500L, J = 5L,  sigma_tau = 0.50, dgp = "normal",       stringsAsFactors = FALSE),
    data.frame(N = 500L, J = 5L,  sigma_tau = 0.50, dgp = "two_point",    stringsAsFactors = FALSE),
    data.frame(N = 500L, J = 5L,  sigma_tau = 0.50, dgp = "skewed",       stringsAsFactors = FALSE),
    data.frame(N = 500L, J = 5L,  sigma_tau = 0.50, dgp = "within_noise", stringsAsFactors = FALSE)
  )
  df <- do.call(rbind, rows)
  rownames(df) <- NULL
  df
}

aggregate_chunks <- function(raw) {
  keys <- unique(raw[, c("N", "J", "sigma_tau", "dgp")])
  out_list <- lapply(seq_len(nrow(keys)), function(k) {
    sub <- raw[raw$N == keys$N[k] & raw$J == keys$J[k] &
               raw$sigma_tau == keys$sigma_tau[k] & raw$dgp == keys$dgp[k], ]
    true_sig_sq <- keys$sigma_tau[k]^2
    n_tot <- sum(sub$n_reps)
    c4_mean <- sum(sub$c4_sum) / n_tot
    c4_var <- max((sum(sub$c4_sum2) - n_tot * c4_mean^2) / max(n_tot - 1, 1), 0.0)
    c4_rmse <- sqrt(sum(sub$c4_sqerr) / n_tot)
    c4_frac_neg <- sum(sub$c4_neg_cnt) / n_tot
    c4_rej <- sum(sub$c4_rej_cnt) / n_tot
    c4_rej_mcse <- sqrt(max(c4_rej * (1 - c4_rej), 0) / n_tot)

    lme_n <- sum(sub$lme_n_ok)
    lme_mean <- sum(sub$lme_sum) / lme_n
    lme_var <- max((sum(sub$lme_sum2) - lme_n * lme_mean^2) / max(lme_n - 1, 1), 0.0)
    lme_rmse <- sqrt(sum(sub$lme_sqerr) / lme_n)
    lme_sing <- sum(sub$lme_sing_cnt) / lme_n
    lme_fail <- sum(sub$lme_fail_cnt) / n_tot

    lrt_n <- sum(sub$lrt_n_ok)
    lme_rej_mix <- sum(sub$lme_rej_mix_cnt) / lrt_n
    lme_rej_mix_mcse <- sqrt(max(lme_rej_mix * (1 - lme_rej_mix), 0) / lrt_n)
    lme_rej_chi2 <- sum(sub$lme_rej_chi2_cnt) / lrt_n
    lme_rej_chi2_mcse <- sqrt(max(lme_rej_chi2 * (1 - lme_rej_chi2), 0) / lrt_n)

    pass_c4_size <- if (keys$sigma_tau[k] == 0.0) (c4_rej <= 0.05 + 3.0 * c4_rej_mcse) else NA
    pass_lme_mix_size <- if (keys$sigma_tau[k] == 0.0) (lme_rej_mix <= 0.05 + 3.0 * lme_rej_mix_mcse) else NA
    pass_lme_chi2_size <- if (keys$sigma_tau[k] == 0.0) (lme_rej_chi2 <= 0.05 + 3.0 * lme_rej_chi2_mcse) else NA

    data.frame(
      N = keys$N[k], J = keys$J[k], sigma_tau = keys$sigma_tau[k], dgp = keys$dgp[k],
      n_reps = n_tot,
      true_sigma_tau_sq = true_sig_sq,
      c4_mean = c4_mean,
      c4_bias = c4_mean - true_sig_sq,
      c4_mcse = sqrt(c4_var / n_tot),
      c4_rmse = c4_rmse,
      c4_frac_neg = c4_frac_neg,
      c4_rej = c4_rej, c4_rej_mcse = c4_rej_mcse,
      lme_mean = lme_mean,
      lme_bias = lme_mean - true_sig_sq,
      lme_mcse = sqrt(lme_var / lme_n),
      lme_rmse = lme_rmse,
      lme_singular_rate = lme_sing,
      lme_conv_fail_rate = lme_fail,
      lme_rej_mix = lme_rej_mix, lme_rej_mix_mcse = lme_rej_mix_mcse,
      lme_rej_chi2 = lme_rej_chi2, lme_rej_chi2_mcse = lme_rej_chi2_mcse,
      pass_c4_size = pass_c4_size,
      pass_lme_mix_size = pass_lme_mix_size,
      pass_lme_chi2_size = pass_lme_chi2_size,
      time_c4_sec = sum(sub$time_c4_sec),
      time_lme_sec = sum(sub$time_lme_sec),
      speedup_c4_vs_lme = sum(sub$time_lme_sec) / max(sum(sub$time_c4_sec), 1e-9),
      stringsAsFactors = FALSE
    )
  })
  df <- do.call(rbind, out_list)
  df <- df[order(df$N, df$J, df$sigma_tau, df$dgp), ]
  rownames(df) <- NULL
  df
}

if (mode == "reduce") {
  files <- sort(Sys.glob(file.path(reduce_dir, "*", "shard_lme4.csv")))
  if (length(files) == 0L) stop(paste("No shard files under", reduce_dir))
  raw <- do.call(rbind, lapply(files, read.csv, stringsAsFactors = FALSE))
  df <- aggregate_chunks(raw)
  dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
  write.csv(df, out_file, row.names = FALSE)
  cat(sprintf("Reduced %d lme4 shard chunks -> %d cells (%d reps/cell) saved to %s\n",
              length(files), nrow(df), unique(df$n_reps)[1], out_file))
  quit(save = "no", status = 0L)
}

grid <- build_grid()

# Deterministic per-(cell, chunk) integer seed
chunk_seed <- function(N, J, sigma_tau, dgp, chunk_id) {
  dgp_id <- match(dgp, c("normal", "two_point", "skewed", "within_noise"))
  as.integer((N * 100003L + J * 1009L + round(sigma_tau * 100) * 37L + dgp_id * 7919L + chunk_id * 104729L) %% 2147483640L + 1L)
}

# Exact closed-form two-arm C4 estimator & simple test T (matching theory/spec.md 1.4)
calc_c4 <- function(Y, D, N, J) {
  n_S <- N * J
  P_S <- N * J * (J - 1)
  N1 <- sum(D)
  N0 <- n_S - N1
  D_bar <- N1 / n_S
  S_DD <- N1 * N0 / n_S
  Y1_bar <- sum(D * Y) / N1
  Y0_bar <- sum((1 - D) * Y) / N0
  e <- Y - (D * Y1_bar + (1 - D) * Y0_bar)
  u <- (D - D_bar) * e
  u_mat <- matrix(u, nrow = N, ncol = J, byrow = TRUE)
  U_i <- rowSums(u_mat)
  u_sq_i <- rowSums(u_mat * u_mat)
  c_i <- U_i * U_i - u_sq_i
  C <- sum(c_i) / (S_DD * S_DD)
  sig_sq <- (n_S * n_S / P_S) * C
  s_c <- sd(c_i)
  T_val <- if (s_c > 0) sqrt(N) * mean(c_i) / s_c else NA_real_
  list(sig_sq = sig_sq, T_val = T_val)
}

run_chunk <- function(N, J, sigma_tau, dgp, chunk_id, chunk_reps) {
  set.seed(chunk_seed(N, J, sigma_tau, dgp, chunk_id))
  resp_id <- factor(rep(seq_len(N), each = J))
  sd_a <- sqrt(0.5)
  sd_g <- sqrt(0.5)
  z95 <- qnorm(0.95)
  ctrl <- lmerControl(calc.derivs = FALSE, check.conv.singular = .makeCC(action = "ignore", tol = 1e-4))
  true_sig_sq <- sigma_tau^2

  c4_sig <- numeric(chunk_reps)
  c4_rej <- numeric(chunk_reps)
  lme_sig <- rep(NA_real_, chunk_reps)
  lme_sing <- rep(NA_real_, chunk_reps)
  lme_rej_mix <- rep(NA_real_, chunk_reps)
  lme_rej_chi2 <- rep(NA_real_, chunk_reps)
  lme_conv_fail <- numeric(chunk_reps)

  t_c4 <- 0.0
  t_lme <- 0.0

  for (r in seq_len(chunk_reps)) {
    alpha_i <- rnorm(N, 0, sd_a)
    if (sigma_tau == 0.0) {
      tau_i <- rep(0.5, N)
    } else if (dgp == "normal" || dgp == "within_noise") {
      tau_i <- rnorm(N, 0.5, sigma_tau)
    } else if (dgp == "two_point") {
      tau_i <- 0.5 + sigma_tau * sample(c(-1, 1), N, replace = TRUE)
    } else if (dgp == "skewed") {
      tau_i <- 0.5 + sigma_tau * (rexp(N, 1) - 1)
    }
    D <- rbinom(N * J, 1, 0.5)
    eps <- rnorm(N * J, 0, sd_g)
    if (dgp == "within_noise") {
      eta <- rnorm(N * J, 0, 0.8)
      Y <- rep(alpha_i, each = J) + (rep(tau_i, each = J) + eta) * D + eps
    } else {
      Y <- rep(alpha_i, each = J) + rep(tau_i, each = J) * D + eps
    }

    t0 <- proc.time()[3]
    c4 <- calc_c4(Y, D, N, J)
    t_c4 <- t_c4 + (proc.time()[3] - t0)
    c4_sig[r] <- c4$sig_sq
    c4_rej[r] <- as.numeric(!is.na(c4$T_val) && c4$T_val > z95)

    t1 <- proc.time()[3]
    df_r <- data.frame(Y = Y, D = D, resp = resp_id)
    fit_rs <- tryCatch(
      suppressMessages(suppressWarnings(lmer(Y ~ D + (1 + D | resp), data = df_r, REML = TRUE, control = ctrl))),
      error = function(e) NULL
    )
    if (is.null(fit_rs)) {
      lme_conv_fail[r] <- 1.0
    } else {
      vc <- as.data.frame(VarCorr(fit_rs))
      v_slope <- vc$vcov[vc$grp == "resp" & vc$var1 == "D" & is.na(vc$var2)]
      lme_sig[r] <- if (length(v_slope) == 1L) v_slope else 0.0
      lme_sing[r] <- as.numeric(isSingular(fit_rs, tol = 1e-4))
      lme_conv_fail[r] <- 0.0

      fit_rs_ml <- tryCatch(suppressMessages(suppressWarnings(refitML(fit_rs))), error = function(e) NULL)
      fit_ri_ml <- tryCatch(
        suppressMessages(suppressWarnings(lmer(Y ~ D + (1 | resp), data = df_r, REML = FALSE, control = ctrl))),
        error = function(e) NULL
      )
      if (!is.null(fit_rs_ml) && !is.null(fit_ri_ml)) {
        lrt <- max(0.0, 2.0 * (as.numeric(logLik(fit_rs_ml)) - as.numeric(logLik(fit_ri_ml))))
        pval_mix <- 0.5 * pchisq(lrt, df = 1, lower.tail = FALSE) + 0.5 * pchisq(lrt, df = 2, lower.tail = FALSE)
        pval_chi2 <- pchisq(lrt, df = 2, lower.tail = FALSE)
        lme_rej_mix[r] <- as.numeric(pval_mix < 0.05)
        lme_rej_chi2[r] <- as.numeric(pval_chi2 < 0.05)
      }
    }
    t_lme <- t_lme + (proc.time()[3] - t1)
  }

  ok_lme <- !is.na(lme_sig)
  ok_lrt <- !is.na(lme_rej_mix)
  data.frame(
    N = N, J = J, sigma_tau = sigma_tau, dgp = dgp, chunk_id = chunk_id, n_reps = chunk_reps,
    c4_sum = sum(c4_sig),
    c4_sum2 = sum(c4_sig^2),
    c4_sqerr = sum((c4_sig - true_sig_sq)^2),
    c4_neg_cnt = sum(c4_sig < 0),
    c4_rej_cnt = sum(c4_rej),
    lme_n_ok = sum(ok_lme),
    lme_sum = sum(lme_sig[ok_lme]),
    lme_sum2 = sum(lme_sig[ok_lme]^2),
    lme_sqerr = sum((lme_sig[ok_lme] - true_sig_sq)^2),
    lme_sing_cnt = sum(lme_sing[ok_lme]),
    lme_fail_cnt = sum(lme_conv_fail),
    lrt_n_ok = sum(ok_lrt),
    lme_rej_mix_cnt = sum(lme_rej_mix[ok_lrt]),
    lme_rej_chi2_cnt = sum(lme_rej_chi2[ok_lrt]),
    time_c4_sec = t_c4,
    time_lme_sec = t_lme,
    stringsAsFactors = FALSE
  )
}

# Build (cell, chunk) task list
base_chunk <- floor(n_reps / chunks_per_cell)
rem_chunk <- n_reps - base_chunk * chunks_per_cell
tasks <- list()
for (k in seq_len(nrow(grid))) {
  for (ch in seq_len(chunks_per_cell)) {
    reps_here <- base_chunk + if (ch <= rem_chunk) 1L else 0L
    if (reps_here > 0L) {
      tasks[[length(tasks) + 1L]] <- list(
        N = grid$N[k], J = grid$J[k], sigma_tau = grid$sigma_tau[k],
        dgp = grid$dgp[k], chunk_id = ch, chunk_reps = reps_here
      )
    }
  }
}

if (parallel_flag) {
  idx <- as.integer(Sys.getenv("VMPARALLEL_INSTANCE_INDEX"))
  total <- as.integer(Sys.getenv("VMPARALLEL_TOTAL_INSTANCES"))
  shard_dir <- Sys.getenv("VMPARALLEL_INSTANCE_DIR")
  my_ids <- which(((seq_along(tasks) - 1L) %% total) == idx)
  save_path <- file.path(shard_dir, "shard_lme4.csv")
} else {
  idx <- 0L; total <- 1L
  my_ids <- seq_along(tasks)
  save_path <- out_file
  dir.create(dirname(save_path), recursive = TRUE, showWarnings = FALSE)
}

t_start <- proc.time()[3]
res_list <- lapply(my_ids, function(m) {
  tk <- tasks[[m]]
  run_chunk(tk$N, tk$J, tk$sigma_tau, tk$dgp, tk$chunk_id, tk$chunk_reps)
})
raw_out <- do.call(rbind, res_list)
if (!parallel_flag) {
  df_out <- aggregate_chunks(raw_out)
  write.csv(df_out, save_path, row.names = FALSE)
} else {
  write.csv(raw_out, save_path, row.names = FALSE)
}
cat(sprintf("R worker %d/%d [lme4]: %d chunks in %.1fs\n", idx, total, length(my_ids), proc.time()[3] - t_start))
