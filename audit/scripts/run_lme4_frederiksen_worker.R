#!/usr/bin/env Rscript
# Parallel R lme4 worker for frederiksen2024_jop (239,356 rows, 28 contrasts across 14 workers).
# Uses pre-registered Section 5.2 Fallback 1 uncorrelated random-slope REML + ML 50:50 boundary LRT.

suppressPackageStartupMessages({
  library(lme4)
  library(jsonlite)
})

set.seed(20261207)

scratch <- Sys.getenv("LME4_WORKDIR", "lme4_tmp")
idx <- as.integer(Sys.getenv("VMPARALLEL_INSTANCE_INDEX", "0"))
total <- as.integer(Sys.getenv("VMPARALLEL_TOTAL_INSTANCES", "14"))
out_dir <- Sys.getenv("VMPARALLEL_INSTANCE_DIR", file.path(scratch, "lme4_fred_local"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

pieces <- fromJSON(file.path(scratch, "lme4_inputs/frederiksen_pieces.json"), simplifyVector = FALSE)$pieces
n_p <- length(pieces)
lo <- floor(idx * n_p / total) + 1
hi <- floor((idx + 1) * n_p / total)
mine <- if (lo <= hi) pieces[lo:hi] else list()

if (length(mine) == 0) {
  write.csv(data.frame(), file.path(out_dir, sprintf("fred_worker_%02d.csv", idx)), row.names = FALSE)
  quit(status = 0)
}

t0 <- proc.time()[["elapsed"]]
df_raw <- read.csv(file.path(scratch, "lme4_inputs/frederiksen2024_jop.csv"), stringsAsFactors = FALSE, check.names = FALSE)
meta <- fromJSON("data/frederiksen2024_jop/attributes.json", simplifyVector = FALSE)$attributes

clean_name <- function(s) gsub("[^A-Za-z0-9_]", "_", as.character(s))

df_num <- data.frame(
  respondent = as.character(df_raw$respondent),
  outcome = as.numeric(df_raw$outcome),
  stringsAsFactors = FALSE
)
col_map <- list()
fe_cols <- character(0)
for (a in names(meta)) {
  col_map[[a]] <- list()
  vals <- as.character(df_raw[[a]])
  for (lvl in unlist(meta[[a]]$levels)) {
    cname <- paste0("x_", clean_name(a), "__", clean_name(lvl))
    df_num[[cname]] <- as.numeric(vals == as.character(lvl))
    col_map[[a]][[as.character(lvl)]] <- cname
    fe_cols <- c(fe_cols, cname)
  }
}
rm(df_raw); gc(FALSE)

fe_rhs <- paste(fe_cols, collapse = " + ")
ctrl <- lmerControl(optimizer = "bobyqa", calc.derivs = FALSE, optCtrl = list(maxfun = 200000))

# Fit null ML model once per worker
t_m0 <- proc.time()[["elapsed"]]
fit_m0 <- suppressWarnings(suppressMessages(
  lmer(as.formula(paste0("outcome ~ ", fe_rhs, " + (1 | respondent)")),
       data = df_num, REML = FALSE, control = ctrl)
))
ll_m0 <- as.numeric(logLik(fit_m0))
m0_share <- (proc.time()[["elapsed"]] - t_m0) / length(mine)

extract_sd <- function(fit, term_name) {
  vc <- as.data.frame(VarCorr(fit))
  r <- vc[grepl("^respondent", vc$grp) & vc$var1 == term_name & is.na(vc$var2), ]
  if (nrow(r) == 0) return(NA_real_)
  as.numeric(r$sdcor[1])
}

rows <- list()
for (p in mine) {
  tc0 <- proc.time()[["elapsed"]]
  a <- p$attribute
  lvl <- p$level
  xc <- col_map[[a]][[lvl]]

  fml <- as.formula(paste0("outcome ~ ", fe_rhs, " + (1 | respondent) + (0 + ", xc, " | respondent)"))
  fit_reml <- tryCatch(suppressWarnings(suppressMessages(
    lmer(fml, data = df_num, REML = TRUE, control = ctrl)
  )), error = function(e) NULL)

  sig_hat <- if (!is.null(fit_reml)) extract_sd(fit_reml, xc) else NA_real_
  if (!is.na(sig_hat) && sig_hat < 1e-6) sig_hat <- 0.0
  is_sing <- if (!is.null(fit_reml)) isSingular(fit_reml, tol = 1e-4) else NA
  status_str <- if (!is.null(fit_reml)) "converged_fallback_uncorr" else "convergence_failed"

  fit_ml <- tryCatch(suppressWarnings(suppressMessages(
    lmer(fml, data = df_num, REML = FALSE, control = ctrl)
  )), error = function(e) NULL)
  lrt_stat <- NA_real_
  p_lrt <- NA_real_
  if (!is.null(fit_ml)) {
    ll_m1 <- as.numeric(logLik(fit_ml))
    lrt_stat <- max(0.0, 2.0 * (ll_m1 - ll_m0))
    p_lrt <- if (lrt_stat <= 1e-12) 1.0 else 0.5 * pchisq(lrt_stat, df = 1, lower.tail = FALSE)
  }

  t_el <- m0_share + (proc.time()[["elapsed"]] - tc0)
  rows[[length(rows) + 1]] <- data.frame(
    study_id = "frederiksen2024_jop",
    attribute = a,
    level = lvl,
    lme4_model_type = "paired_rating_profile",
    lme4_status = status_str,
    lme4_is_singular = is_sing,
    lme4_sigma_tau_hat = sig_hat,
    lme4_sigma_tau_sq_hat = if (!is.na(sig_hat)) sig_hat^2 else NA_real_,
    lme4_lrt_stat = lrt_stat,
    lme4_p_val_lrt = p_lrt,
    lme4_runtime_sec = t_el,
    lme4_stacked_sigma_tau_hat = NA_real_,
    stringsAsFactors = FALSE
  )
}

res <- do.call(rbind, rows)
out_path <- file.path(out_dir, sprintf("fred_worker_%02d.csv", idx))
write.csv(res, out_path, row.names = FALSE)
cat(sprintf("fred_worker %02d: %d contrasts done in %.1fs\n", idx, nrow(res), proc.time()[["elapsed"]] - t0))
