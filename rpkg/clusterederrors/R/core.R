# Core two-arm estimators: estimate_two_arm, estimate_pate, estimate_sate,
# variance_at, estimate_cr2, and estimate_weighted.

#' Two-Arm Repeated-Measures Variance Interpolation and Heterogeneity Audit
#'
#' Estimates the treatment effect, finite-population interpolated and sharpened
#' variances at sampled share \code{q = N / M}, and the moderator-free
#' cross-round treatment-effect heterogeneity estimator and tests for two-arm
#' repeated-measures survey experiments with equal or unequal round counts.
#'
#' @param data A \code{data.frame} with one row per \code{(respondent, round)}.
#' @param formula Optional two-sided formula \code{outcome ~ treatment}. When
#'   supplied, overrides \code{outcome} and \code{treatment}.
#' @param respondent Column name identifying respondent \eqn{i}.
#' @param round Column name identifying round \eqn{j} within respondent \eqn{i}.
#' @param treatment Binary treatment column taking values in \code{\{0, 1\}}.
#' @param outcome Numeric outcome column.
#' @param q Sampled respondent share \eqn{q = N / M \in [0, 1]} (\code{0} for
#'   PATE, \code{1} for SATE).
#' @param alpha Significance level in \code{(0, 1)} for two-sided CIs.
#' @param inference Reference distribution: \code{"normal"}, \code{"t"}
#'   (\eqn{t_{N-1}}), or \code{"auto"} (\code{"t"} for \eqn{N \le 100},
#'   \code{"normal"} otherwise).
#'
#' @return An object of S3 class \code{"ce_two_arm"}.
#' @export
estimate_two_arm <- function(
    data,
    formula = NULL,
    respondent = "respondent",
    round = "round",
    treatment = "treatment",
    outcome = "outcome",
    q = 0.0,
    alpha = 0.05,
    inference = c("normal", "t", "auto")
) {
  if (!is.null(formula)) {
    parsed <- parse_ce_formula(formula)
    if (length(parsed$rhs) != 1L) {
      stop("`estimate_two_arm()` requires a single binary treatment on the RHS of `formula`.",
           call. = FALSE)
    }
    outcome <- parsed$outcome
    treatment <- parsed$rhs[1L]
  }

  qf <- validate_q(q)
  af <- validate_alpha(alpha)
  inf_mode <- validate_inference(match.arg(inference))
  check_dataframe_columns(data, c(respondent, round, treatment, outcome))
  check_unique_keys(data, c(respondent, round))

  D <- coerce_binary(data[[treatment]], treatment)
  Y <- coerce_numeric_finite(data[[outcome]], outcome)
  rc <- factorize_ids(data[[respondent]])
  resp_codes <- rc$codes

  N <- length(rc$uniques)
  n_S <- nrow(data)
  J_i <- tabulate(resp_codes, nbins = N)
  J_min <- min(J_i)
  J_max <- max(J_i)
  is_balanced <- (J_min == J_max)
  P_i <- as.double(J_i) * as.double(J_i - 1L)
  P_S <- sum(P_i)

  N1 <- sum(D == 1.0)
  N0 <- n_S - N1
  D_bar <- N1 / n_S
  S_DD <- (as.double(N1) * as.double(N0)) / as.double(n_S)

  resolved_inf <- resolve_inference(inf_mode, N)
  use_t <- identical(resolved_inf, "t")
  flags <- character(0)
  nan_ci <- c(NaN, NaN)

  if (N1 < 1L || N0 < 1L) {
    flags <- c(flags, "degeneracy_E1")
    return(structure(list(
      N = N, n_S = n_S, P_S = P_S, N1 = N1, N0 = N0,
      J_min = J_min, J_max = J_max, is_balanced = is_balanced,
      D_bar = D_bar, S_DD = S_DD,
      Y1_bar = NaN, Y0_bar = NaN, tau_hat = NaN,
      V_hc0 = NaN, V_cr0 = NaN, V_hc2 = NaN, C = NaN, C_sharp = NaN,
      q = qf, alpha = af, inference = resolved_inf,
      V_q = NaN, V_sharp_q = NaN, V_lin_q = NaN,
      se_hc2 = NaN, se_cr0 = NaN, se_q = NaN, se_sharp_q = NaN, se_lin_q = NaN,
      ci_q = nan_ci, ci_sharp_q = nan_ci, ci_lin_q = nan_ci,
      ci_hc2 = nan_ci, ci_cr0 = nan_ci,
      sigma_tau_sq_hat = NaN, sigma_tau_hat = NaN, is_negative = FALSE,
      c_bar = NaN, s_c = NaN, se_sigma_tau_sq_naive = NaN,
      T = NaN, p_value = NaN, p_value_norm = NaN, p_value_t = NaN,
      se_sigma_tau_sq_if = NaN, T_if = NaN, p_value_if = NaN,
      p_value_if_norm = NaN, p_value_if_t = NaN,
      ci_sigma_tau_sq = nan_ci, ci_sigma_tau = nan_ci,
      warnings = flags
    ), class = "ce_two_arm"))
  }

  mask1 <- (D == 1.0)
  Y1 <- Y[mask1]
  Y0 <- Y[!mask1]
  Y1_bar <- mean(Y1)
  Y0_bar <- mean(Y0)
  tau_hat <- Y1_bar - Y0_bar

  e_hat <- Y - ifelse(mask1, Y1_bar, Y0_bar)
  u <- (D - D_bar) * e_hat

  U_i <- group_sum_vec(u, resp_codes, N)
  sum_u2_i <- group_sum_vec(u * u, resp_codes, N)
  c_i <- U_i * U_i - sum_u2_i
  c_i[J_i == 1L] <- 0.0

  inv_S_DD2 <- 1.0 / (S_DD * S_DD)
  V_hc0 <- sum(sum_u2_i) * inv_S_DD2
  V_cr0 <- sum(U_i * U_i) * inv_S_DD2
  C <- sum(c_i) * inv_S_DD2

  if (P_S > 0.0) {
    multi <- (J_i >= 2L)
    C_sharp <- sum(c_i[multi] / (J_i[multi] - 1.0)) * inv_S_DD2
  } else {
    C_sharp <- 0.0
  }

  if (N1 < 2L || N0 < 2L) {
    flags <- c(flags, "degeneracy_E2")
    V_hc2 <- NaN
    V_q <- NaN
    V_sharp_q <- NaN
    V_lin_q <- NaN
  } else {
    d1 <- Y1 - Y1_bar
    d0 <- Y0 - Y0_bar
    s1_sq <- sum(d1 * d1) / (N1 - 1.0)
    s0_sq <- sum(d0 * d0) / (N0 - 1.0)
    V_hc2 <- s1_sq / N1 + s0_sq / N0
    V_q <- V_hc2 + (1.0 - qf) * C
    V_sharp_q <- V_q - qf * max(C_sharp, 0.0)
    V_lin_q <- V_q - qf * C_sharp
  }

  se_hc2 <- safe_sqrt(V_hc2)
  se_cr0 <- safe_sqrt(V_cr0)
  se_q <- safe_sqrt(V_q)
  se_sharp_q <- safe_sqrt(V_sharp_q)
  se_lin_q <- safe_sqrt(V_lin_q)

  ci_q_all <- compute_ci(tau_hat, se_q, af, N)
  ci_sh_all <- compute_ci(tau_hat, se_sharp_q, af, N)
  ci_lin_all <- compute_ci(tau_hat, se_lin_q, af, N)
  ci_hc2_all <- compute_ci(tau_hat, se_hc2, af, N)
  ci_cr0_all <- compute_ci(tau_hat, se_cr0, af, N)

  ci_q <- if (use_t) ci_q_all$t else ci_q_all$norm
  ci_sharp_q <- if (use_t) ci_sh_all$t else ci_sh_all$norm
  ci_lin_q <- if (use_t) ci_lin_all$t else ci_lin_all$norm
  ci_hc2 <- if (use_t) ci_hc2_all$t else ci_hc2_all$norm
  ci_cr0 <- if (use_t) ci_cr0_all$t else ci_cr0_all$norm

  if (N < 2L || P_S <= 0.0) {
    if (N < 2L) flags <- c(flags, "insufficient_respondents")
    if (P_S <= 0.0) flags <- c(flags, "no_repeated_rounds")
    sigma_tau_sq_hat <- NaN
    sigma_tau_hat <- NaN
    is_negative <- FALSE
    c_bar <- if (N >= 1L) mean(c_i) else NaN
    s_c <- NaN
    se_sigma_tau_sq_naive <- NaN
    T_simple <- NaN
    p_norm <- NaN
    p_t <- NaN
    p_primary <- NaN
    se_sigma_tau_sq_if <- NaN
    T_if <- NaN
    p_if_norm <- NaN
    p_if_t <- NaN
    p_if_primary <- NaN
    ci_sig2 <- nan_ci
    ci_sig <- nan_ci
  } else {
    v_D <- (D_bar * (1.0 - D_bar))^2
    sigma_tau_sq_hat <- (as.double(n_S)^2 / P_S) * C
    is_negative <- (sigma_tau_sq_hat < 0.0)
    sigma_tau_hat <- sqrt(max(sigma_tau_sq_hat, 0.0))

    c_bar <- mean(c_i)
    s_c <- sample_sd_exact(c_i)
    se_sigma_tau_sq_naive <- sqrt(N) * s_c / (P_S * v_D)
    st <- studentize_one_sided(sqrt(N) * c_bar, s_c, N, "zero_se")
    if (!is.null(st$flag)) flags <- unique(c(flags, st$flag))
    T_simple <- st$stat
    p_norm <- st$p_norm
    p_t <- st$p_t
    p_primary <- if (use_t) p_t else p_norm

    # Full empirical influence function (equal and unequal J_i)
    J_i_f <- as.double(J_i)
    P_bar <- P_S / N
    K_i <- group_sum_vec(D, resp_codes, N)
    D_bar_i <- K_i / J_i_f

    sum_e_i <- group_sum_vec(e_hat, resp_codes, N)
    sum_eu_i <- group_sum_vec(e_hat * u, resp_codes, N)
    sum_De_i <- group_sum_vec(D * e_hat, resp_codes, N)
    sum_1mDe_i <- group_sum_vec((1.0 - D) * e_hat, resp_codes, N)

    kappa_un <- P_bar * v_D
    Gamma_D <- (-2.0 / N) * sum(sum_e_i * U_i - sum_eu_i)
    gamma_D <- Gamma_D / kappa_un -
      (2.0 * (1.0 - 2.0 * D_bar) / (D_bar * (1.0 - D_bar))) * sigma_tau_sq_hat
    G1 <- (-2.0 * (1.0 - D_bar) / N) * sum(K_i * U_i)
    G0 <- (2.0 * D_bar / N) * sum((J_i_f - K_i) * U_i)

    psi_i <- c_i / kappa_un -
      ((P_i - P_bar) / P_bar) * sigma_tau_sq_hat +
      gamma_D * (J_i_f * (D_bar_i - D_bar) / (n_S / N)) +
      (G1 / kappa_un) * (N / N1) * sum_De_i +
      (G0 / kappa_un) * (N / N0) * sum_1mDe_i

    s_psi <- sample_sd_exact(psi_i)
    se_sigma_tau_sq_if <- s_psi / sqrt(N)
    st_if <- studentize_one_sided(sigma_tau_sq_hat, se_sigma_tau_sq_if, N, "zero_se")
    if (!is.null(st_if$flag)) flags <- unique(c(flags, st_if$flag))
    T_if <- st_if$stat
    p_if_norm <- st_if$p_norm
    p_if_t <- st_if$p_t
    p_if_primary <- if (use_t) p_if_t else p_if_norm

    ci_s2_all <- compute_ci(sigma_tau_sq_hat, se_sigma_tau_sq_if, af, N)
    ci_sig2 <- if (use_t) ci_s2_all$t else ci_s2_all$norm
    ci_sig <- sd_ci_from_var_ci(ci_sig2)
  }

  structure(list(
    N = N, n_S = n_S, P_S = P_S, N1 = N1, N0 = N0,
    J_min = J_min, J_max = J_max, is_balanced = is_balanced,
    D_bar = D_bar, S_DD = S_DD,
    Y1_bar = Y1_bar, Y0_bar = Y0_bar, tau_hat = tau_hat,
    V_hc0 = V_hc0, V_cr0 = V_cr0, V_hc2 = V_hc2, C = C, C_sharp = C_sharp,
    q = qf, alpha = af, inference = resolved_inf,
    V_q = V_q, V_sharp_q = V_sharp_q, V_lin_q = V_lin_q,
    se_hc2 = se_hc2, se_cr0 = se_cr0, se_q = se_q, se_sharp_q = se_sharp_q, se_lin_q = se_lin_q,
    ci_q = ci_q, ci_sharp_q = ci_sharp_q, ci_lin_q = ci_lin_q,
    ci_hc2 = ci_hc2, ci_cr0 = ci_cr0,
    sigma_tau_sq_hat = sigma_tau_sq_hat, sigma_tau_hat = sigma_tau_hat,
    is_negative = is_negative,
    c_bar = c_bar, s_c = s_c, se_sigma_tau_sq_naive = se_sigma_tau_sq_naive,
    T = T_simple, p_value = p_primary, p_value_norm = p_norm, p_value_t = p_t,
    se_sigma_tau_sq_if = se_sigma_tau_sq_if, T_if = T_if,
    p_value_if = p_if_primary, p_value_if_norm = p_if_norm, p_value_if_t = p_if_t,
    ci_sigma_tau_sq = ci_sig2, ci_sigma_tau = ci_sig,
    warnings = flags
  ), class = "ce_two_arm")
}

#' Convenience Wrapper for the PATE Target (q = 0)
#' @inheritParams estimate_two_arm
#' @export
estimate_pate <- function(
    data,
    formula = NULL,
    respondent = "respondent",
    round = "round",
    treatment = "treatment",
    outcome = "outcome",
    alpha = 0.05,
    inference = c("normal", "t", "auto")
) {
  estimate_two_arm(
    data = data, formula = formula, respondent = respondent, round = round,
    treatment = treatment, outcome = outcome, q = 0.0, alpha = alpha,
    inference = match.arg(inference)
  )
}

#' Convenience Wrapper for the SATE Target (q = 1)
#' @inheritParams estimate_two_arm
#' @export
estimate_sate <- function(
    data,
    formula = NULL,
    respondent = "respondent",
    round = "round",
    treatment = "treatment",
    outcome = "outcome",
    alpha = 0.05,
    inference = c("normal", "t", "auto")
) {
  estimate_two_arm(
    data = data, formula = formula, respondent = respondent, round = round,
    treatment = treatment, outcome = outcome, q = 1.0, alpha = alpha,
    inference = match.arg(inference)
  )
}

#' Evaluate Interpolated and Sharpened Variances at Any Target Share q
#'
#' @param object A \code{ce_two_arm}, \code{ce_cr2}, \code{ce_factorial}, or
#'   \code{ce_forced_choice} object.
#' @param q Numeric scalar in \code{[0, 1]}.
#' @return A list (for scalar results) or \code{data.frame} (for multi-contrast
#'   results) with interpolated, sharpened, and linear variances and SEs at \code{q}.
#' @export
variance_at <- function(object, q) {
  qf <- validate_q(q)
  if (inherits(object, "ce_two_arm")) {
    V_q <- object$V_hc2 + (1.0 - qf) * object$C
    V_sharp_q <- V_q - qf * max(object$C_sharp, 0.0)
    V_lin_q <- V_q - qf * object$C_sharp
    return(list(
      q = qf,
      V_q = V_q, V_sharp_q = V_sharp_q, V_lin_q = V_lin_q,
      se_q = safe_sqrt(V_q), se_sharp_q = safe_sqrt(V_sharp_q),
      se_lin_q = safe_sqrt(V_lin_q)
    ))
  }
  if (inherits(object, "ce_cr2")) {
    V_q <- object$V_hc2 + (1.0 - qf) * object$C_cr2
    V_sharp_q <- max(V_q - qf * max(object$C_cr2_sharp, 0.0), 0.0)
    return(list(
      q = qf,
      V_cr2_q = V_q, V_sharp_cr2_q = V_sharp_q,
      se_cr2_q = safe_sqrt(V_q), se_sharp_cr2_q = safe_sqrt(V_sharp_q)
    ))
  }
  if (inherits(object, "ce_factorial")) {
    tab <- object$table
    V_q <- tab$V_hc2 + (1.0 - qf) * tab$C
    V_sharp_q <- V_q - qf * pmax(tab$C_sharp, 0.0)
    V_lin_q <- V_q - qf * tab$C_sharp
    return(data.frame(
      term = tab$term, q = qf,
      V_q = V_q, V_sharp_q = V_sharp_q, V_lin_q = V_lin_q,
      se_q = vapply(V_q, safe_sqrt, numeric(1L)),
      se_sharp_q = vapply(V_sharp_q, safe_sqrt, numeric(1L)),
      se_lin_q = vapply(V_lin_q, safe_sqrt, numeric(1L)),
      stringsAsFactors = FALSE
    ))
  }
  if (inherits(object, "ce_forced_choice")) {
    tab <- object$table
    V_q <- tab$V_task + (1.0 - qf) * tab$C_cross
    V_sharp_q <- V_q - qf * pmax(tab$C_cross_sharp, 0.0)
    V_lin_q <- V_q - qf * tab$C_cross_sharp
    return(data.frame(
      term = tab$term, q = qf,
      V_fc_q = V_q, V_fc_sharp_q = V_sharp_q, V_fc_lin_q = V_lin_q,
      se_fc_q = vapply(V_q, safe_sqrt, numeric(1L)),
      se_fc_sharp_q = vapply(V_sharp_q, safe_sqrt, numeric(1L)),
      stringsAsFactors = FALSE
    ))
  }
  stop("Unsupported object class for `variance_at()`.", call. = FALSE)
}

#' Small-Sample Exact Scalar CR2 Variance and Heterogeneity Estimator
#'
#' Implements the exact scalar CR2 adjustment for two-arm pooled OLS with
#' \eqn{t_{N-1}} small-sample inference by default.
#'
#' @inheritParams estimate_two_arm
#' @param inference Reference distribution (defaults to \code{"t"}).
#' @return An object of S3 class \code{"ce_cr2"}.
#' @export
estimate_cr2 <- function(
    data,
    formula = NULL,
    respondent = "respondent",
    round = "round",
    treatment = "treatment",
    outcome = "outcome",
    q = 0.0,
    alpha = 0.05,
    inference = c("t", "normal", "auto")
) {
  if (!is.null(formula)) {
    parsed <- parse_ce_formula(formula)
    if (length(parsed$rhs) != 1L) {
      stop("`estimate_cr2()` requires a single binary treatment on the RHS of `formula`.",
           call. = FALSE)
    }
    outcome <- parsed$outcome
    treatment <- parsed$rhs[1L]
  }

  qf <- validate_q(q)
  af <- validate_alpha(alpha)
  inf_mode <- validate_inference(match.arg(inference))
  check_dataframe_columns(data, c(respondent, round, treatment, outcome))
  check_unique_keys(data, c(respondent, round))

  D <- coerce_binary(data[[treatment]], treatment)
  Y <- coerce_numeric_finite(data[[outcome]], outcome)
  rc <- factorize_ids(data[[respondent]])
  resp_codes <- rc$codes

  N <- length(rc$uniques)
  n_S <- nrow(data)
  J_i <- tabulate(resp_codes, nbins = N)
  P_S <- sum(as.double(J_i) * as.double(J_i - 1L))

  N1 <- sum(D == 1.0)
  N0 <- n_S - N1
  resolved_inf <- resolve_inference(inf_mode, N)
  use_t <- identical(resolved_inf, "t")
  flags <- character(0)
  nan_ci <- c(NaN, NaN)

  K_i <- group_sum_vec(D, resp_codes, N)
  J_minus_K_i <- as.double(J_i) - K_i

  if (N1 < 2L || N0 < 2L) flags <- c(flags, "degeneracy_E2")
  if (N1 < 1L || N0 < 1L || any(K_i >= N1) || any(J_minus_K_i >= N0)) {
    flags <- c(flags, "cr2_singular_cluster")
  }

  if (length(flags) > 0L) {
    tau_val <- if (N1 >= 1L && N0 >= 1L) mean(Y[D == 1.0]) - mean(Y[D == 0.0]) else NaN
    return(structure(list(
      N = N, n_S = n_S, P_S = P_S, N1 = N1, N0 = N0,
      q = qf, alpha = af, inference = resolved_inf,
      tau_hat = tau_val,
      V_hc2 = NaN, V_cr2 = NaN, C_cr2 = NaN, C_cr2_sharp = NaN,
      V_cr2_q = NaN, V_sharp_cr2_q = NaN,
      se_hc2 = NaN, se_cr2 = NaN, se_cr2_q = NaN, se_sharp_cr2_q = NaN,
      ci_cr2_q = nan_ci, ci_sharp_cr2_q = nan_ci,
      sigma_tau_sq_cr2 = NaN, sigma_tau_cr2 = NaN, is_negative = FALSE,
      T_cr2 = NaN, p_value_cr2 = NaN, p_value_cr2_t = NaN, p_value_cr2_norm = NaN,
      warnings = flags
    ), class = "ce_cr2"))
  }

  D_bar <- N1 / n_S
  S_DD <- (as.double(N1) * as.double(N0)) / as.double(n_S)
  mask1 <- (D == 1.0)
  Y1_bar <- mean(Y[mask1])
  Y0_bar <- mean(Y[!mask1])
  tau_hat <- Y1_bar - Y0_bar

  e_hat <- Y - ifelse(mask1, Y1_bar, Y0_bar)
  w <- ((D - D_bar) * e_hat) / S_DD
  h <- ifelse(mask1, 1.0 / N1, 1.0 / N0)

  sum_w1_i <- group_sum_vec(D * w, resp_codes, N)
  sum_w0_i <- group_sum_vec((1.0 - D) * w, resp_codes, N)

  W_tilde_cr2 <- sum_w1_i / sqrt(1.0 - K_i / as.double(N1)) +
    sum_w0_i / sqrt(1.0 - J_minus_K_i / as.double(N0))
  sum_hc2_i <- group_sum_vec((w * w) / (1.0 - h), resp_codes, N)

  V_hc2 <- sum(sum_hc2_i)
  V_cr2 <- sum(W_tilde_cr2 * W_tilde_cr2)
  c_i_cr2 <- W_tilde_cr2 * W_tilde_cr2 - sum_hc2_i
  c_i_cr2[J_i == 1L] <- 0.0
  C_cr2 <- sum(c_i_cr2)

  if (P_S > 0.0) {
    multi <- (J_i >= 2L)
    C_cr2_sharp <- sum(c_i_cr2[multi] / (J_i[multi] - 1.0))
  } else {
    C_cr2_sharp <- 0.0
  }

  V_cr2_q <- V_hc2 + (1.0 - qf) * C_cr2
  V_sharp_cr2_q <- max(V_cr2_q - qf * max(C_cr2_sharp, 0.0), 0.0)

  se_hc2 <- safe_sqrt(V_hc2)
  se_cr2 <- safe_sqrt(V_cr2)
  se_cr2_q <- safe_sqrt(V_cr2_q)
  se_sharp_cr2_q <- safe_sqrt(V_sharp_cr2_q)

  ci_q_all <- compute_ci(tau_hat, se_cr2_q, af, N)
  ci_sh_all <- compute_ci(tau_hat, se_sharp_cr2_q, af, N)
  ci_cr2_q <- if (use_t) ci_q_all$t else ci_q_all$norm
  ci_sharp_cr2_q <- if (use_t) ci_sh_all$t else ci_sh_all$norm

  if (N < 2L || P_S <= 0.0) {
    if (N < 2L) flags <- c(flags, "insufficient_respondents")
    if (P_S <= 0.0) flags <- c(flags, "no_repeated_rounds")
    sig2_cr2 <- NaN
    sig_cr2 <- NaN
    is_neg <- FALSE
    T_cr2 <- NaN
    p_norm <- NaN
    p_t <- NaN
    p_primary <- NaN
  } else {
    sig2_cr2 <- (as.double(n_S)^2 / P_S) * C_cr2
    is_neg <- (sig2_cr2 < 0.0)
    sig_cr2 <- sqrt(max(sig2_cr2, 0.0))
    c_bar_cr2 <- mean(c_i_cr2)
    s_c_cr2 <- sample_sd_exact(c_i_cr2)
    st <- studentize_one_sided(sqrt(N) * c_bar_cr2, s_c_cr2, N, "zero_se")
    if (!is.null(st$flag)) flags <- unique(c(flags, st$flag))
    T_cr2 <- st$stat
    p_norm <- st$p_norm
    p_t <- st$p_t
    p_primary <- if (use_t) p_t else p_norm
  }

  structure(list(
    N = N, n_S = n_S, P_S = P_S, N1 = N1, N0 = N0,
    q = qf, alpha = af, inference = resolved_inf,
    tau_hat = tau_hat,
    V_hc2 = V_hc2, V_cr2 = V_cr2, C_cr2 = C_cr2, C_cr2_sharp = C_cr2_sharp,
    V_cr2_q = V_cr2_q, V_sharp_cr2_q = V_sharp_cr2_q,
    se_hc2 = se_hc2, se_cr2 = se_cr2, se_cr2_q = se_cr2_q, se_sharp_cr2_q = se_sharp_cr2_q,
    ci_cr2_q = ci_cr2_q, ci_sharp_cr2_q = ci_sharp_cr2_q,
    sigma_tau_sq_cr2 = sig2_cr2, sigma_tau_cr2 = sig_cr2, is_negative = is_neg,
    T_cr2 = T_cr2, p_value_cr2 = p_primary, p_value_cr2_t = p_t, p_value_cr2_norm = p_norm,
    warnings = flags
  ), class = "ce_cr2")
}

#' Survey-Weighted Two-Arm Estimator with Linear Hajek Heterogeneity
#'
#' Implements Horvitz-Thompson / Hajek survey-weighted estimation for balanced
#' two-arm designs (\eqn{J \ge 2}), using linear respondent weights \eqn{w_i}
#' for \eqn{\hat{\sigma}_{\tau,w}^2} and respondent inclusion probabilities
#' \eqn{\pi_i} (or scalar \code{q}) for \eqn{\hat{V}_w(\boldsymbol{\pi})} and
#' \eqn{\hat{V}_{\mathrm{sharp},w}(\boldsymbol{\pi})}.
#'
#' @inheritParams estimate_two_arm
#' @param weight Column name of strictly positive respondent-constant survey weights.
#' @param inclusion_prob Optional column name of respondent-constant inclusion
#'   probabilities \eqn{\pi_i \in [0, 1]}. Mutually exclusive with \code{q}.
#' @param q Optional scalar sampling share in \code{[0, 1]} (defaults to \code{0}
#'   if neither \code{q} nor \code{inclusion_prob} is supplied).
#' @return An object of S3 class \code{"ce_weighted"}.
#' @export
estimate_weighted <- function(
    data,
    formula = NULL,
    respondent = "respondent",
    round = "round",
    treatment = "treatment",
    outcome = "outcome",
    weight = "weight",
    inclusion_prob = NULL,
    q = NULL,
    alpha = 0.05,
    inference = c("normal", "t", "auto")
) {
  if (!is.null(formula)) {
    parsed <- parse_ce_formula(formula)
    if (length(parsed$rhs) != 1L) {
      stop("`estimate_weighted()` requires a single binary treatment on the RHS of `formula`.",
           call. = FALSE)
    }
    outcome <- parsed$outcome
    treatment <- parsed$rhs[1L]
  }
  if (!is.null(inclusion_prob) && !is.null(q)) {
    stop("Specify at most one of `inclusion_prob` or scalar `q`.", call. = FALSE)
  }
  af <- validate_alpha(alpha)
  inf_mode <- validate_inference(match.arg(inference))
  qf <- if (is.null(q)) 0.0 else validate_q(q)

  req <- c(respondent, round, treatment, outcome, weight)
  if (!is.null(inclusion_prob)) req <- c(req, inclusion_prob)
  check_dataframe_columns(data, req)
  check_unique_keys(data, c(respondent, round))

  bal <- check_balanced_rounds(data, respondent, round, require_consecutive_int = FALSE)
  resp_codes <- bal$resp_codes
  N <- bal$N
  J <- bal$J
  n_S <- N * J

  D <- coerce_binary(data[[treatment]], treatment)
  Y <- coerce_numeric_finite(data[[outcome]], outcome)
  w_info <- validate_resp_constant_pos(data[[weight]], resp_codes, N, weight)
  w_obs <- w_info$obs
  w_resp <- w_info$resp

  if (!is.null(inclusion_prob)) {
    pi_resp <- validate_resp_constant_prob(data[[inclusion_prob]], resp_codes, N, inclusion_prob)$resp
  } else {
    pi_resp <- rep(qf, N)
  }

  resolved_inf <- resolve_inference(inf_mode, N)
  use_t <- identical(resolved_inf, "t")
  flags <- character(0)
  nan_ci <- c(NaN, NaN)

  N1 <- sum(D == 1.0)
  N0 <- n_S - N1
  W1 <- sum(w_obs * D)
  W0 <- sum(w_obs * (1.0 - D))
  W_tot <- W1 + W0
  D_bar_w <- W1 / W_tot
  S_DD_w <- (W1 * W0) / W_tot

  if (N1 < 1L || N0 < 1L) {
    flags <- c(flags, "degeneracy_E1")
    return(structure(list(
      N = N, J = J, n_S = n_S, W1 = W1, W0 = W0, W_tot = W_tot,
      D_bar_w = D_bar_w, S_DD_w = S_DD_w, alpha = af, inference = resolved_inf,
      tau_hat_w = NaN, V_hc0_w = NaN, V_cr0_w = NaN, V_hc2_w = NaN,
      C_w = NaN, V_w_pi = NaN, V_sharp_w_pi = NaN,
      se_hc2_w = NaN, se_cr0_w = NaN, se_w_pi = NaN, se_sharp_w_pi = NaN,
      ci_w_pi = nan_ci, ci_sharp_w_pi = nan_ci,
      sigma_tau_sq_w = NaN, sigma_tau_w = NaN, is_negative = FALSE,
      T_w = NaN, p_value_w = NaN, p_value_w_norm = NaN, p_value_w_t = NaN,
      warnings = flags
    ), class = "ce_weighted"))
  }

  mask1 <- (D == 1.0)
  Y1_w <- sum(w_obs * D * Y) / W1
  Y0_w <- sum(w_obs * (1.0 - D) * Y) / W0
  tau_w <- Y1_w - Y0_w

  e_w <- Y - ifelse(mask1, Y1_w, Y0_w)
  u_raw <- (D - D_bar_w) * e_w
  u_w <- w_obs * u_raw

  U_raw_i <- group_sum_vec(u_raw, resp_codes, N)
  sum_uraw2_i <- group_sum_vec(u_raw * u_raw, resp_codes, N)
  c_raw_i <- U_raw_i * U_raw_i - sum_uraw2_i
  c_w_i <- (w_resp * w_resp) * c_raw_i

  U_w_i <- w_resp * U_raw_i
  sum_uw2_i <- (w_resp * w_resp) * sum_uraw2_i
  inv_Sw2 <- 1.0 / (S_DD_w * S_DD_w)

  V_hc0_w <- sum(sum_uw2_i) * inv_Sw2
  V_cr0_w <- sum(U_w_i * U_w_i) * inv_Sw2
  C_w <- sum(c_w_i) * inv_Sw2

  h_w <- (w_obs * D) / W1 + (w_obs * (1.0 - D)) / W0
  leverage_ok <- (N1 >= 2L) && (N0 >= 2L) && all(w_resp < W1) &&
    all(w_resp < W0) && all(h_w < 1.0 - 1e-12)

  if (!leverage_ok) {
    flags <- c(flags, if (N1 < 2L || N0 < 2L) "degeneracy_E2" else "weighted_leverage_one")
    V_hc2_w <- NaN
    V_w_pi <- NaN
    V_sharp_w_pi <- NaN
  } else {
    V_hc2_w <- sum((u_w * u_w) / (1.0 - h_w)) * inv_Sw2
    V_w_pi <- V_hc2_w + sum((1.0 - pi_resp) * c_w_i) * inv_Sw2
    V_sharp_w_pi <- V_w_pi - (1.0 / (J - 1.0)) * max(sum(pi_resp * c_w_i) * inv_Sw2, 0.0)
  }

  se_hc2_w <- safe_sqrt(V_hc2_w)
  se_cr0_w <- safe_sqrt(V_cr0_w)
  se_w_pi <- safe_sqrt(V_w_pi)
  se_sharp_w_pi <- safe_sqrt(V_sharp_w_pi)

  ci_w_all <- compute_ci(tau_w, se_w_pi, af, N)
  ci_sh_all <- compute_ci(tau_w, se_sharp_w_pi, af, N)
  ci_w_pi <- if (use_t) ci_w_all$t else ci_w_all$norm
  ci_sharp_w_pi <- if (use_t) ci_sh_all$t else ci_sh_all$norm

  if (N < 2L) {
    flags <- c(flags, "insufficient_respondents")
    sig2_w <- NaN
    sig_w <- NaN
    is_neg <- FALSE
    T_w <- NaN
    p_norm <- NaN
    p_t <- NaN
    p_primary <- NaN
  } else {
    z_w <- w_resp * c_raw_i
    denom_w <- sum(w_resp) * as.double(J) * as.double(J - 1L) * (D_bar_w * (1.0 - D_bar_w))^2
    sig2_w <- sum(z_w) / denom_w
    is_neg <- (sig2_w < 0.0)
    sig_w <- sqrt(max(sig2_w, 0.0))
    z_bar <- mean(z_w)
    s_z <- sample_sd_exact(z_w)
    st <- studentize_one_sided(sqrt(N) * z_bar, s_z, N, "zero_se")
    if (!is.null(st$flag)) flags <- unique(c(flags, st$flag))
    T_w <- st$stat
    p_norm <- st$p_norm
    p_t <- st$p_t
    p_primary <- if (use_t) p_t else p_norm
  }

  structure(list(
    N = N, J = J, n_S = n_S, W1 = W1, W0 = W0, W_tot = W_tot,
    D_bar_w = D_bar_w, S_DD_w = S_DD_w, alpha = af, inference = resolved_inf,
    tau_hat_w = tau_w, V_hc0_w = V_hc0_w, V_cr0_w = V_cr0_w, V_hc2_w = V_hc2_w,
    C_w = C_w, V_w_pi = V_w_pi, V_sharp_w_pi = V_sharp_w_pi,
    se_hc2_w = se_hc2_w, se_cr0_w = se_cr0_w, se_w_pi = se_w_pi, se_sharp_w_pi = se_sharp_w_pi,
    ci_w_pi = ci_w_pi, ci_sharp_w_pi = ci_sharp_w_pi,
    sigma_tau_sq_w = sig2_w, sigma_tau_w = sig_w, is_negative = is_neg,
    T_w = T_w, p_value_w = p_primary, p_value_w_norm = p_norm, p_value_w_t = p_t,
    warnings = flags
  ), class = "ce_weighted")
}
