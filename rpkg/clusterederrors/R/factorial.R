# Multi-attribute factorial / rating conjoint estimator (with IPW, survey
# weights, additive/Lin covariates, and stratum-conditional restricted designs).

build_nan_factorial_table <- function(coef_names) {
  n <- length(coef_names)
  data.frame(
    term = coef_names,
    estimate = rep(NaN, n),
    V_hc0 = rep(NaN, n),
    V_hc2 = rep(NaN, n),
    V_cr0 = rep(NaN, n),
    C = rep(NaN, n),
    C_sharp = rep(NaN, n),
    V_q = rep(NaN, n),
    V_sharp_q = rep(NaN, n),
    V_lin_q = rep(NaN, n),
    se_hc2 = rep(NaN, n),
    se_cr0 = rep(NaN, n),
    se_q = rep(NaN, n),
    se_sharp_q = rep(NaN, n),
    se_lin_q = rep(NaN, n),
    ci_q_low = rep(NaN, n),
    ci_q_high = rep(NaN, n),
    ci_sharp_q_low = rep(NaN, n),
    ci_sharp_q_high = rep(NaN, n),
    sigma_tau_sq_hat = rep(NaN, n),
    sigma_tau_hat = rep(NaN, n),
    is_negative = rep(FALSE, n),
    se_sigma_tau_sq_naive = rep(NaN, n),
    T = rep(NaN, n),
    p_value = rep(NaN, n),
    p_value_bh = rep(NaN, n),
    p_value_norm = rep(NaN, n),
    p_value_t = rep(NaN, n),
    stringsAsFactors = FALSE
  )
}

#' Multi-Attribute Factorial and Rating Conjoint Estimator
#'
#' Estimates multi-attribute AMCEs, finite-population interpolated and sharpened
#' variances, and moderator-free heterogeneity statistics (with optional
#' profile IPW, survey weights, additive or Lin-interacted moderators, and
#' stratum-conditional restricted-conjoint adjustment).
#'
#' @param data A \code{data.frame} with one row per \code{(respondent, round)}.
#' @param formula Optional two-sided formula \code{outcome ~ attr1 + attr2 + ...}.
#'   Overrides \code{outcome} and \code{attributes}.
#' @param attributes Character vector of attribute column names.
#' @param respondent Respondent ID column name.
#' @param round Round ID column name.
#' @param outcome Outcome column name.
#' @param reference_levels Optional named list/vector mapping attribute names to
#'   omitted baseline levels.
#' @param pre_encoded Logical; if \code{TRUE}, treat \code{attributes} columns
#'   as numeric pre-encoded regressors.
#' @param profile_ipw Optional column name of strictly positive profile-level
#'   IPW weights.
#' @param weight Optional column name of strictly positive respondent-constant
#'   survey weights (uses linear Hajek weights for heterogeneity).
#' @param inclusion_prob Optional column name of respondent-constant inclusion
#'   probabilities in \code{[0, 1]}. Mutually exclusive with \code{q}.
#' @param stratum Optional stratum column for restricted conjoints with
#'   prohibited profile combinations.
#' @param stratum_weights Optional named numeric vector of positive target
#'   weights summing to 1 over common-support strata (defaults to empirical shares).
#' @param covariates Optional character vector of pre-treatment covariate columns.
#' @param lin Logical; if \code{TRUE}, center respondent-level covariates and
#'   interact them with all attributes (Lin 2013) to estimate residual
#'   heterogeneity \eqn{\sigma_{\tau \mid Z}^2}.
#' @param categorical_covariates Optional subset of \code{covariates} forced to
#'   dummy encoding.
#' @param covariate_reference_levels Optional named list/vector of baseline
#'   levels for categorical covariates.
#' @param q Optional scalar sampling share in \code{[0, 1]} (defaults to \code{0}).
#' @param alpha Significance level in \code{(0, 1)}.
#' @param inference Reference distribution: \code{"normal"}, \code{"t"}, or
#'   \code{"auto"}.
#'
#' @return An object of S3 class \code{"ce_factorial"}.
#' @export
estimate_factorial <- function(
    data,
    formula = NULL,
    attributes = NULL,
    respondent = "respondent",
    round = "round",
    outcome = "outcome",
    reference_levels = NULL,
    pre_encoded = FALSE,
    profile_ipw = NULL,
    weight = NULL,
    inclusion_prob = NULL,
    stratum = NULL,
    stratum_weights = NULL,
    covariates = NULL,
    lin = FALSE,
    categorical_covariates = NULL,
    covariate_reference_levels = NULL,
    q = NULL,
    alpha = 0.05,
    inference = c("normal", "t", "auto")
) {
  if (!is.null(formula)) {
    parsed <- parse_ce_formula(formula)
    outcome <- parsed$outcome
    attributes <- parsed$rhs
  }
  if (is.null(attributes) || length(attributes) == 0L) {
    stop("Specify either `formula` or a non-empty character vector `attributes`.", call. = FALSE)
  }
  if (!is.null(stratum_weights) && is.null(stratum)) {
    stop("`stratum_weights` requires `stratum` to be specified.", call. = FALSE)
  }
  if (!is.null(inclusion_prob) && !is.null(q)) {
    stop("Specify at most one of `inclusion_prob` or scalar `q`.", call. = FALSE)
  }

  qf <- validate_q(if (is.null(q)) 0.0 else q)
  af <- validate_alpha(alpha)
  inf_mode <- validate_inference(match.arg(inference))

  req <- c(respondent, round, outcome, as.character(attributes))
  if (!is.null(profile_ipw)) req <- c(req, profile_ipw)
  if (!is.null(weight)) req <- c(req, weight)
  if (!is.null(inclusion_prob)) req <- c(req, inclusion_prob)
  if (!is.null(stratum)) req <- c(req, stratum)
  if (!is.null(covariates)) req <- c(req, as.character(covariates))
  check_dataframe_columns(data, req)
  check_unique_keys(data, c(respondent, round))

  Y <- coerce_numeric_finite(data[[outcome]], outcome)
  rc <- factorize_ids(data[[respondent]])
  resp_codes <- rc$codes
  N <- length(rc$uniques)
  n_S <- nrow(data)
  J_i <- tabulate(resp_codes, nbins = N)
  J_min <- min(J_i)
  J_max <- max(J_i)
  is_balanced <- (J_min == J_max)
  P_S <- sum(as.double(J_i) * as.double(J_i - 1L))

  resolved_inf <- resolve_inference(inf_mode, N)
  use_t <- identical(resolved_inf, "t")
  flags <- character(0)

  has_resp_weights <- !is.null(weight)
  w_resp_vec <- if (has_resp_weights) {
    validate_resp_constant_pos(data[[weight]], resp_codes, N, weight)$resp
  } else {
    rep(1.0, N)
  }
  w_resp_obs <- w_resp_vec[resp_codes]

  w_ipw_vec <- if (!is.null(profile_ipw)) {
    v <- coerce_numeric_finite(data[[profile_ipw]], profile_ipw)
    if (any(v <= 0.0)) stop("`profile_ipw` must be strictly positive.", call. = FALSE)
    v
  } else {
    rep(1.0, n_S)
  }
  w_tot <- w_resp_obs * w_ipw_vec

  pi_resp <- if (!is.null(inclusion_prob)) {
    validate_resp_constant_prob(data[[inclusion_prob]], resp_codes, N, inclusion_prob)$resp
  } else {
    NULL
  }
  pi_vec <- if (is.null(pi_resp)) rep(qf, N) else pi_resp

  is_strat <- !is.null(stratum)
  if (!is_strat) {
    dm <- build_reference_dummy_matrix_meta(
      data, attributes = attributes, reference_levels = reference_levels,
      pre_encoded = pre_encoded
    )
    W <- dm$W
    base_names <- dm$coef_names
    resolved_refs <- dm$reference_levels
    coef_names <- base_names

    if (!is.null(covariates) && length(covariates) > 0L) {
      aug <- augment_design_with_covariates(
        W, base_names, data, resp_codes, N,
        covariates = covariates, lin = lin,
        categorical_covariates = categorical_covariates,
        covariate_reference_levels = covariate_reference_levels,
        w_resp = if (has_resp_weights) w_resp_vec else NULL
      )
      W <- aug$W
      coef_names <- aug$coef_names
      resolved_refs <- c(resolved_refs, aug$reference_levels)
    }

    p_dim <- ncol(W)
    K_X <- p_dim - 1L
    sol <- solve_wls_bread(W, w_tot)
    if (!sol$ok) {
      flags <- c(flags, "singular_design")
      return(structure(list(
        N = N, n_S = n_S, P_S = P_S, J_min = J_min, J_max = J_max,
        is_balanced = is_balanced, q = qf, alpha = af, inference = resolved_inf,
        weighted_ipw = !is.null(profile_ipw), respondent_weighted = has_resp_weights,
        stratum_conditional = FALSE, coef_names = coef_names,
        attribute_terms = base_names, reference_levels = resolved_refs,
        beta_hat = rep(NaN, p_dim),
        V_hc0 = matrix(NaN, p_dim, p_dim), V_hc2 = matrix(NaN, p_dim, p_dim),
        V_cr0 = matrix(NaN, p_dim, p_dim), C_matrix = matrix(NaN, p_dim, p_dim),
        V_q_matrix = matrix(NaN, p_dim, p_dim), Sigma_tau_hat = matrix(NaN, K_X, K_X),
        table = build_nan_factorial_table(coef_names),
        warnings = flags
      ), class = "ce_factorial"))
    }
    H <- sol$H
    beta_hat <- as.numeric(H %*% crossprod(W, w_tot * Y))
    e_hat <- Y - as.numeric(W %*% beta_hat)
    u_raw <- W * (w_ipw_vec * e_hat)
    u <- u_raw * w_resp_obs
    u_tilde_raw <- u_raw %*% H

    h <- w_tot * rowSums((W %*% H) * W)
    leverage_valid <- all(h < 1.0 - 1e-12)
    if (!leverage_valid) flags <- c(flags, "leverage_one")

    if (leverage_valid) {
      meat_hc2 <- crossprod(u / (1.0 - h), u)
      V_hc2 <- H %*% meat_hc2 %*% H
    } else {
      V_hc2 <- matrix(NaN, p_dim, p_dim)
    }
  } else {
    strata_chr <- as.character(data[[stratum]])
    omega_map <- resolve_stratum_weights(strata_chr, stratum_weights)
    in_r0 <- strata_chr %in% names(omega_map)
    r0_idx <- which(in_r0)
    if (length(r0_idx) == 0L) {
      stop("No rows match any stratum key in `stratum_weights`.", call. = FALSE)
    }
    df_r0 <- data[r0_idx, , drop = FALSE]
    dm <- build_reference_dummy_matrix_meta(
      df_r0, attributes = attributes, reference_levels = reference_levels,
      pre_encoded = pre_encoded
    )
    W_r0 <- dm$W
    base_names <- dm$coef_names
    resolved_refs <- dm$reference_levels
    coef_names <- base_names

    if (!is.null(covariates) && length(covariates) > 0L) {
      rc_r0 <- factorize_ids(df_r0[[respondent]])
      N_r0 <- length(rc_r0$uniques)
      w_r0 <- if (has_resp_weights) {
        validate_resp_constant_pos(df_r0[[weight]], rc_r0$codes, N_r0, weight)$resp
      } else {
        NULL
      }
      aug <- augment_design_with_covariates(
        W_r0, base_names, df_r0, rc_r0$codes, N_r0,
        covariates = covariates, lin = lin,
        categorical_covariates = categorical_covariates,
        covariate_reference_levels = covariate_reference_levels,
        w_resp = w_r0
      )
      W_r0 <- aug$W
      coef_names <- aug$coef_names
      resolved_refs <- c(resolved_refs, aug$reference_levels)
    }

    p_dim <- ncol(W_r0)
    K_X <- p_dim - 1L
    strata_r0 <- strata_chr[r0_idx]
    Y_r0 <- Y[r0_idx]

    beta_hat <- numeric(p_dim)
    u_tilde_raw <- matrix(0.0, nrow = n_S, ncol = p_dim)
    V_hc2 <- matrix(0.0, nrow = p_dim, ncol = p_dim)
    leverage_valid <- TRUE
    design_ok <- TRUE

    for (s_key in names(omega_map)) {
      omega_s <- omega_map[[s_key]]
      loc_idx <- which(strata_r0 == s_key)
      if (length(loc_idx) == 0L) {
        flags <- c(flags, "empty_stratum")
        design_ok <- FALSE
        break
      }
      glob_idx <- r0_idx[loc_idx]
      W_s <- W_r0[loc_idx, , drop = FALSE]
      Y_s <- Y_r0[loc_idx]
      w_tot_s <- w_tot[glob_idx]
      w_ipw_s <- w_ipw_vec[glob_idx]
      w_resp_s <- w_resp_obs[glob_idx]

      sol_s <- solve_wls_bread(W_s, w_tot_s)
      if (!sol_s$ok) {
        flags <- c(flags, "singular_stratum_design")
        design_ok <- FALSE
        break
      }
      H_s <- sol_s$H
      beta_s <- as.numeric(H_s %*% crossprod(W_s, w_tot_s * Y_s))
      e_s <- Y_s - as.numeric(W_s %*% beta_s)
      u_raw_s <- W_s * (w_ipw_s * e_s)
      u_tilde_raw_s <- u_raw_s %*% H_s
      h_s <- w_tot_s * rowSums((W_s %*% H_s) * W_s)
      if (any(h_s >= 1.0 - 1e-12)) {
        leverage_valid <- FALSE
        flags <- unique(c(flags, "stratum_leverage_one"))
      } else {
        u_tilde_w_s <- u_tilde_raw_s * w_resp_s
        V_hc2 <- V_hc2 + (omega_s^2) * crossprod(u_tilde_w_s / (1.0 - h_s), u_tilde_w_s)
      }
      beta_hat <- beta_hat + omega_s * beta_s
      u_tilde_raw[glob_idx, ] <- omega_s * u_tilde_raw_s
    }

    if (!design_ok) {
      return(structure(list(
        N = N, n_S = n_S, P_S = P_S, J_min = J_min, J_max = J_max,
        is_balanced = is_balanced, q = qf, alpha = af, inference = resolved_inf,
        weighted_ipw = !is.null(profile_ipw), respondent_weighted = has_resp_weights,
        stratum_conditional = TRUE, coef_names = coef_names,
        attribute_terms = base_names, reference_levels = resolved_refs,
        beta_hat = rep(NaN, p_dim),
        V_hc0 = matrix(NaN, p_dim, p_dim), V_hc2 = matrix(NaN, p_dim, p_dim),
        V_cr0 = matrix(NaN, p_dim, p_dim), C_matrix = matrix(NaN, p_dim, p_dim),
        V_q_matrix = matrix(NaN, p_dim, p_dim), Sigma_tau_hat = matrix(NaN, K_X, K_X),
        table = build_nan_factorial_table(coef_names),
        warnings = flags
      ), class = "ce_factorial"))
    }
    if (!leverage_valid) V_hc2 <- matrix(NaN, p_dim, p_dim)
  }

  # Transformed score aggregations across respondents
  U_tilde_raw_i <- group_sum_mat(u_tilde_raw, resp_codes, N)
  sum_utilde_raw2_i <- group_sum_mat(u_tilde_raw * u_tilde_raw, resp_codes, N)
  c_i_raw_trans <- U_tilde_raw_i * U_tilde_raw_i - sum_utilde_raw2_i
  c_i_raw_trans[J_i == 1L, ] <- 0.0
  c_i_w_trans <- c_i_raw_trans * (w_resp_vec * w_resp_vec)

  u_tilde_w <- u_tilde_raw * w_resp_obs
  U_tilde_w_i <- U_tilde_raw_i * w_resp_vec
  V_hc0 <- crossprod(u_tilde_w)
  V_cr0 <- crossprod(U_tilde_w_i)
  C_matrix <- V_cr0 - V_hc0

  if (leverage_valid) {
    if (is.null(pi_resp)) {
      V_q_matrix <- V_hc2 + (1.0 - qf) * C_matrix
    } else {
      one_m_pi_resp <- 1.0 - pi_vec
      one_m_pi_obs <- one_m_pi_resp[resp_codes]
      C_pi_mat <- crossprod(U_tilde_w_i * one_m_pi_resp, U_tilde_w_i) -
        crossprod(u_tilde_w * one_m_pi_obs, u_tilde_w)
      V_q_matrix <- V_hc2 + C_pi_mat
    }
  } else {
    V_q_matrix <- matrix(NaN, p_dim, p_dim)
  }

  W_tot <- sum(w_resp_vec * as.double(J_i))
  P_S_w <- sum(w_resp_vec * as.double(J_i) * as.double(J_i - 1L))
  can_est_het <- (N >= 2L) && (P_S > 0.0) && (P_S_w > 0.0)

  if (!can_est_het) {
    if (N < 2L) flags <- c(flags, "insufficient_respondents")
    if (P_S <= 0.0) flags <- c(flags, "no_repeated_rounds")
    Sigma_tau_hat <- matrix(NaN, K_X, K_X)
    scale_het <- NaN
  } else {
    scale_het <- (W_tot * W_tot) / P_S_w
    if (!has_resp_weights) {
      Sigma_tau_hat <- scale_het * C_matrix[-1L, -1L, drop = FALSE]
    } else {
      C_lin_mat <- crossprod(U_tilde_raw_i * w_resp_vec, U_tilde_raw_i) -
        crossprod(u_tilde_raw * w_resp_obs, u_tilde_raw)
      Sigma_tau_hat <- scale_het * C_lin_mat[-1L, -1L, drop = FALSE]
    }
  }
  rownames(Sigma_tau_hat) <- coef_names
  colnames(Sigma_tau_hat) <- coef_names

  multi <- (J_i >= 2L)
  has_multi <- any(multi)
  denom_j <- if (has_multi) as.double(J_i[multi] - 1L) else NULL

  n_terms <- length(coef_names)
  tab <- build_nan_factorial_table(coef_names)

  for (idx_k in seq_len(n_terms)) {
    col_i <- idx_k + 1L
    est <- beta_hat[col_i]
    v_hc0_k <- V_hc0[col_i, col_i]
    v_hc2_k <- V_hc2[col_i, col_i]
    v_cr0_k <- V_cr0[col_i, col_i]
    c_w_vec <- c_i_w_trans[, col_i]
    c_k <- sum(c_w_vec)

    if (P_S > 0.0 && has_multi) {
      c_sharp_k <- sum(c_w_vec[multi] / denom_j)
      c_sharp_pi_k <- sum(pi_vec[multi] * c_w_vec[multi] / denom_j)
    } else {
      c_sharp_k <- 0.0
      c_sharp_pi_k <- 0.0
    }

    if (leverage_valid) {
      if (is.null(pi_resp)) {
        v_q_k <- v_hc2_k + (1.0 - qf) * c_k
        v_sharp_k <- v_q_k - qf * max(c_sharp_k, 0.0)
        v_lin_k <- v_q_k - qf * c_sharp_k
      } else {
        v_q_k <- v_hc2_k + sum((1.0 - pi_vec) * c_w_vec)
        v_sharp_k <- v_q_k - max(c_sharp_pi_k, 0.0)
        v_lin_k <- v_q_k - c_sharp_pi_k
      }
    } else {
      v_q_k <- NaN
      v_sharp_k <- NaN
      v_lin_k <- NaN
    }

    se_hc2_k <- safe_sqrt(v_hc2_k)
    se_cr0_k <- safe_sqrt(v_cr0_k)
    se_q_k <- safe_sqrt(v_q_k)
    se_sharp_k <- safe_sqrt(v_sharp_k)
    se_lin_k <- safe_sqrt(v_lin_k)

    ci_q_all <- compute_ci(est, se_q_k, af, N)
    ci_sh_all <- compute_ci(est, se_sharp_k, af, N)
    ci_q_k <- if (use_t) ci_q_all$t else ci_q_all$norm
    ci_sh_k <- if (use_t) ci_sh_all$t else ci_sh_all$norm

    if (can_est_het) {
      z_vec <- w_resp_vec * c_i_raw_trans[, col_i]
      sig2_k <- scale_het * sum(z_vec)
      is_neg_k <- (sig2_k < 0.0)
      sig_k <- sqrt(max(sig2_k, 0.0))
      z_bar_k <- mean(z_vec)
      s_z_k <- sample_sd_exact(z_vec)
      se_sig2_naive_k <- scale_het * sqrt(N) * s_z_k
      st <- studentize_one_sided(sqrt(N) * z_bar_k, s_z_k, N, "zero_se")
      if (!is.null(st$flag)) flags <- unique(c(flags, st$flag))
      t_k <- st$stat
      p_norm_k <- st$p_norm
      p_t_k <- st$p_t
      p_k <- if (use_t) p_t_k else p_norm_k
    } else {
      sig2_k <- NaN
      is_neg_k <- FALSE
      sig_k <- NaN
      se_sig2_naive_k <- NaN
      t_k <- NaN
      p_norm_k <- NaN
      p_t_k <- NaN
      p_k <- NaN
    }

    tab$estimate[idx_k] <- est
    tab$V_hc0[idx_k] <- v_hc0_k
    tab$V_hc2[idx_k] <- v_hc2_k
    tab$V_cr0[idx_k] <- v_cr0_k
    tab$C[idx_k] <- c_k
    tab$C_sharp[idx_k] <- c_sharp_k
    tab$V_q[idx_k] <- v_q_k
    tab$V_sharp_q[idx_k] <- v_sharp_k
    tab$V_lin_q[idx_k] <- v_lin_k
    tab$se_hc2[idx_k] <- se_hc2_k
    tab$se_cr0[idx_k] <- se_cr0_k
    tab$se_q[idx_k] <- se_q_k
    tab$se_sharp_q[idx_k] <- se_sharp_k
    tab$se_lin_q[idx_k] <- se_lin_k
    tab$ci_q_low[idx_k] <- ci_q_k[1L]
    tab$ci_q_high[idx_k] <- ci_q_k[2L]
    tab$ci_sharp_q_low[idx_k] <- ci_sh_k[1L]
    tab$ci_sharp_q_high[idx_k] <- ci_sh_k[2L]
    tab$sigma_tau_sq_hat[idx_k] <- sig2_k
    tab$sigma_tau_hat[idx_k] <- sig_k
    tab$is_negative[idx_k] <- is_neg_k
    tab$se_sigma_tau_sq_naive[idx_k] <- se_sig2_naive_k
    tab$T[idx_k] <- t_k
    tab$p_value[idx_k] <- p_k
    tab$p_value_norm[idx_k] <- p_norm_k
    tab$p_value_t[idx_k] <- p_t_k
  }

  # BH FDR adjustment over attribute contrasts
  attr_idx <- which(tab$term %in% base_names & is.finite(tab$p_value))
  if (length(attr_idx) > 0L) {
    tab$p_value_bh[attr_idx] <- stats::p.adjust(tab$p_value[attr_idx], method = "BH")
  }

  names(beta_hat) <- c("(Intercept)", coef_names)
  structure(list(
    N = N, n_S = n_S, P_S = P_S, J_min = J_min, J_max = J_max,
    is_balanced = is_balanced, q = qf, alpha = af, inference = resolved_inf,
    weighted_ipw = !is.null(profile_ipw), respondent_weighted = has_resp_weights,
    stratum_conditional = is_strat, coef_names = coef_names,
    attribute_terms = base_names, reference_levels = resolved_refs,
    beta_hat = beta_hat,
    V_hc0 = V_hc0, V_hc2 = V_hc2, V_cr0 = V_cr0,
    C_matrix = C_matrix, V_q_matrix = V_q_matrix, Sigma_tau_hat = Sigma_tau_hat,
    table = tab, warnings = flags
  ), class = "ce_factorial")
}
