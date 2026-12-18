# Forced-choice K-profile conjoint cross-task estimator (K >= 2 profiles/task).

#' Scale a No-Tie Paired Profile-Difference Estimate or Variance
#'
#' In a \eqn{K = 2} paired forced-choice conjoint where attribute \eqn{\ell}
#' has \eqn{m_\ell \ge 2} uniformly randomized levels forced to differ across
#' the two profiles in a task, the stacked-profile AMCE equals
#' \eqn{f_\ell = m_\ell / (m_\ell - 1)} times the profile-difference slope
#' (and variances scale by \eqn{f_\ell^2}).
#'
#' @param value Numeric scalar or vector to scale.
#' @param n_levels Integer number of attribute levels \eqn{m_\ell \ge 2}.
#' @param is_variance Logical; if \code{TRUE}, multiply by \eqn{f_\ell^2}.
#' @return Scaled numeric value(s).
#' @export
scale_no_tie_profile_diff <- function(value, n_levels, is_variance = FALSE) {
  if (!is.numeric(n_levels) || length(n_levels) != 1L || !is.finite(n_levels) ||
      n_levels != floor(n_levels) || n_levels < 2) {
    stop("`n_levels` must be an integer >= 2.", call. = FALSE)
  }
  factor_val <- as.numeric(n_levels) / as.numeric(n_levels - 1)
  mult <- if (isTRUE(is_variance)) factor_val^2 else factor_val
  value * mult
}

detect_zero_tie_attributes <- function(data, task_codes, profiles_per_task, attr_cols) {
  pair_mask <- (profiles_per_task[task_codes] == 2L)
  if (!any(pair_mask)) return(character(0))
  idx_global <- which(pair_mask)
  ord <- order(task_codes[idx_global])
  idx_sorted <- idx_global[ord]
  n_pairs <- length(idx_sorted) %/% 2L
  idx_p1 <- idx_sorted[seq(1L, 2L * n_pairs - 1L, by = 2L)]
  idx_p2 <- idx_sorted[seq(2L, 2L * n_pairs, by = 2L)]
  zero_tie <- character(0)
  for (col_name in attr_cols) {
    vals <- data[[col_name]]
    if (all(vals[idx_p1] != vals[idx_p2])) {
      zero_tie <- c(zero_tie, col_name)
    }
  }
  zero_tie
}

resolve_no_tie_factors <- function(
    no_tie_profiles, data, task_codes, profiles_per_task, K,
    attr_cols, term_to_attr, attr_n_levels
) {
  flags <- character(0)
  if (isFALSE(no_tie_profiles)) {
    return(list(active = FALSE, factors = numeric(0), flags = flags))
  }
  attr_factors <- rep(1.0, length(attr_cols))
  names(attr_factors) <- attr_cols

  if (isTRUE(no_tie_profiles)) {
    if (K != 2L) {
      flags <- c(flags, "no_tie_scaling_requires_K_equals_2")
      tf <- rep(1.0, length(term_to_attr))
      names(tf) <- names(term_to_attr)
      return(list(active = TRUE, factors = tf, flags = flags))
    }
    zt <- detect_zero_tie_attributes(data, task_codes, profiles_per_task, attr_cols)
    for (a in zt) {
      m_l <- attr_n_levels[[a]]
      if (m_l >= 2L) attr_factors[[a]] <- as.numeric(m_l) / as.numeric(m_l - 1L)
    }
  } else if (is.numeric(no_tie_profiles) && !is.null(names(no_tie_profiles))) {
    unknown <- setdiff(names(no_tie_profiles), attr_cols)
    if (length(unknown) > 0L) {
      stop(sprintf("`no_tie_profiles` specified unknown attribute(s): %s.",
                   paste(unknown, collapse = ", ")), call. = FALSE)
    }
    if (K != 2L) flags <- c(flags, "no_tie_scaling_requires_K_equals_2")
    for (a in names(no_tie_profiles)) {
      m_val <- no_tie_profiles[[a]]
      if (!is.finite(m_val) || m_val != floor(m_val) || m_val < 2) {
        stop(sprintf("`no_tie_profiles` level count for '%s' must be integer >= 2.", a),
             call. = FALSE)
      }
      attr_factors[[a]] <- as.numeric(m_val) / as.numeric(m_val - 1)
    }
  } else if (is.character(no_tie_profiles)) {
    unknown <- setdiff(no_tie_profiles, attr_cols)
    if (length(unknown) > 0L) {
      stop(sprintf("`no_tie_profiles` specified unknown attribute(s): %s.",
                   paste(unknown, collapse = ", ")), call. = FALSE)
    }
    if (K != 2L) flags <- c(flags, "no_tie_scaling_requires_K_equals_2")
    for (a in no_tie_profiles) {
      m_l <- attr_n_levels[[a]]
      if (m_l < 2L) stop(sprintf("Attribute '%s' needs >= 2 levels.", a), call. = FALSE)
      attr_factors[[a]] <- as.numeric(m_l) / as.numeric(m_l - 1L)
    }
  } else {
    stop("`no_tie_profiles` must be FALSE, TRUE, a character vector, or a named integer vector.",
         call. = FALSE)
  }

  tf <- vapply(names(term_to_attr), function(tm) {
    a <- term_to_attr[[tm]]
    if (a %in% names(attr_factors)) attr_factors[[a]] else 1.0
  }, numeric(1L))
  names(tf) <- names(term_to_attr)
  list(active = TRUE, factors = tf, flags = flags)
}

build_nan_fc_table <- function(coef_names) {
  n <- length(coef_names)
  data.frame(
    term = coef_names,
    estimate = rep(NaN, n),
    V_cr0_task = rep(NaN, n),
    V_task = rep(NaN, n),
    V_cr0_resp = rep(NaN, n),
    C_cross = rep(NaN, n),
    C_cross_sharp = rep(NaN, n),
    V_fc_q = rep(NaN, n),
    V_fc_sharp_q = rep(NaN, n),
    V_fc_lin_q = rep(NaN, n),
    se_task = rep(NaN, n),
    se_cr0_resp = rep(NaN, n),
    se_fc_q = rep(NaN, n),
    se_fc_sharp_q = rep(NaN, n),
    ci_fc_q_low = rep(NaN, n),
    ci_fc_q_high = rep(NaN, n),
    ci_fc_sharp_q_low = rep(NaN, n),
    ci_fc_sharp_q_high = rep(NaN, n),
    sigma_tau_task_sq_hat = rep(NaN, n),
    sigma_tau_task_hat = rep(NaN, n),
    is_negative = rep(FALSE, n),
    se_sigma_tau_sq_naive = rep(NaN, n),
    T_cross = rep(NaN, n),
    p_value_cross = rep(NaN, n),
    p_value_cross_bh = rep(NaN, n),
    p_value_cross_norm = rep(NaN, n),
    p_value_cross_t = rep(NaN, n),
    stringsAsFactors = FALSE
  )
}

#' Forced-Choice Conjoint Cross-Task Variance and Heterogeneity Estimator
#'
#' Implements cross-task score aggregation (\eqn{\mathbf{C}_{\mathrm{cross}} =
#' \hat{\mathbf{V}}_{\mathrm{CR0}} - \hat{\mathbf{V}}_{\mathrm{task}}}) for
#' forced-choice conjoints with \eqn{K \ge 2} profiles per task, eliminating
#' mechanical within-task zero-sum bias while restoring finite-population
#' variance sharpening (with \eqn{T_i - 1}) and moderator-free heterogeneity
#' estimation across tasks.
#'
#' @param data A \code{data.frame} with one row per \code{(respondent, task, profile)}.
#' @param formula Optional two-sided formula \code{outcome ~ attr1 + attr2 + ...}.
#'   Overrides \code{outcome} and \code{attributes}.
#' @param respondent Respondent ID column name.
#' @param task Choice-task ID column name.
#' @param profile Profile-within-task ID column name.
#' @param outcome Outcome column name (e.g., binary choice indicator).
#' @param treatment Optional single binary treatment column (mutually exclusive
#'   with \code{attributes} and \code{formula}).
#' @param attributes Optional character vector of attribute column names.
#' @param reference_levels Optional named list/vector of omitted baseline levels.
#' @param pre_encoded Logical; if \code{TRUE}, use \code{attributes} directly as
#'   numeric regressors.
#' @param weight Optional respondent-constant survey weight column.
#' @param inclusion_prob Optional respondent-constant inclusion probability column.
#' @param profile_ipw Optional strictly positive profile-level IPW weight column.
#' @param stratum Optional stratum column for restricted conjoints with
#'   prohibited profile combinations.
#' @param stratum_weights Optional named numeric vector of positive target
#'   stratum weights summing to 1.
#' @param no_tie_profiles \code{FALSE} (default), \code{TRUE} (auto-detect
#'   zero-tie attributes at \eqn{K = 2}), character vector of attribute names,
#'   or named integer vector mapping attribute names to level counts \eqn{m_\ell}.
#' @param no_tie_target Either \code{"amce"} (default) or \code{"profile_diff"}.
#' @param covariates Optional character vector of pre-treatment covariates.
#' @param lin Logical; if \code{TRUE}, include centered respondent covariates
#'   and attribute interactions (Lin 2013).
#' @param categorical_covariates Optional subset of \code{covariates} forced to
#'   dummy encoding.
#' @param covariate_reference_levels Optional baseline levels for categorical covariates.
#' @param q Optional scalar sampling share in \code{[0, 1]} (defaults to \code{0}).
#' @param alpha Significance level in \code{(0, 1)}.
#' @param inference Reference distribution: \code{"normal"}, \code{"t"}, or
#'   \code{"auto"}.
#' @param allow_incomplete_tasks Logical; if \code{TRUE}, allow tasks with fewer
#'   than \eqn{K} profiles (sets flag \code{"incomplete_tasks_present"}).
#'
#' @return An object of S3 class \code{"ce_forced_choice"}.
#' @export
estimate_forced_choice <- function(
    data,
    formula = NULL,
    respondent = "respondent",
    task = "task",
    profile = "profile",
    outcome = "outcome",
    treatment = NULL,
    attributes = NULL,
    reference_levels = NULL,
    pre_encoded = FALSE,
    weight = NULL,
    inclusion_prob = NULL,
    profile_ipw = NULL,
    stratum = NULL,
    stratum_weights = NULL,
    no_tie_profiles = FALSE,
    no_tie_target = c("amce", "profile_diff"),
    covariates = NULL,
    lin = FALSE,
    categorical_covariates = NULL,
    covariate_reference_levels = NULL,
    q = NULL,
    alpha = 0.05,
    inference = c("normal", "t", "auto"),
    allow_incomplete_tasks = FALSE
) {
  if (!is.null(formula)) {
    parsed <- parse_ce_formula(formula)
    outcome <- parsed$outcome
    attributes <- parsed$rhs
    treatment <- NULL
  }
  no_tie_target <- match.arg(no_tie_target)
  if (!is.null(inclusion_prob) && !is.null(q)) {
    stop("Specify at most one of `inclusion_prob` or scalar `q`.", call. = FALSE)
  }
  if (!is.null(stratum_weights) && is.null(stratum)) {
    stop("`stratum_weights` requires `stratum` to be specified.", call. = FALSE)
  }
  if (is.null(treatment) == is.null(attributes)) {
    stop("Specify exactly one of `formula`, `attributes`, or `treatment`.", call. = FALSE)
  }

  qf <- validate_q(if (is.null(q)) 0.0 else q)
  af <- validate_alpha(alpha)
  inf_mode <- validate_inference(match.arg(inference))

  attr_cols <- if (!is.null(treatment)) treatment else as.character(attributes)
  req <- c(respondent, task, profile, outcome, attr_cols)
  if (!is.null(weight)) req <- c(req, weight)
  if (!is.null(inclusion_prob)) req <- c(req, inclusion_prob)
  if (!is.null(profile_ipw)) req <- c(req, profile_ipw)
  if (!is.null(stratum)) req <- c(req, stratum)
  if (!is.null(covariates)) req <- c(req, as.character(covariates))
  check_dataframe_columns(data, req)
  check_unique_keys(data, c(respondent, task, profile))

  Y <- coerce_numeric_finite(data[[outcome]], outcome)
  rc <- factorize_ids(data[[respondent]])
  resp_codes <- rc$codes
  N <- length(rc$uniques)
  n_S <- nrow(data)

  tc <- factorize_pair_ids(data[[respondent]], data[[task]])
  task_codes <- tc$codes
  n_T <- tc$n_groups
  profiles_per_task <- tabulate(task_codes, nbins = n_T)
  K_min <- min(profiles_per_task)
  K_max <- max(profiles_per_task)

  flags <- character(0)
  if (!isTRUE(allow_incomplete_tasks)) {
    if (K_min != K_max || K_min < 2L) {
      stop(sprintf(
        "Forced-choice mode requires constant K >= 2 profiles per task; observed %d to %d.",
        K_min, K_max
      ), call. = FALSE)
    }
    K <- K_min
  } else {
    if (K_max < 2L) stop("Forced-choice mode requires K >= 2 profiles per task.", call. = FALSE)
    K <- K_max
    if (K_min != K_max) flags <- c(flags, "incomplete_tasks_present")
  }

  first_task_row <- match(seq_len(n_T), task_codes)
  task_resp <- resp_codes[first_task_row]
  T_i <- tabulate(task_resp, nbins = N)
  T_min <- min(T_i)
  T_max <- max(T_i)
  is_balanced <- (T_min == T_max)
  P_T <- sum(as.double(T_i) * as.double(T_i - 1L))

  has_resp_weights <- !is.null(weight)
  w_resp_vec <- if (has_resp_weights) {
    validate_resp_constant_pos(data[[weight]], resp_codes, N, weight)$resp
  } else {
    rep(1.0, N)
  }
  w_resp_obs <- w_resp_vec[resp_codes]
  w_resp_task <- w_resp_vec[task_resp]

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

  resolved_inf <- resolve_inference(inf_mode, N)
  use_t <- identical(resolved_inf, "t")

  # Unit-sum outcome diagnostic
  complete_mask <- (profiles_per_task == K)
  task_y_sum <- group_sum_vec(Y, task_codes, n_T)
  if (any(complete_mask) && max(abs(task_y_sum[complete_mask] - 1.0)) > 1e-8) {
    flags <- c(flags, "non_unit_task_outcome_sum")
  }

  is_strat <- !is.null(stratum)
  if (!is_strat) {
    if (!is.null(treatment)) {
      D <- coerce_binary(data[[treatment]], treatment)
      W <- cbind(1.0, D)
      base_names <- treatment
      resolved_refs <- list()
      term_to_attr <- stats::setNames(treatment, treatment)
      attr_n_levels <- stats::setNames(2L, treatment)
    } else {
      dm <- build_reference_dummy_matrix_meta(
        data, attributes = attributes, reference_levels = reference_levels,
        pre_encoded = pre_encoded
      )
      W <- dm$W
      base_names <- dm$coef_names
      resolved_refs <- dm$reference_levels
      term_to_attr <- dm$term_to_attr
      attr_n_levels <- dm$attr_n_levels
    }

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

    nt <- resolve_no_tie_factors(
      no_tie_profiles, data, task_codes, profiles_per_task, K,
      attr_cols, term_to_attr, attr_n_levels
    )
    no_tie_active <- nt$active
    no_tie_factors <- nt$factors
    flags <- unique(c(flags, nt$flags))

    p_dim <- ncol(W)
    K_X <- p_dim - 1L
    sol <- solve_wls_bread(W, w_tot)
    if (!sol$ok) {
      flags <- c(flags, "singular_design")
      return(structure(list(
        N = N, n_T = n_T, n_S = n_S, P_T = P_T, K = K,
        T_min = T_min, T_max = T_max, is_balanced = is_balanced,
        q = qf, alpha = af, inference = resolved_inf,
        coef_names = coef_names, attribute_terms = base_names,
        reference_levels = resolved_refs,
        respondent_weighted = has_resp_weights, weighted_ipw = !is.null(profile_ipw),
        stratum_conditional = FALSE, no_tie_active = no_tie_active,
        no_tie_target = no_tie_target, no_tie_factors = no_tie_factors,
        beta_hat = rep(NaN, p_dim),
        V_cr0_task = matrix(NaN, p_dim, p_dim), V_task = matrix(NaN, p_dim, p_dim),
        V_cr0_resp = matrix(NaN, p_dim, p_dim), C_cross = matrix(NaN, p_dim, p_dim),
        V_fc_q_matrix = matrix(NaN, p_dim, p_dim),
        Sigma_tau_task_hat = matrix(NaN, K_X, K_X),
        table = build_nan_fc_table(coef_names),
        warnings = flags
      ), class = "ce_forced_choice"))
    }
    H <- sol$H
    beta_hat <- as.numeric(H %*% crossprod(W, w_tot * Y))
    e_hat <- Y - as.numeric(W %*% beta_hat)
    u_prof_raw <- W * (w_ipw_vec * e_hat)
    u_tilde_prof_raw <- u_prof_raw %*% H
  } else {
    strata_chr <- as.character(data[[stratum]])
    omega_map <- resolve_stratum_weights(strata_chr, stratum_weights)
    in_r0 <- strata_chr %in% names(omega_map)
    r0_idx <- which(in_r0)
    if (length(r0_idx) == 0L) stop("No rows match `stratum_weights`.", call. = FALSE)
    df_r0 <- data[r0_idx, , drop = FALSE]

    if (!is.null(treatment)) {
      D_r0 <- coerce_binary(df_r0[[treatment]], treatment)
      W_r0 <- cbind(1.0, D_r0)
      base_names <- treatment
      resolved_refs <- list()
      term_to_attr <- stats::setNames(treatment, treatment)
      attr_n_levels <- stats::setNames(2L, treatment)
    } else {
      dm <- build_reference_dummy_matrix_meta(
        df_r0, attributes = attributes, reference_levels = reference_levels,
        pre_encoded = pre_encoded
      )
      W_r0 <- dm$W
      base_names <- dm$coef_names
      resolved_refs <- dm$reference_levels
      term_to_attr <- dm$term_to_attr
      attr_n_levels <- dm$attr_n_levels
    }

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

    nt <- resolve_no_tie_factors(
      no_tie_profiles, data, task_codes, profiles_per_task, K,
      attr_cols, term_to_attr, attr_n_levels
    )
    no_tie_active <- nt$active
    no_tie_factors <- nt$factors
    flags <- unique(c(flags, nt$flags))

    p_dim <- ncol(W_r0)
    K_X <- p_dim - 1L
    strata_r0 <- strata_chr[r0_idx]
    Y_r0 <- Y[r0_idx]

    beta_hat <- numeric(p_dim)
    u_tilde_prof_raw <- matrix(0.0, nrow = n_S, ncol = p_dim)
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
      beta_hat <- beta_hat + omega_s * beta_s
      u_tilde_prof_raw[glob_idx, ] <- omega_s * u_tilde_raw_s
    }

    if (!design_ok) {
      return(structure(list(
        N = N, n_T = n_T, n_S = n_S, P_T = P_T, K = K,
        T_min = T_min, T_max = T_max, is_balanced = is_balanced,
        q = qf, alpha = af, inference = resolved_inf,
        coef_names = coef_names, attribute_terms = base_names,
        reference_levels = resolved_refs,
        respondent_weighted = has_resp_weights, weighted_ipw = !is.null(profile_ipw),
        stratum_conditional = TRUE, no_tie_active = no_tie_active,
        no_tie_target = no_tie_target, no_tie_factors = no_tie_factors,
        beta_hat = rep(NaN, p_dim),
        V_cr0_task = matrix(NaN, p_dim, p_dim), V_task = matrix(NaN, p_dim, p_dim),
        V_cr0_resp = matrix(NaN, p_dim, p_dim), C_cross = matrix(NaN, p_dim, p_dim),
        V_fc_q_matrix = matrix(NaN, p_dim, p_dim),
        Sigma_tau_task_hat = matrix(NaN, K_X, K_X),
        table = build_nan_fc_table(coef_names),
        warnings = flags
      ), class = "ce_forced_choice"))
    }
  }

  # Task-level aggregation, then respondent-level aggregation
  U_tilde_task_raw <- group_sum_mat(u_tilde_prof_raw, task_codes, n_T)
  U_tilde_task_w <- U_tilde_task_raw * w_resp_task

  U_tilde_resp_raw <- group_sum_mat(U_tilde_task_raw, task_resp, N)
  U_tilde_resp_w <- U_tilde_resp_raw * w_resp_vec

  V_cr0_task <- crossprod(U_tilde_task_w)
  V_cr0_resp <- crossprod(U_tilde_resp_w)
  C_cross <- V_cr0_resp - V_cr0_task

  if (n_T < 2L) {
    flags <- c(flags, "insufficient_tasks")
    V_task <- matrix(NaN, p_dim, p_dim)
    V_fc_q_matrix <- matrix(NaN, p_dim, p_dim)
  } else {
    V_task <- (n_T / (n_T - 1.0)) * V_cr0_task
    if (is.null(pi_resp)) {
      V_fc_q_matrix <- V_task + (1.0 - qf) * C_cross
    } else {
      one_m_pi_resp <- 1.0 - pi_vec
      one_m_pi_task <- one_m_pi_resp[task_resp]
      C_pi_mat <- crossprod(U_tilde_resp_w * one_m_pi_resp, U_tilde_resp_w) -
        crossprod(U_tilde_task_w * one_m_pi_task, U_tilde_task_w)
      V_fc_q_matrix <- V_task + C_pi_mat
    }
  }

  # Cross-task respondent scores c_i^{cross}
  sum_utilde_task_raw2 <- group_sum_mat(U_tilde_task_raw * U_tilde_task_raw, task_resp, N)
  c_i_raw_cross <- U_tilde_resp_raw * U_tilde_resp_raw - sum_utilde_task_raw2
  c_i_raw_cross[T_i == 1L, ] <- 0.0
  c_i_w_cross <- c_i_raw_cross * (w_resp_vec * w_resp_vec)

  W_T <- sum(w_resp_vec * as.double(T_i))
  P_T_w <- sum(w_resp_vec * as.double(T_i) * as.double(T_i - 1L))
  can_est_het <- (N >= 2L) && (P_T > 0.0) && (P_T_w > 0.0)

  if (!can_est_het) {
    if (N < 2L) flags <- c(flags, "insufficient_respondents")
    if (P_T <= 0.0) flags <- c(flags, "no_repeated_tasks")
    Sigma_tau_task_hat <- matrix(NaN, K_X, K_X)
    scale_het <- NaN
  } else {
    scale_het <- (W_T * W_T) / P_T_w
    if (!has_resp_weights) {
      Sigma_tau_task_hat <- scale_het * C_cross[-1L, -1L, drop = FALSE]
    } else {
      C_lin_cross <- crossprod(U_tilde_resp_raw * w_resp_vec, U_tilde_resp_raw) -
        crossprod(U_tilde_task_raw * w_resp_task, U_tilde_task_raw)
      Sigma_tau_task_hat <- scale_het * C_lin_cross[-1L, -1L, drop = FALSE]
    }
  }

  # Coordinate scaling if no_tie_target == "profile_diff"
  coord_div <- rep(1.0, p_dim)
  if (no_tie_active && identical(no_tie_target, "profile_diff")) {
    for (idx_k in seq_along(coef_names)) {
      nm <- coef_names[idx_k]
      if (nm %in% names(no_tie_factors)) coord_div[idx_k + 1L] <- no_tie_factors[[nm]]
    }
    inv_div <- 1.0 / coord_div
    scale_mat <- outer(inv_div, inv_div)
    beta_hat_out <- beta_hat * inv_div
    V_cr0_task_out <- V_cr0_task * scale_mat
    V_task_out <- V_task * scale_mat
    V_cr0_resp_out <- V_cr0_resp * scale_mat
    C_cross_out <- C_cross * scale_mat
    V_fc_q_matrix_out <- V_fc_q_matrix * scale_mat
    Sigma_tau_task_hat_out <- Sigma_tau_task_hat * outer(inv_div[-1L], inv_div[-1L])
  } else {
    beta_hat_out <- beta_hat
    V_cr0_task_out <- V_cr0_task
    V_task_out <- V_task
    V_cr0_resp_out <- V_cr0_resp
    C_cross_out <- C_cross
    V_fc_q_matrix_out <- V_fc_q_matrix
    Sigma_tau_task_hat_out <- Sigma_tau_task_hat
  }
  rownames(Sigma_tau_task_hat_out) <- coef_names
  colnames(Sigma_tau_task_hat_out) <- coef_names

  multi <- (T_i >= 2L)
  has_multi <- any(multi)
  denom_t <- if (has_multi) as.double(T_i[multi] - 1L) else NULL

  tab <- build_nan_fc_table(coef_names)
  for (idx_k in seq_along(coef_names)) {
    nm <- coef_names[idx_k]
    col_i <- idx_k + 1L
    f_nt <- if (no_tie_active && nm %in% names(no_tie_factors)) no_tie_factors[[nm]] else 1.0
    div_lin <- if (no_tie_active && identical(no_tie_target, "profile_diff")) f_nt else 1.0
    div_var <- div_lin * div_lin

    est <- beta_hat[col_i] / div_lin
    v_cr0_task_k <- V_cr0_task[col_i, col_i] / div_var
    v_task_k <- V_task[col_i, col_i] / div_var
    v_cr0_resp_k <- V_cr0_resp[col_i, col_i] / div_var
    c_w_vec <- c_i_w_cross[, col_i] / div_var
    c_cross_k <- sum(c_w_vec)

    if (P_T > 0.0 && has_multi) {
      c_sharp_k <- sum(c_w_vec[multi] / denom_t)
      c_sharp_pi_k <- sum(pi_vec[multi] * c_w_vec[multi] / denom_t)
    } else {
      c_sharp_k <- 0.0
      c_sharp_pi_k <- 0.0
    }

    if (n_T >= 2L) {
      if (is.null(pi_resp)) {
        v_fc_q_k <- v_task_k + (1.0 - qf) * c_cross_k
        v_fc_sharp_k <- v_fc_q_k - qf * max(c_sharp_k, 0.0)
        v_fc_lin_k <- v_fc_q_k - qf * c_sharp_k
      } else {
        v_fc_q_k <- v_task_k + sum((1.0 - pi_vec) * c_w_vec)
        v_fc_sharp_k <- v_fc_q_k - max(c_sharp_pi_k, 0.0)
        v_fc_lin_k <- v_fc_q_k - c_sharp_pi_k
      }
    } else {
      v_fc_q_k <- NaN
      v_fc_sharp_k <- NaN
      v_fc_lin_k <- NaN
    }

    se_task_k <- safe_sqrt(v_task_k)
    se_cr0_resp_k <- safe_sqrt(v_cr0_resp_k)
    se_fc_q_k <- safe_sqrt(v_fc_q_k)
    se_fc_sharp_k <- safe_sqrt(v_fc_sharp_k)

    ci_q_all <- compute_ci(est, se_fc_q_k, af, N)
    ci_sh_all <- compute_ci(est, se_fc_sharp_k, af, N)
    ci_q_k <- if (use_t) ci_q_all$t else ci_q_all$norm
    ci_sh_k <- if (use_t) ci_sh_all$t else ci_sh_all$norm

    if (can_est_het) {
      z_vec <- w_resp_vec * c_i_raw_cross[, col_i]
      sig2_k <- (scale_het * sum(z_vec)) / div_var
      is_neg_k <- (sig2_k < 0.0)
      sig_k <- sqrt(max(sig2_k, 0.0))
      z_bar_k <- mean(z_vec)
      s_z_k <- sample_sd_exact(z_vec)
      se_sig2_naive_k <- (scale_het * sqrt(N) * s_z_k) / div_var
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
    tab$V_cr0_task[idx_k] <- v_cr0_task_k
    tab$V_task[idx_k] <- v_task_k
    tab$V_cr0_resp[idx_k] <- v_cr0_resp_k
    tab$C_cross[idx_k] <- c_cross_k
    tab$C_cross_sharp[idx_k] <- c_sharp_k
    tab$V_fc_q[idx_k] <- v_fc_q_k
    tab$V_fc_sharp_q[idx_k] <- v_fc_sharp_k
    tab$V_fc_lin_q[idx_k] <- v_fc_lin_k
    tab$se_task[idx_k] <- se_task_k
    tab$se_cr0_resp[idx_k] <- se_cr0_resp_k
    tab$se_fc_q[idx_k] <- se_fc_q_k
    tab$se_fc_sharp_q[idx_k] <- se_fc_sharp_k
    tab$ci_fc_q_low[idx_k] <- ci_q_k[1L]
    tab$ci_fc_q_high[idx_k] <- ci_q_k[2L]
    tab$ci_fc_sharp_q_low[idx_k] <- ci_sh_k[1L]
    tab$ci_fc_sharp_q_high[idx_k] <- ci_sh_k[2L]
    tab$sigma_tau_task_sq_hat[idx_k] <- sig2_k
    tab$sigma_tau_task_hat[idx_k] <- sig_k
    tab$is_negative[idx_k] <- is_neg_k
    tab$se_sigma_tau_sq_naive[idx_k] <- se_sig2_naive_k
    tab$T_cross[idx_k] <- t_k
    tab$p_value_cross[idx_k] <- p_k
    tab$p_value_cross_norm[idx_k] <- p_norm_k
    tab$p_value_cross_t[idx_k] <- p_t_k
  }

  attr_idx <- which(tab$term %in% base_names & is.finite(tab$p_value_cross))
  if (length(attr_idx) > 0L) {
    tab$p_value_cross_bh[attr_idx] <- stats::p.adjust(tab$p_value_cross[attr_idx], method = "BH")
  }

  names(beta_hat_out) <- c("(Intercept)", coef_names)
  structure(list(
    N = N, n_T = n_T, n_S = n_S, P_T = P_T, K = K,
    T_min = T_min, T_max = T_max, is_balanced = is_balanced,
    q = qf, alpha = af, inference = resolved_inf,
    coef_names = coef_names, attribute_terms = base_names,
    reference_levels = resolved_refs,
    respondent_weighted = has_resp_weights, weighted_ipw = !is.null(profile_ipw),
    stratum_conditional = is_strat, no_tie_active = no_tie_active,
    no_tie_target = no_tie_target, no_tie_factors = no_tie_factors,
    beta_hat = beta_hat_out,
    V_cr0_task = V_cr0_task_out, V_task = V_task_out,
    V_cr0_resp = V_cr0_resp_out, C_cross = C_cross_out,
    V_fc_q_matrix = V_fc_q_matrix_out,
    Sigma_tau_task_hat = Sigma_tau_task_hat_out,
    table = tab, warnings = flags
  ), class = "ce_forced_choice")
}
