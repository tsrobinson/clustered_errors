# Lag-stratified interactive carryover / persistence diagnostic (T_carry).

extract_order_integers <- function(x, col_name) {
  vals <- coerce_numeric_finite(x, col_name)
  if (any(vals != floor(vals))) {
    stop(sprintf("Order column '%s' must contain integer round/task indices.", col_name),
         call. = FALSE)
  }
  as.integer(vals)
}

prepare_ordered_panel <- function(
    data, respondent, round_col, forced_choice, task, profile, task_order,
    allow_unbalanced, allow_incomplete_tasks, min_periods
) {
  flags <- character(0)
  order_col <- if (forced_choice) {
    if (!is.null(task_order)) task_order else task
  } else {
    if (!is.null(task_order)) task_order else round_col
  }

  if (forced_choice) {
    check_unique_keys(data, c(respondent, task, profile))
    rc <- factorize_ids(data[[respondent]])
    resp_codes <- rc$codes
    N <- length(rc$uniques)
    tc <- factorize_pair_ids(data[[respondent]], data[[task]])
    unit_codes <- tc$codes
    n_units <- tc$n_groups
    ppt <- tabulate(unit_codes, nbins = n_units)
    if (!allow_incomplete_tasks && (min(ppt) != max(ppt) || min(ppt) < 2L)) {
      stop("Forced-choice carryover diagnostic requires constant K >= 2 profiles per task.",
           call. = FALSE)
    }
    if (allow_incomplete_tasks && min(ppt) != max(ppt)) {
      flags <- c(flags, "incomplete_tasks_present")
    }
    first_u <- match(seq_len(n_units), unit_codes)
    unit_resp <- resp_codes[first_u]
    ord_obs <- extract_order_integers(data[[order_col]], order_col)
    unit_ord <- ord_obs[first_u]
    if (any(ord_obs != unit_ord[unit_codes])) {
      stop(sprintf("Order column '%s' must be constant within each (respondent, task).", order_col),
           call. = FALSE)
    }
  } else {
    check_unique_keys(data, c(respondent, round_col))
    rc <- factorize_ids(data[[respondent]])
    resp_codes <- rc$codes
    N <- length(rc$uniques)
    unit_codes <- seq_len(nrow(data))
    n_units <- nrow(data)
    unit_resp <- resp_codes
    unit_ord <- extract_order_integers(data[[order_col]], order_col)
  }

  sorted_orders <- sort(unique(unit_ord))
  J <- length(sorted_orders)
  if (J < min_periods) {
    stop(sprintf("Carryover diagnostic requires at least %d distinct ordered periods; got %d.",
                 min_periods, J), call. = FALSE)
  }
  if (!allow_unbalanced) {
    if (any(diff(sorted_orders) != 1L)) {
      stop(sprintf("Balanced carryover diagnostic requires consecutive integers in '%s'.", order_col),
           call. = FALSE)
    }
    counts <- tabulate(unit_resp, nbins = N)
    if (any(counts != J) || n_units != N * J) {
      stop("Balanced carryover diagnostic requires every respondent observed in all periods (set `allow_unbalanced = TRUE` otherwise).",
           call. = FALSE)
    }
  } else {
    counts <- tabulate(unit_resp, nbins = N)
    if (any(counts != J)) flags <- c(flags, "unbalanced_panel")
  }

  list(
    resp_codes = resp_codes, unit_codes = unit_codes, unit_resp = unit_resp,
    unit_ord = unit_ord, sorted_orders = sorted_orders,
    N = N, J = J, n_units = n_units, flags = flags
  )
}

build_nan_carry_table <- function(coef_names) {
  n <- length(coef_names)
  data.frame(
    term = coef_names,
    sigma_tau_sq_adj = rep(NaN, n),
    sigma_tau_sq_nonadj = rep(NaN, n),
    sigma_tau_nonadj = rep(NaN, n),
    delta_lag_mean = rep(NaN, n),
    delta_lag_sd = rep(NaN, n),
    T_carry = rep(NaN, n),
    p_value_carry = rep(NaN, n),
    p_value_carry_norm = rep(NaN, n),
    p_value_carry_t = rep(NaN, n),
    reject_no_carryover = rep(FALSE, n),
    stringsAsFactors = FALSE
  )
}

diagnose_multi_carryover <- function(
    data, respondent, round_col, treatment, attributes, reference_levels,
    pre_encoded, outcome, forced_choice, task, profile, task_order,
    weight, profile_ipw, drop_round1, alpha, inference,
    allow_unbalanced, allow_incomplete_tasks
) {
  af <- validate_alpha(alpha)
  inf_mode <- validate_inference(inference)
  order_col <- if (forced_choice) {
    if (!is.null(task_order)) task_order else task
  } else {
    if (!is.null(task_order)) task_order else round_col
  }
  req <- c(respondent, outcome, order_col)
  req <- c(req, if (forced_choice) c(task, profile) else round_col)
  req <- c(req, if (!is.null(attributes)) as.character(attributes) else treatment)
  if (!is.null(weight)) req <- c(req, weight)
  if (!is.null(profile_ipw)) req <- c(req, profile_ipw)
  check_dataframe_columns(data, req)

  min_J <- if (isTRUE(drop_round1)) 4L else 3L
  full_panel <- prepare_ordered_panel(
    data, respondent, round_col, forced_choice, task, profile, task_order,
    allow_unbalanced, allow_incomplete_tasks, min_periods = min_J
  )
  J_total <- full_panel$J

  min_ord <- full_panel$sorted_orders[1L]
  obs_ord <- full_panel$unit_ord[full_panel$unit_codes]
  df_sub <- if (isTRUE(drop_round1)) {
    data[obs_ord > min_ord, , drop = FALSE]
  } else {
    data
  }
  rownames(df_sub) <- NULL

  sub_panel <- prepare_ordered_panel(
    df_sub, respondent, round_col, forced_choice, task, profile, task_order,
    allow_unbalanced, allow_incomplete_tasks, min_periods = 3L
  )
  flags <- unique(c(full_panel$flags, sub_panel$flags))
  resp_codes <- sub_panel$resp_codes
  unit_codes <- sub_panel$unit_codes
  unit_resp <- sub_panel$unit_resp
  unit_ord <- sub_panel$unit_ord
  N <- sub_panel$N
  J_used <- sub_panel$J
  n_units <- sub_panel$n_units

  resolved_inf <- resolve_inference(inf_mode, N)
  use_t <- identical(resolved_inf, "t")

  n_sub <- nrow(df_sub)
  Y <- coerce_numeric_finite(df_sub[[outcome]], outcome)
  if (is.null(attributes)) {
    D <- coerce_binary(df_sub[[treatment]], treatment)
    W <- cbind(1.0, D)
    coef_names <- treatment
    resolved_refs <- list()
  } else {
    dm <- build_reference_dummy_matrix_meta(
      df_sub, attributes = attributes, reference_levels = reference_levels,
      pre_encoded = pre_encoded
    )
    W <- dm$W
    coef_names <- dm$coef_names
    resolved_refs <- dm$reference_levels
  }
  K_X <- ncol(W) - 1L

  has_resp_weights <- !is.null(weight)
  w_resp_vec <- if (has_resp_weights) {
    validate_resp_constant_pos(df_sub[[weight]], resp_codes, N, weight)$resp
  } else {
    rep(1.0, N)
  }
  w_resp_obs <- w_resp_vec[resp_codes]

  w_ipw_vec <- if (!is.null(profile_ipw)) {
    v <- coerce_numeric_finite(df_sub[[profile_ipw]], profile_ipw)
    if (any(v <= 0.0)) stop("`profile_ipw` must be strictly positive.", call. = FALSE)
    v
  } else {
    rep(1.0, n_sub)
  }
  w_tot <- w_resp_obs * w_ipw_vec

  ord_idx <- order(unit_resp, unit_ord)
  s_resp <- unit_resp[ord_idx]
  s_ord <- unit_ord[ord_idx]
  T_i <- tabulate(s_resp, nbins = N)

  is_adj <- if (n_units >= 2L) {
    (s_resp[-n_units] == s_resp[-1L]) & ((s_ord[-1L] - s_ord[-n_units]) == 1L)
  } else {
    logical(0)
  }
  P_adj_i <- 2L * tabulate(s_resp[-n_units][is_adj], nbins = N)
  P_nonadj_i <- as.double(T_i) * as.double(T_i - 1L) - as.double(P_adj_i)
  P_adj_total <- sum(P_adj_i)
  P_nonadj_total <- sum(P_nonadj_i)

  sol <- solve_wls_bread(W, w_tot)
  if (!sol$ok || N < 2L || P_adj_total <= 0 || P_nonadj_total <= 0) {
    if (!sol$ok) flags <- c(flags, "singular_design")
    if (N < 2L) flags <- c(flags, "insufficient_respondents")
    if (P_adj_total <= 0 || P_nonadj_total <= 0) flags <- c(flags, "insufficient_lag_pairs")
    return(structure(list(
      forced_choice = forced_choice, N = N, J_total = J_total, J_used = J_used,
      drop_round1 = drop_round1, P_adj_total = P_adj_total, P_nonadj_total = P_nonadj_total,
      alpha = af, inference = resolved_inf, respondent_weighted = has_resp_weights,
      coef_names = coef_names, reference_levels = resolved_refs,
      table = build_nan_carry_table(coef_names), warnings = flags
    ), class = "ce_multi_carryover"))
  }

  H <- sol$H
  beta_hat <- as.numeric(H %*% crossprod(W, w_tot * Y))
  e_hat <- Y - as.numeric(W %*% beta_hat)
  u_raw <- W * (w_ipw_vec * e_hat)
  u_tilde_raw <- u_raw %*% H

  U_unit_raw <- if (!forced_choice) {
    u_tilde_raw[, -1L, drop = FALSE]
  } else {
    group_sum_mat(u_tilde_raw[, -1L, drop = FALSE], unit_codes, n_units)
  }
  U_sorted <- U_unit_raw[ord_idx, , drop = FALSE]

  U_sum_i <- group_sum_mat(U_sorted, s_resp, N)
  U_sq_sum_i <- group_sum_mat(U_sorted * U_sorted, s_resp, N)
  c_total_i <- U_sum_i * U_sum_i - U_sq_sum_i
  c_total_i[T_i <= 1L, ] <- 0.0

  c_adj_i <- matrix(0.0, nrow = N, ncol = K_X)
  if (any(is_adj)) {
    adj_prod <- 2.0 * U_sorted[-n_units, , drop = FALSE][is_adj, , drop = FALSE] *
      U_sorted[-1L, , drop = FALSE][is_adj, , drop = FALSE]
    c_adj_i <- group_sum_mat(adj_prod, s_resp[-n_units][is_adj], N)
  }
  c_nonadj_i <- c_total_i - c_adj_i

  W_tot_sub <- sum(w_resp_vec * as.double(T_i))
  W_tot_sub_sq <- W_tot_sub * W_tot_sub
  P_adj_w <- sum(w_resp_vec * as.double(P_adj_i))
  P_nonadj_w <- sum(w_resp_vec * as.double(P_nonadj_i))

  tab <- build_nan_carry_table(coef_names)
  for (k_idx in seq_len(K_X)) {
    sig2_adj <- (W_tot_sub_sq / P_adj_w) * sum(w_resp_vec * c_adj_i[, k_idx])
    sig2_nonadj <- (W_tot_sub_sq / P_nonadj_w) * sum(w_resp_vec * c_nonadj_i[, k_idx])
    sig_nonadj <- sqrt(max(sig2_nonadj, 0.0))
    delta_mean <- sig2_adj - sig2_nonadj

    psi_delta <- N * w_resp_vec * (
      (W_tot_sub_sq * c_adj_i[, k_idx] - as.double(P_adj_i) * sig2_adj) / P_adj_w -
      (W_tot_sub_sq * c_nonadj_i[, k_idx] - as.double(P_nonadj_i) * sig2_nonadj) / P_nonadj_w
    )
    delta_sd <- sqrt(sum(psi_delta * psi_delta) / (N - 1.0))

    st <- studentize_two_sided(sqrt(N) * delta_mean, delta_sd, N, paste0("zero_se:", coef_names[k_idx]))
    if (!is.null(st$flag)) flags <- unique(c(flags, st$flag))
    p_primary <- if (use_t) st$p_t else st$p_norm

    tab$sigma_tau_sq_adj[k_idx] <- sig2_adj
    tab$sigma_tau_sq_nonadj[k_idx] <- sig2_nonadj
    tab$sigma_tau_nonadj[k_idx] <- sig_nonadj
    tab$delta_lag_mean[k_idx] <- delta_mean
    tab$delta_lag_sd[k_idx] <- delta_sd
    tab$T_carry[k_idx] <- st$stat
    tab$p_value_carry[k_idx] <- p_primary
    tab$p_value_carry_norm[k_idx] <- st$p_norm
    tab$p_value_carry_t[k_idx] <- st$p_t
    tab$reject_no_carryover[k_idx] <- is.finite(p_primary) && (p_primary < af)
  }

  structure(list(
    forced_choice = forced_choice, N = N, J_total = J_total, J_used = J_used,
    drop_round1 = drop_round1, P_adj_total = P_adj_total, P_nonadj_total = P_nonadj_total,
    alpha = af, inference = resolved_inf, respondent_weighted = has_resp_weights,
    coef_names = coef_names, reference_levels = resolved_refs,
    table = tab, warnings = flags
  ), class = "ce_multi_carryover")
}

#' Lag-Stratified Diagnostic for First-Order Interactive Carryover
#'
#' Compares adjacent (\eqn{|j - k| = 1}) versus non-adjacent (\eqn{|j - k| \ge 2})
#' cross-round (or cross-task) score products to test for lag-dependent treatment-effect
#' persistence (\eqn{T_{\mathrm{carry}}}) and report the lag-1-immune non-adjacent
#' heterogeneity estimate \eqn{\hat{\sigma}_{\tau, |j-k|\ge 2}^2}.
#'
#' @param data A \code{data.frame}.
#' @param formula Optional two-sided formula. If RHS has 1 term and
#'   \code{forced_choice = FALSE}, sets \code{treatment}; otherwise sets \code{attributes}.
#' @param respondent Respondent ID column name.
#' @param round Ordered integer round column name.
#' @param treatment Binary treatment column name (two-arm mode).
#' @param outcome Outcome column name.
#' @param drop_round1 Logical; if \code{TRUE} (default), drops the initial round/task
#'   so stationary lag-1 pairs are compared (requires \eqn{J \ge 4}).
#' @param alpha Significance level in \code{(0, 1)}.
#' @param inference Reference distribution: \code{"normal"}, \code{"t"}, or \code{"auto"}.
#' @param attributes Optional character vector of attributes (multi-attribute mode).
#' @param reference_levels Optional baseline levels for categorical attributes.
#' @param pre_encoded Logical; if \code{TRUE}, use \code{attributes} directly as numeric.
#' @param forced_choice Logical; if \code{TRUE}, aggregate scores at the task level.
#' @param task Task ID column name (used when \code{forced_choice = TRUE}).
#' @param profile Profile ID column name (used when \code{forced_choice = TRUE}).
#' @param task_order Optional explicit integer ordering column.
#' @param weight Optional respondent-constant survey weight column.
#' @param profile_ipw Optional profile-level IPW column.
#' @param allow_unbalanced Logical; allow unequal round/task counts across respondents.
#' @param allow_incomplete_tasks Logical; allow incomplete forced-choice tasks.
#'
#' @return An object of class \code{"ce_carryover"} (two-arm balanced unweighted)
#'   or \code{"ce_multi_carryover"} (multi-attribute, forced-choice, weighted, or unbalanced).
#' @export
diagnose_carryover <- function(
    data,
    formula = NULL,
    respondent = "respondent",
    round = "round",
    treatment = "treatment",
    outcome = "outcome",
    drop_round1 = TRUE,
    alpha = 0.05,
    inference = c("normal", "t", "auto"),
    attributes = NULL,
    reference_levels = NULL,
    pre_encoded = FALSE,
    forced_choice = FALSE,
    task = "task",
    profile = "profile",
    task_order = NULL,
    weight = NULL,
    profile_ipw = NULL,
    allow_unbalanced = FALSE,
    allow_incomplete_tasks = FALSE
) {
  if (!is.null(formula)) {
    parsed <- parse_ce_formula(formula)
    outcome <- parsed$outcome
    if (length(parsed$rhs) == 1L && !isTRUE(forced_choice) && is.null(attributes)) {
      treatment <- parsed$rhs[1L]
    } else {
      attributes <- parsed$rhs
    }
  }
  inf_mode <- validate_inference(match.arg(inference))

  use_multi <- !is.null(attributes) || isTRUE(forced_choice) || !is.null(weight) ||
    !is.null(profile_ipw) || !is.null(task_order) || isTRUE(allow_unbalanced)

  if (use_multi) {
    return(diagnose_multi_carryover(
      data = data, respondent = respondent, round_col = round,
      treatment = if (is.null(attributes)) treatment else NULL,
      attributes = attributes, reference_levels = reference_levels,
      pre_encoded = pre_encoded, outcome = outcome, forced_choice = forced_choice,
      task = task, profile = profile, task_order = task_order,
      weight = weight, profile_ipw = profile_ipw, drop_round1 = drop_round1,
      alpha = alpha, inference = inf_mode,
      allow_unbalanced = allow_unbalanced, allow_incomplete_tasks = allow_incomplete_tasks
    ))
  }

  af <- validate_alpha(alpha)
  check_dataframe_columns(data, c(respondent, round, treatment, outcome))
  check_unique_keys(data, c(respondent, round))

  bal <- check_balanced_rounds(data, respondent, round, require_consecutive_int = TRUE)
  resp_codes <- bal$resp_codes
  round_pos <- bal$round_pos
  N <- bal$N
  J <- bal$J

  min_J <- if (isTRUE(drop_round1)) 4L else 3L
  if (J < min_J) {
    stop(sprintf("Carryover diagnostic with drop_round1=%s requires J >= %d; got J = %d.",
                 as.character(drop_round1), min_J, J), call. = FALSE)
  }

  D_all <- coerce_binary(data[[treatment]], treatment)
  Y_all <- coerce_numeric_finite(data[[outcome]], outcome)

  resolved_inf <- resolve_inference(inf_mode, N)
  use_t <- identical(resolved_inf, "t")
  flags <- character(0)

  D_mat <- matrix(0.0, nrow = N, ncol = J)
  Y_mat <- matrix(0.0, nrow = N, ncol = J)
  idx_mat <- cbind(resp_codes, round_pos)
  D_mat[idx_mat] <- D_all
  Y_mat[idx_mat] <- Y_all

  start_col <- if (isTRUE(drop_round1)) 2L else 1L
  D_sub <- D_mat[, start_col:J, drop = FALSE]
  Y_sub <- Y_mat[, start_col:J, drop = FALSE]
  J_prime <- J - start_col + 1L
  P_adj <- 2L * (J_prime - 1L)
  P_nonadj <- (J_prime - 1L) * (J_prime - 2L)

  n_sub <- N * J_prime
  N1_sub <- sum(D_sub == 1.0)
  N0_sub <- n_sub - N1_sub

  if (N < 2L || N1_sub < 1L || N0_sub < 1L) {
    if (N < 2L) flags <- c(flags, "insufficient_respondents")
    if (N1_sub < 1L || N0_sub < 1L) flags <- c(flags, "degeneracy_E1")
    return(structure(list(
      N = N, J_total = J, J_used = J_prime, drop_round1 = drop_round1,
      P_adj = P_adj, P_nonadj = P_nonadj, alpha = af, inference = resolved_inf,
      sigma_tau_sq_adj = NaN, sigma_tau_sq_nonadj = NaN, sigma_tau_nonadj = NaN,
      delta_lag_mean = NaN, delta_lag_sd = NaN, T_carry = NaN,
      p_value_carry = NaN, p_value_carry_norm = NaN, p_value_carry_t = NaN,
      reject_no_carryover = FALSE, warnings = flags
    ), class = "ce_carryover"))
  }

  D_bar_p <- N1_sub / n_sub
  v_p <- (D_bar_p * (1.0 - D_bar_p))^2
  mask1 <- (D_sub == 1.0)
  Y1_p <- mean(Y_sub[mask1])
  Y0_p <- mean(Y_sub[!mask1])

  e_sub <- Y_sub - ifelse(mask1, Y1_p, Y0_p)
  u_sub <- (D_sub - D_bar_p) * e_sub

  c_adj <- 2.0 * rowSums(u_sub[, -J_prime, drop = FALSE] * u_sub[, -1L, drop = FALSE])
  u_row_sum <- rowSums(u_sub)
  u_row_sq_sum <- rowSums(u_sub * u_sub)
  c_nonadj <- u_row_sum * u_row_sum - u_row_sq_sum - c_adj

  sig2_adj_i <- c_adj / (P_adj * v_p)
  sig2_nonadj_i <- c_nonadj / (P_nonadj * v_p)
  sig2_adj <- mean(sig2_adj_i)
  sig2_nonadj <- mean(sig2_nonadj_i)
  sig_nonadj <- sqrt(max(sig2_nonadj, 0.0))

  delta_i <- sig2_adj_i - sig2_nonadj_i
  delta_mean <- mean(delta_i)
  delta_sd <- sample_sd_exact(delta_i)

  st <- studentize_two_sided(sqrt(N) * delta_mean, delta_sd, N, "zero_se")
  if (!is.null(st$flag)) flags <- unique(c(flags, st$flag))
  p_primary <- if (use_t) st$p_t else st$p_norm
  reject <- is.finite(p_primary) && (p_primary < af)

  structure(list(
    N = N, J_total = J, J_used = J_prime, drop_round1 = drop_round1,
    P_adj = P_adj, P_nonadj = P_nonadj, alpha = af, inference = resolved_inf,
    sigma_tau_sq_adj = sig2_adj, sigma_tau_sq_nonadj = sig2_nonadj,
    sigma_tau_nonadj = sig_nonadj,
    delta_lag_mean = delta_mean, delta_lag_sd = delta_sd,
    T_carry = st$stat, p_value_carry = p_primary,
    p_value_carry_norm = st$p_norm, p_value_carry_t = st$p_t,
    reject_no_carryover = reject, warnings = flags
  ), class = "ce_carryover")
}
