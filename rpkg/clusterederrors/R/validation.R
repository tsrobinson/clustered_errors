# Internal validation, formula parsing, linear algebra, and inference helpers.

validate_q <- function(q) {
  if (!is.numeric(q) || length(q) != 1L || !is.finite(q) || q < 0 || q > 1) {
    stop("`q` must be a finite numeric scalar in [0, 1].", call. = FALSE)
  }
  as.numeric(q)
}

validate_alpha <- function(alpha) {
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
      alpha <= 0 || alpha >= 1) {
    stop("`alpha` must be a finite numeric scalar strictly in (0, 1).", call. = FALSE)
  }
  as.numeric(alpha)
}

validate_inference <- function(inference) {
  if (!is.character(inference) || length(inference) != 1L ||
      !(inference %in% c("normal", "t", "auto"))) {
    stop("`inference` must be one of 'normal', 't', or 'auto'.", call. = FALSE)
  }
  inference
}

resolve_inference <- function(inference, n_resp) {
  if (identical(inference, "auto")) {
    if (n_resp <= 100L) "t" else "normal"
  } else {
    inference
  }
}

check_dataframe_columns <- function(data, required) {
  if (!is.data.frame(data)) {
    stop("`data` must be a data.frame.", call. = FALSE)
  }
  if (nrow(data) == 0L) {
    stop("Input `data` must not be empty.", call. = FALSE)
  }
  required <- unique(as.character(required))
  missing_cols <- setdiff(required, names(data))
  if (length(missing_cols) > 0L) {
    stop(
      sprintf("Missing required column(s): %s.", paste(missing_cols, collapse = ", ")),
      call. = FALSE
    )
  }
  for (col in required) {
    v <- data[[col]]
    if (anyNA(v)) {
      stop(sprintf("Required column '%s' contains missing/NA values.", col), call. = FALSE)
    }
  }
  invisible(TRUE)
}

coerce_numeric_finite <- function(x, name) {
  if (is.factor(x) || is.character(x)) {
    stop(sprintf("Column '%s' must be numeric.", name), call. = FALSE)
  }
  val <- as.numeric(x)
  if (any(!is.finite(val))) {
    stop(sprintf("Column '%s' contains NA, NaN, or non-finite values.", name), call. = FALSE)
  }
  val
}

coerce_binary <- function(x, name) {
  if (is.logical(x)) {
    val <- as.numeric(x)
  } else {
    val <- coerce_numeric_finite(x, name)
  }
  if (any(val != 0 & val != 1)) {
    bad <- unique(val[val != 0 & val != 1])
    bad <- bad[seq_len(min(length(bad), 5L))]
    stop(
      sprintf(
        "Binary treatment column '%s' contains values outside {0, 1}: %s.",
        name, paste(bad, collapse = ", ")
      ),
      call. = FALSE
    )
  }
  val
}

check_unique_keys <- function(data, key_cols) {
  sub <- data[, key_cols, drop = FALSE]
  if (anyDuplicated(sub) > 0L) {
    stop(
      sprintf("Duplicate rows detected on key column(s): %s.", paste(key_cols, collapse = ", ")),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

# Factorize IDs preserving first-seen order (matching pandas.factorize(..., sort=False))
factorize_ids <- function(x) {
  u <- unique(x)
  codes <- match(x, u)
  list(codes = as.integer(codes), uniques = u)
}

# Factorize composite keys (two columns) preserving first-seen order
factorize_pair_ids <- function(x1, x2) {
  c1 <- factorize_ids(x1)
  c2 <- factorize_ids(x2)
  n2 <- as.double(length(c2$uniques))
  key <- (as.double(c1$codes) - 1.0) * n2 + as.double(c2$codes)
  u <- unique(key)
  codes <- match(key, u)
  list(codes = as.integer(codes), n_groups = length(u))
}

# Fast group sums for vector or matrix (1-based integer group codes in 1..n_groups)
group_sum_vec <- function(x, g, n_groups) {
  out <- numeric(n_groups)
  if (length(x) == 0L) return(out)
  rs <- rowsum(x, g, reorder = FALSE)
  idx <- as.integer(rownames(rs))
  out[idx] <- as.numeric(rs[, 1L])
  out
}

group_sum_mat <- function(M, g, n_groups) {
  p <- ncol(M)
  out <- matrix(0.0, nrow = n_groups, ncol = p)
  if (nrow(M) == 0L) return(out)
  rs <- rowsum(M, g, reorder = FALSE)
  idx <- as.integer(rownames(rs))
  out[idx, ] <- rs
  out
}

safe_sqrt <- function(x) {
  if (!is.finite(x) || x < 0) return(NaN)
  sqrt(x)
}

sample_sd_exact <- function(x) {
  n <- length(x)
  if (n < 2L || any(!is.finite(x))) return(NaN)
  if (all(x == x[1L])) return(0.0)
  m <- mean(x)
  d <- x - m
  v <- sum(d * d) / (n - 1.0)
  if (!is.finite(v) || v <= 0.0) return(0.0)
  sqrt(v)
}

studentize_one_sided <- function(numerator, se, n_resp, zero_se_flag = "zero_se") {
  if (!is.finite(numerator) || !is.finite(se)) {
    return(list(stat = NaN, p_norm = NaN, p_t = NaN, flag = NULL))
  }
  if (se == 0.0) {
    return(list(stat = NaN, p_norm = NaN, p_t = NaN, flag = zero_se_flag))
  }
  t_stat <- numerator / se
  p_norm <- stats::pnorm(t_stat, lower.tail = FALSE)
  p_t <- if (n_resp >= 2L) stats::pt(t_stat, df = n_resp - 1L, lower.tail = FALSE) else NaN
  list(stat = t_stat, p_norm = p_norm, p_t = p_t, flag = NULL)
}

studentize_two_sided <- function(numerator, se, n_resp, zero_se_flag = "zero_se") {
  if (!is.finite(numerator) || !is.finite(se)) {
    return(list(stat = NaN, p_norm = NaN, p_t = NaN, flag = NULL))
  }
  if (se == 0.0) {
    return(list(stat = NaN, p_norm = NaN, p_t = NaN, flag = zero_se_flag))
  }
  t_stat <- numerator / se
  p_norm <- 2.0 * stats::pnorm(abs(t_stat), lower.tail = FALSE)
  p_t <- if (n_resp >= 2L) 2.0 * stats::pt(abs(t_stat), df = n_resp - 1L, lower.tail = FALSE) else NaN
  list(stat = t_stat, p_norm = p_norm, p_t = p_t, flag = NULL)
}

compute_ci <- function(estimate, se, alpha, n_resp) {
  if (!is.finite(estimate) || !is.finite(se) || se < 0.0) {
    return(list(norm = c(NaN, NaN), t = c(NaN, NaN)))
  }
  z_crit <- stats::qnorm(1.0 - alpha / 2.0)
  ci_norm <- c(estimate - z_crit * se, estimate + z_crit * se)
  if (n_resp >= 2L) {
    t_crit <- stats::qt(1.0 - alpha / 2.0, df = n_resp - 1L)
    ci_t <- c(estimate - t_crit * se, estimate + t_crit * se)
  } else {
    ci_t <- c(NaN, NaN)
  }
  list(norm = ci_norm, t = ci_t)
}

sd_ci_from_var_ci <- function(var_ci) {
  if (any(!is.finite(var_ci))) return(c(NaN, NaN))
  c(sqrt(max(var_ci[1L], 0.0)), sqrt(max(var_ci[2L], 0.0)))
}

validate_resp_constant_pos <- function(x, resp_codes, n_resp, name) {
  obs <- coerce_numeric_finite(x, name)
  if (any(obs <= 0.0)) {
    stop(sprintf("Weight column '%s' must be strictly positive.", name), call. = FALSE)
  }
  first_idx <- match(seq_len(n_resp), resp_codes)
  resp_vals <- obs[first_idx]
  if (max(abs(obs - resp_vals[resp_codes])) > 1e-12) {
    stop(
      sprintf("Survey weight column '%s' must be constant across all rows of each respondent.", name),
      call. = FALSE
    )
  }
  list(obs = obs, resp = resp_vals)
}

validate_resp_constant_prob <- function(x, resp_codes, n_resp, name) {
  obs <- coerce_numeric_finite(x, name)
  if (any(obs < 0.0 | obs > 1.0)) {
    stop(sprintf("Inclusion probability column '%s' must lie in [0, 1].", name), call. = FALSE)
  }
  first_idx <- match(seq_len(n_resp), resp_codes)
  resp_vals <- obs[first_idx]
  if (max(abs(obs - resp_vals[resp_codes])) > 1e-12) {
    stop(
      sprintf("Inclusion probability column '%s' must be constant within each respondent.", name),
      call. = FALSE
    )
  }
  list(obs = obs, resp = resp_vals)
}

# Parse an optional R formula `outcome ~ x1 + x2` into (outcome, rhs_vars)
parse_ce_formula <- function(formula) {
  if (!inherits(formula, "formula")) {
    stop("`formula` must be a two-sided R formula, e.g., outcome ~ attr1 + attr2.", call. = FALSE)
  }
  if (length(formula) != 3L) {
    stop("`formula` must have both left-hand side (outcome) and right-hand side.", call. = FALSE)
  }
  lhs <- all.vars(formula[[2L]])
  if (length(lhs) != 1L) {
    stop("Left-hand side of `formula` must be a single outcome column name.", call. = FALSE)
  }
  tt <- stats::terms(formula)
  if (any(attr(tt, "order") > 1L)) {
    stop(
      "Do not specify interactions directly in `formula`; pass respondent moderators via `covariates` with `lin = TRUE`.",
      call. = FALSE
    )
  }
  rhs <- attr(tt, "term.labels")
  if (length(rhs) == 0L) {
    stop("Right-hand side of `formula` must specify at least one treatment/attribute column.", call. = FALSE)
  }
  list(outcome = lhs, rhs = rhs)
}

solve_wls_bread <- function(W, w) {
  p_dim <- ncol(W)
  WtW <- crossprod(W * w, W)
  # Rank check matching numpy.linalg.matrix_rank default tolerance
  sv <- tryCatch(svd(WtW, nu = 0L, nv = 0L)$d, error = function(e) NULL)
  if (is.null(sv) || length(sv) < p_dim || sv[1L] <= 0.0) {
    return(list(H = NULL, ok = FALSE))
  }
  tol <- sv[1L] * max(dim(WtW)) * .Machine$double.eps
  if (sum(sv > tol) < p_dim) {
    return(list(H = NULL, ok = FALSE))
  }
  H <- tryCatch(solve(WtW), error = function(e) NULL)
  if (is.null(H) || any(!is.finite(H))) {
    return(list(H = NULL, ok = FALSE))
  }
  H <- 0.5 * (H + t(H))
  list(H = H, ok = TRUE)
}

# Sort distinct levels deterministically (matching Python sorted() for numeric/character/factor)
sort_levels_deterministic <- function(x) {
  if (is.factor(x)) {
    present <- levels(x)[levels(x) %in% as.character(unique(x))]
    return(present)
  }
  u <- unique(x)
  if (is.numeric(u) || is.integer(u) || is.logical(u)) {
    sort(u)
  } else {
    sort(as.character(u))
  }
}

build_reference_dummy_matrix_meta <- function(
    data,
    attributes,
    reference_levels = NULL,
    pre_encoded = FALSE
) {
  if (length(attributes) == 0L) {
    stop("`attributes` must be a non-empty character vector.", call. = FALSE)
  }
  attributes <- as.character(attributes)
  check_dataframe_columns(data, attributes)
  n_obs <- nrow(data)
  ref_map <- if (is.null(reference_levels)) list() else as.list(reference_levels)
  if (length(ref_map) > 0L) {
    unknown_refs <- setdiff(names(ref_map), attributes)
    if (length(unknown_refs) > 0L) {
      stop(
        sprintf("`reference_levels` specified unknown attribute(s): %s.",
                paste(unknown_refs, collapse = ", ")),
        call. = FALSE
      )
    }
  }

  cols <- list(rep(1.0, n_obs))
  coef_names <- character(0)
  resolved_refs <- list()
  term_to_attr <- character(0)
  attr_n_levels <- integer(0)

  if (isTRUE(pre_encoded)) {
    for (attr_name in attributes) {
      arr <- coerce_numeric_finite(data[[attr_name]], attr_name)
      cols[[length(cols) + 1L]] <- arr
      coef_names <- c(coef_names, attr_name)
      term_to_attr[[attr_name]] <- attr_name
      attr_n_levels[[attr_name]] <- length(unique(arr))
    }
    W <- do.call(cbind, cols)
    colnames(W) <- c("(Intercept)", coef_names)
    return(list(
      W = W,
      coef_names = coef_names,
      reference_levels = resolved_refs,
      term_to_attr = term_to_attr,
      attr_n_levels = attr_n_levels
    ))
  }

  for (attr_name in attributes) {
    col_val <- data[[attr_name]]
    uniques <- sort_levels_deterministic(col_val)
    if (length(uniques) < 2L) {
      stop(
        sprintf("Attribute '%s' must have at least 2 distinct levels.", attr_name),
        call. = FALSE
      )
    }
    vals_cmp <- if (is.factor(col_val) || is.character(uniques)) as.character(col_val) else col_val
    if (attr_name %in% names(ref_map)) {
      ref <- ref_map[[attr_name]]
      ref_cmp <- if (is.character(uniques)) as.character(ref) else ref
      if (!(ref_cmp %in% uniques)) {
        stop(
          sprintf("Reference level '%s' for attribute '%s' not found in data.",
                  as.character(ref), attr_name),
          call. = FALSE
        )
      }
      ref <- ref_cmp
    } else {
      ref <- uniques[1L]
    }
    resolved_refs[[attr_name]] <- ref
    attr_n_levels[[attr_name]] <- length(uniques)
    for (lvl in uniques) {
      if (identical(lvl, ref) || (is.numeric(lvl) && is.numeric(ref) && lvl == ref)) {
        next
      }
      dummy <- as.numeric(vals_cmp == lvl)
      term <- sprintf("%s[%s]", attr_name, as.character(lvl))
      cols[[length(cols) + 1L]] <- dummy
      coef_names <- c(coef_names, term)
      term_to_attr[[term]] <- attr_name
    }
  }

  W <- do.call(cbind, cols)
  colnames(W) <- c("(Intercept)", coef_names)
  list(
    W = W,
    coef_names = coef_names,
    reference_levels = resolved_refs,
    term_to_attr = term_to_attr,
    attr_n_levels = attr_n_levels
  )
}

build_covariate_matrix <- function(
    data,
    covariates,
    categorical_covariates = NULL,
    covariate_reference_levels = NULL
) {
  if (length(covariates) == 0L) {
    stop("`covariates` must be a non-empty character vector.", call. = FALSE)
  }
  cov_list <- as.character(covariates)
  check_dataframe_columns(data, cov_list)

  cat_set <- if (is.null(categorical_covariates)) character(0) else as.character(categorical_covariates)
  unknown_cats <- setdiff(cat_set, cov_list)
  if (length(unknown_cats) > 0L) {
    stop(
      sprintf("`categorical_covariates` not in `covariates`: %s.",
              paste(unknown_cats, collapse = ", ")),
      call. = FALSE
    )
  }
  ref_map <- if (is.null(covariate_reference_levels)) list() else as.list(covariate_reference_levels)
  unknown_refs <- setdiff(names(ref_map), cov_list)
  if (length(unknown_refs) > 0L) {
    stop(
      sprintf("`covariate_reference_levels` specified unknown covariate(s): %s.",
              paste(unknown_refs, collapse = ", ")),
      call. = FALSE
    )
  }

  cols <- list()
  names_out <- character(0)
  resolved_refs <- list()

  for (col_name in cov_list) {
    v <- data[[col_name]]
    is_cat <- (col_name %in% cat_set) || (col_name %in% names(ref_map)) ||
      is.factor(v) || is.character(v)
    if (!is_cat) {
      arr <- coerce_numeric_finite(v, col_name)
      cols[[length(cols) + 1L]] <- arr
      names_out <- c(names_out, col_name)
    } else {
      uniques <- sort_levels_deterministic(v)
      if (length(uniques) < 2L) {
        stop(
          sprintf("Categorical covariate '%s' must have at least 2 distinct levels.", col_name),
          call. = FALSE
        )
      }
      vals_cmp <- if (is.factor(v) || is.character(uniques)) as.character(v) else v
      if (col_name %in% names(ref_map)) {
        ref <- ref_map[[col_name]]
        ref_cmp <- if (is.character(uniques)) as.character(ref) else ref
        if (!(ref_cmp %in% uniques)) {
          stop(
            sprintf("Reference level '%s' for covariate '%s' not found.",
                    as.character(ref), col_name),
            call. = FALSE
          )
        }
        ref <- ref_cmp
      } else {
        ref <- uniques[1L]
      }
      resolved_refs[[col_name]] <- ref
      for (lvl in uniques) {
        if (identical(lvl, ref) || (is.numeric(lvl) && is.numeric(ref) && lvl == ref)) {
          next
        }
        cols[[length(cols) + 1L]] <- as.numeric(vals_cmp == lvl)
        names_out <- c(names_out, sprintf("%s[%s]", col_name, as.character(lvl)))
      }
    }
  }

  Z <- do.call(cbind, cols)
  colnames(Z) <- names_out
  list(Z = Z, names = names_out, reference_levels = resolved_refs)
}

augment_design_with_covariates <- function(
    W_base,
    base_names,
    data,
    resp_codes,
    n_resp,
    covariates,
    lin = FALSE,
    categorical_covariates = NULL,
    covariate_reference_levels = NULL,
    w_resp = NULL
) {
  cov_info <- build_covariate_matrix(
    data,
    covariates = covariates,
    categorical_covariates = categorical_covariates,
    covariate_reference_levels = covariate_reference_levels
  )
  Z <- cov_info$Z
  z_names <- cov_info$names
  X_base <- W_base[, -1L, drop = FALSE]

  if (!isTRUE(lin)) {
    W_aug <- cbind(W_base, Z)
    all_names <- c(base_names, z_names)
    colnames(W_aug) <- c("(Intercept)", all_names)
    return(list(W = W_aug, coef_names = all_names, reference_levels = cov_info$reference_levels))
  }

  first_idx <- match(seq_len(n_resp), resp_codes)
  Z_resp <- Z[first_idx, , drop = FALSE]
  if (max(abs(Z - Z_resp[resp_codes, , drop = FALSE])) > 1e-12) {
    stop(
      "Lin-interacted mode (`lin = TRUE`) requires respondent-level covariates constant across rounds/tasks within each respondent.",
      call. = FALSE
    )
  }

  if (is.null(w_resp)) {
    Z_mean <- colMeans(Z_resp)
  } else {
    Z_mean <- as.numeric(crossprod(w_resp, Z_resp)) / sum(w_resp)
  }
  Z_tilde <- sweep(Z, 2L, Z_mean, "-")

  extra_cols <- list()
  extra_names <- character(0)
  for (j in seq_along(z_names)) {
    extra_cols[[length(extra_cols) + 1L]] <- Z_tilde[, j]
    extra_names <- c(extra_names, paste0(z_names[j], "_centered"))
  }
  for (k in seq_along(base_names)) {
    x_k <- X_base[, k]
    for (j in seq_along(z_names)) {
      extra_cols[[length(extra_cols) + 1L]] <- x_k * Z_tilde[, j]
      extra_names <- c(extra_names, sprintf("%s:%s_centered", base_names[k], z_names[j]))
    }
  }

  W_aug <- cbind(W_base, do.call(cbind, extra_cols))
  all_names <- c(base_names, extra_names)
  colnames(W_aug) <- c("(Intercept)", all_names)
  list(W = W_aug, coef_names = all_names, reference_levels = cov_info$reference_levels)
}

resolve_stratum_weights <- function(strata_vals, stratum_weights = NULL) {
  keys_char <- as.character(strata_vals)
  if (is.null(stratum_weights)) {
    u <- sort(unique(keys_char))
    counts <- vapply(u, function(k) sum(keys_char == k), numeric(1L))
    out <- counts / sum(counts)
    names(out) <- u
    return(out)
  }
  if (!is.numeric(stratum_weights) || is.null(names(stratum_weights)) ||
      length(stratum_weights) == 0L) {
    stop("`stratum_weights` must be a named numeric vector of strictly positive weights summing to 1.",
         call. = FALSE)
  }
  if (any(!is.finite(stratum_weights) | stratum_weights <= 0.0)) {
    stop("All entries in `stratum_weights` must be finite and strictly positive.", call. = FALSE)
  }
  if (abs(sum(stratum_weights) - 1.0) > 1e-8) {
    stop(sprintf("`stratum_weights` must sum to 1 (got %.12g).", sum(stratum_weights)), call. = FALSE)
  }
  stratum_weights
}

# Check balanced rounds (equal J_i across all respondents, same round set)
check_balanced_rounds <- function(data, respondent, round_col, require_consecutive_int = FALSE) {
  rc <- factorize_ids(data[[respondent]])
  resp_codes <- rc$codes
  N <- length(rc$uniques)
  r_vals <- data[[round_col]]

  if (isTRUE(require_consecutive_int)) {
    r_num <- coerce_numeric_finite(r_vals, round_col)
    if (any(r_num != floor(r_num))) {
      stop(sprintf("Round column '%s' must contain consecutive integer indices.", round_col),
           call. = FALSE)
    }
    r_int <- as.integer(r_num)
    sorted_rounds <- sort(unique(r_int))
    J <- length(sorted_rounds)
    if (J < 2L || any(diff(sorted_rounds) != 1L)) {
      stop(sprintf("Round column '%s' must have consecutive integer values.", round_col),
           call. = FALSE)
    }
    round_pos <- match(r_int, sorted_rounds)
  } else {
    sorted_rounds <- sort_levels_deterministic(r_vals)
    J <- length(sorted_rounds)
    if (J < 2L) {
      stop(sprintf("Estimator requires at least 2 rounds per respondent; got J = %d.", J),
           call. = FALSE)
    }
    r_cmp <- if (is.factor(r_vals) || is.character(sorted_rounds)) as.character(r_vals) else r_vals
    round_pos <- match(r_cmp, sorted_rounds)
  }

  if (nrow(data) != N * J) {
    stop(
      sprintf("Estimator requires a balanced design (N * J rows); got %d rows for N = %d, J = %d.",
              nrow(data), N, J),
      call. = FALSE
    )
  }
  counts <- tabulate(resp_codes, nbins = N)
  if (any(counts != J)) {
    stop("Estimator requires equal J_i across all respondents.", call. = FALSE)
  }
  list(resp_codes = resp_codes, round_pos = as.integer(round_pos), N = N, J = J,
       sorted_rounds = sorted_rounds)
}
