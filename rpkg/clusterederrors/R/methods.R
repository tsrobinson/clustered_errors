# S3 print, summary, as.data.frame, tidy methods, and moderator_r2 helper.

#' Tidy Summary Generic
#'
#' Returns a tidy \code{data.frame} representation of a \code{clusterederrors}
#' result object (compatible with \pkg{broom} conventions without requiring
#' \pkg{broom}).
#'
#' @param x An estimation result object from \pkg{clusterederrors}.
#' @param ... Additional arguments passed to methods.
#' @return A \code{data.frame}.
#' @export
tidy <- function(x, ...) {
  UseMethod("tidy")
}

#' Compute Share of Persistent Heterogeneity Explained by Moderators
#'
#' Computes \eqn{\widehat{R}^2_{\mathrm{het}} = 1 - \hat{\sigma}_{\tau \mid Z}^2 / \hat{\sigma}_\tau^2}
#' comparing an unconditioned \code{ce_factorial} or \code{ce_forced_choice} fit
#' against a Lin-interacted fit on the same attributes.
#'
#' @param base_fit Unconditioned \code{ce_factorial} or \code{ce_forced_choice} object.
#' @param lin_fit Lin-interacted \code{ce_factorial} or \code{ce_forced_choice} object.
#' @return A \code{data.frame} with columns \code{term}, \code{sigma_tau_sq_base},
#'   \code{sigma_tau_sq_resid}, \code{r2_het}, and \code{p_value_resid}.
#' @export
moderator_r2 <- function(base_fit, lin_fit) {
  if (inherits(base_fit, "ce_factorial") && inherits(lin_fit, "ce_factorial")) {
    sig_col <- "sigma_tau_sq_hat"
    p_col <- "p_value"
  } else if (inherits(base_fit, "ce_forced_choice") && inherits(lin_fit, "ce_forced_choice")) {
    sig_col <- "sigma_tau_task_sq_hat"
    p_col <- "p_value_cross"
  } else {
    stop("`base_fit` and `lin_fit` must both be `ce_factorial` or both `ce_forced_choice`.",
         call. = FALSE)
  }
  terms_common <- intersect(base_fit$attribute_terms, lin_fit$attribute_terms)
  if (length(terms_common) == 0L) {
    stop("No shared attribute terms between `base_fit` and `lin_fit`.", call. = FALSE)
  }
  b_idx <- match(terms_common, base_fit$table$term)
  l_idx <- match(terms_common, lin_fit$table$term)
  s_base <- base_fit$table[[sig_col]][b_idx]
  s_res <- lin_fit$table[[sig_col]][l_idx]
  r2 <- ifelse(is.finite(s_base) & s_base > 0.0, 1.0 - s_res / s_base, NaN)
  data.frame(
    term = terms_common,
    sigma_tau_sq_base = s_base,
    sigma_tau_sq_resid = s_res,
    r2_het = r2,
    p_value_resid = lin_fit$table[[p_col]][l_idx],
    stringsAsFactors = FALSE
  )
}

# ---- ce_two_arm ----

#' @export
as.data.frame.ce_two_arm <- function(x, row.names = NULL, optional = FALSE, ...) {
  out <- data.frame(
    term = "treatment",
    estimate = x$tau_hat,
    se_hc2 = x$se_hc2,
    se_cr0 = x$se_cr0,
    se_q = x$se_q,
    se_sharp_q = x$se_sharp_q,
    ci_sharp_low = x$ci_sharp_q[1L],
    ci_sharp_high = x$ci_sharp_q[2L],
    sigma_tau_sq_hat = x$sigma_tau_sq_hat,
    sigma_tau_hat = x$sigma_tau_hat,
    se_sigma_tau_sq_if = x$se_sigma_tau_sq_if,
    T = x$T,
    p_value = x$p_value,
    T_if = x$T_if,
    p_value_if = x$p_value_if,
    q = x$q,
    N = x$N,
    n_S = x$n_S,
    stringsAsFactors = FALSE
  )
  if (!is.null(row.names)) rownames(out) <- row.names
  out
}

#' @export
tidy.ce_two_arm <- function(x, ...) as.data.frame(x, ...)

#' @export
print.ce_two_arm <- function(x, digits = 4L, ...) {
  cat(sprintf(
    "Two-Arm Repeated-Measures Audit (N = %d, n = %d, J = %s, q = %.3f, inf = %s)\n",
    x$N, x$n_S,
    if (x$is_balanced) as.character(x$J_min) else sprintf("%d..%d", x$J_min, x$J_max),
    x$q, x$inference
  ))
  cat(sprintf(
    "  tau_hat = %.*f | SE(HC2) = %.*f | SE(CR0) = %.*f | SE_sharp(q) = %.*f\n",
    digits, x$tau_hat, digits, x$se_hc2, digits, x$se_cr0, digits, x$se_sharp_q
  ))
  cat(sprintf(
    "  sigma_tau^2 = %.*f (sigma_tau = %.*f) | T_IF = %.*f (p = %.4g) | T = %.*f (p = %.4g)\n",
    digits, x$sigma_tau_sq_hat, digits, x$sigma_tau_hat,
    digits, x$T_if, x$p_value_if, digits, x$T, x$p_value
  ))
  if (length(x$warnings) > 0L) {
    cat("  Warnings:", paste(x$warnings, collapse = ", "), "\n")
  }
  invisible(x)
}

#' @export
summary.ce_two_arm <- function(object, ...) {
  print(object, ...)
  invisible(as.data.frame(object))
}

# ---- ce_cr2 ----

#' @export
as.data.frame.ce_cr2 <- function(x, row.names = NULL, optional = FALSE, ...) {
  out <- data.frame(
    term = "treatment",
    estimate = x$tau_hat,
    se_hc2 = x$se_hc2,
    se_cr2 = x$se_cr2,
    se_cr2_q = x$se_cr2_q,
    se_sharp_cr2_q = x$se_sharp_cr2_q,
    ci_sharp_low = x$ci_sharp_cr2_q[1L],
    ci_sharp_high = x$ci_sharp_cr2_q[2L],
    sigma_tau_sq_cr2 = x$sigma_tau_sq_cr2,
    sigma_tau_cr2 = x$sigma_tau_cr2,
    T_cr2 = x$T_cr2,
    p_value_cr2 = x$p_value_cr2,
    q = x$q,
    N = x$N,
    n_S = x$n_S,
    stringsAsFactors = FALSE
  )
  if (!is.null(row.names)) rownames(out) <- row.names
  out
}

#' @export
tidy.ce_cr2 <- function(x, ...) as.data.frame(x, ...)

#' @export
print.ce_cr2 <- function(x, digits = 4L, ...) {
  cat(sprintf(
    "Two-Arm Small-Sample CR2 Audit (N = %d, n = %d, q = %.3f, inf = %s)\n",
    x$N, x$n_S, x$q, x$inference
  ))
  cat(sprintf(
    "  tau_hat = %.*f | SE(HC2) = %.*f | SE(CR2) = %.*f | SE_sharp_CR2(q) = %.*f\n",
    digits, x$tau_hat, digits, x$se_hc2, digits, x$se_cr2, digits, x$se_sharp_cr2_q
  ))
  cat(sprintf(
    "  sigma_tau_CR2^2 = %.*f (sigma = %.*f) | T_CR2 = %.*f (p = %.4g)\n",
    digits, x$sigma_tau_sq_cr2, digits, x$sigma_tau_cr2, digits, x$T_cr2, x$p_value_cr2
  ))
  invisible(x)
}

#' @export
summary.ce_cr2 <- function(object, ...) {
  print(object, ...)
  invisible(as.data.frame(object))
}

# ---- ce_weighted ----

#' @export
as.data.frame.ce_weighted <- function(x, row.names = NULL, optional = FALSE, ...) {
  out <- data.frame(
    term = "treatment",
    estimate = x$tau_hat_w,
    se_hc2_w = x$se_hc2_w,
    se_cr0_w = x$se_cr0_w,
    se_w_pi = x$se_w_pi,
    se_sharp_w_pi = x$se_sharp_w_pi,
    sigma_tau_sq_w = x$sigma_tau_sq_w,
    sigma_tau_w = x$sigma_tau_w,
    T_w = x$T_w,
    p_value_w = x$p_value_w,
    N = x$N,
    J = x$J,
    stringsAsFactors = FALSE
  )
  if (!is.null(row.names)) rownames(out) <- row.names
  out
}

#' @export
tidy.ce_weighted <- function(x, ...) as.data.frame(x, ...)

#' @export
print.ce_weighted <- function(x, digits = 4L, ...) {
  cat(sprintf(
    "Survey-Weighted Two-Arm Audit (N = %d, J = %d, inf = %s)\n",
    x$N, x$J, x$inference
  ))
  cat(sprintf(
    "  tau_hat_w = %.*f | SE(HC2) = %.*f | SE(CR0) = %.*f | SE_sharp_w = %.*f\n",
    digits, x$tau_hat_w, digits, x$se_hc2_w, digits, x$se_cr0_w, digits, x$se_sharp_w_pi
  ))
  cat(sprintf(
    "  sigma_tau_w^2 = %.*f (sigma = %.*f) | T_w = %.*f (p = %.4g)\n",
    digits, x$sigma_tau_sq_w, digits, x$sigma_tau_w, digits, x$T_w, x$p_value_w
  ))
  invisible(x)
}

#' @export
summary.ce_weighted <- function(object, ...) {
  print(object, ...)
  invisible(as.data.frame(object))
}

# ---- ce_factorial ----

#' @export
as.data.frame.ce_factorial <- function(x, row.names = NULL, optional = FALSE,
                                       attributes_only = FALSE, ...) {
  tab <- x$table
  if (isTRUE(attributes_only)) {
    tab <- tab[tab$term %in% x$attribute_terms, , drop = FALSE]
  }
  rownames(tab) <- if (is.null(row.names)) NULL else row.names
  tab
}

#' @export
tidy.ce_factorial <- function(x, attributes_only = TRUE, ...) {
  as.data.frame(x, attributes_only = attributes_only, ...)
}

#' @export
print.ce_factorial <- function(x, digits = 4L, ...) {
  cat(sprintf(
    "Multi-Attribute Factorial Audit (N = %d, n = %d, J = %s, q = %.3f, inf = %s)\n",
    x$N, x$n_S,
    if (x$is_balanced) as.character(x$J_min) else sprintf("%d..%d", x$J_min, x$J_max),
    x$q, x$inference
  ))
  sub <- x$table[x$table$term %in% x$attribute_terms,
                 c("term", "estimate", "se_cr0", "se_sharp_q", "sigma_tau_hat", "T", "p_value", "p_value_bh"),
                 drop = FALSE]
  print(sub, digits = digits, row.names = FALSE)
  if (length(x$warnings) > 0L) {
    cat("Warnings:", paste(x$warnings, collapse = ", "), "\n")
  }
  invisible(x)
}

#' @export
summary.ce_factorial <- function(object, ...) {
  print(object, ...)
  invisible(object$table)
}

# ---- ce_forced_choice ----

#' @export
as.data.frame.ce_forced_choice <- function(x, row.names = NULL, optional = FALSE,
                                           attributes_only = FALSE, ...) {
  tab <- x$table
  if (isTRUE(attributes_only)) {
    tab <- tab[tab$term %in% x$attribute_terms, , drop = FALSE]
  }
  rownames(tab) <- if (is.null(row.names)) NULL else row.names
  tab
}

#' @export
tidy.ce_forced_choice <- function(x, attributes_only = TRUE, ...) {
  as.data.frame(x, attributes_only = attributes_only, ...)
}

#' @export
print.ce_forced_choice <- function(x, digits = 4L, ...) {
  cat(sprintf(
    "Forced-Choice Conjoint Cross-Task Audit (N = %d, tasks = %d, K = %d, q = %.3f, inf = %s)\n",
    x$N, x$n_T, x$K, x$q, x$inference
  ))
  sub <- x$table[x$table$term %in% x$attribute_terms,
                 c("term", "estimate", "se_cr0_resp", "se_fc_sharp_q",
                   "sigma_tau_task_hat", "T_cross", "p_value_cross", "p_value_cross_bh"),
                 drop = FALSE]
  print(sub, digits = digits, row.names = FALSE)
  if (length(x$warnings) > 0L) {
    cat("Warnings:", paste(x$warnings, collapse = ", "), "\n")
  }
  invisible(x)
}

#' @export
summary.ce_forced_choice <- function(object, ...) {
  print(object, ...)
  invisible(object$table)
}

# ---- ce_carryover & ce_multi_carryover ----

#' @export
as.data.frame.ce_carryover <- function(x, row.names = NULL, optional = FALSE, ...) {
  out <- data.frame(
    term = "treatment",
    sigma_tau_sq_adj = x$sigma_tau_sq_adj,
    sigma_tau_sq_nonadj = x$sigma_tau_sq_nonadj,
    sigma_tau_nonadj = x$sigma_tau_nonadj,
    delta_lag_mean = x$delta_lag_mean,
    delta_lag_sd = x$delta_lag_sd,
    T_carry = x$T_carry,
    p_value_carry = x$p_value_carry,
    reject_no_carryover = x$reject_no_carryover,
    stringsAsFactors = FALSE
  )
  if (!is.null(row.names)) rownames(out) <- row.names
  out
}

#' @export
tidy.ce_carryover <- function(x, ...) as.data.frame(x, ...)

#' @export
print.ce_carryover <- function(x, digits = 4L, ...) {
  cat(sprintf(
    "Lag-1 Carryover Diagnostic (N = %d, J_used = %d/%d, drop_round1 = %s)\n",
    x$N, x$J_used, x$J_total, as.character(x$drop_round1)
  ))
  cat(sprintf(
    "  sigma_adj^2 = %.*f | sigma_nonadj^2 = %.*f (sigma_nonadj = %.*f)\n",
    digits, x$sigma_tau_sq_adj, digits, x$sigma_tau_sq_nonadj, digits, x$sigma_tau_nonadj
  ))
  cat(sprintf(
    "  T_carry = %.*f (p = %.4g, reject = %s)\n",
    digits, x$T_carry, x$p_value_carry, as.character(x$reject_no_carryover)
  ))
  invisible(x)
}

#' @export
summary.ce_carryover <- function(object, ...) {
  print(object, ...)
  invisible(as.data.frame(object))
}

#' @export
as.data.frame.ce_multi_carryover <- function(x, row.names = NULL, optional = FALSE, ...) {
  tab <- x$table
  rownames(tab) <- if (is.null(row.names)) NULL else row.names
  tab
}

#' @export
tidy.ce_multi_carryover <- function(x, ...) as.data.frame(x, ...)

#' @export
print.ce_multi_carryover <- function(x, digits = 4L, ...) {
  cat(sprintf(
    "Multi-Attribute Carryover Diagnostic (forced_choice = %s, N = %d, J_used = %d/%d)\n",
    as.character(x$forced_choice), x$N, x$J_used, x$J_total
  ))
  sub <- x$table[, c("term", "sigma_tau_sq_adj", "sigma_tau_sq_nonadj",
                     "T_carry", "p_value_carry", "reject_no_carryover"), drop = FALSE]
  print(sub, digits = digits, row.names = FALSE)
  invisible(x)
}

#' @export
summary.ce_multi_carryover <- function(object, ...) {
  print(object, ...)
  invisible(object$table)
}
