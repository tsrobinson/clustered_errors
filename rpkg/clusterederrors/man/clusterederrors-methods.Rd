\name{clusterederrors-methods}
\alias{tidy}
\alias{tidy.ce_two_arm}
\alias{tidy.ce_cr2}
\alias{tidy.ce_weighted}
\alias{tidy.ce_factorial}
\alias{tidy.ce_forced_choice}
\alias{tidy.ce_carryover}
\alias{tidy.ce_multi_carryover}
\alias{moderator_r2}
\alias{print.ce_two_arm}
\alias{summary.ce_two_arm}
\alias{as.data.frame.ce_two_arm}
\alias{print.ce_cr2}
\alias{summary.ce_cr2}
\alias{as.data.frame.ce_cr2}
\alias{print.ce_weighted}
\alias{summary.ce_weighted}
\alias{as.data.frame.ce_weighted}
\alias{print.ce_factorial}
\alias{summary.ce_factorial}
\alias{as.data.frame.ce_factorial}
\alias{print.ce_forced_choice}
\alias{summary.ce_forced_choice}
\alias{as.data.frame.ce_forced_choice}
\alias{print.ce_carryover}
\alias{summary.ce_carryover}
\alias{as.data.frame.ce_carryover}
\alias{print.ce_multi_carryover}
\alias{summary.ce_multi_carryover}
\alias{as.data.frame.ce_multi_carryover}
\title{S3 Reporting Methods and Moderator R-squared Helper}
\description{
Provides \code{print}, \code{summary}, \code{as.data.frame}, and \code{tidy}
methods for all \pkg{clusterederrors} result objects, plus \code{moderator_r2}
to compute \eqn{\widehat{R}^2_{\mathrm{het}} = 1 - \hat{\sigma}_{\tau \mid Z}^2 / \hat{\sigma}_\tau^2}.
}
\usage{
tidy(x, ...)

moderator_r2(base_fit, lin_fit)

\method{tidy}{ce_two_arm}(x, ...)
\method{tidy}{ce_cr2}(x, ...)
\method{tidy}{ce_weighted}(x, ...)
\method{tidy}{ce_factorial}(x, attributes_only = TRUE, ...)
\method{tidy}{ce_forced_choice}(x, attributes_only = TRUE, ...)
\method{tidy}{ce_carryover}(x, ...)
\method{tidy}{ce_multi_carryover}(x, ...)

\method{as.data.frame}{ce_two_arm}(x, row.names = NULL, optional = FALSE, ...)
\method{as.data.frame}{ce_cr2}(x, row.names = NULL, optional = FALSE, ...)
\method{as.data.frame}{ce_weighted}(x, row.names = NULL, optional = FALSE, ...)
\method{as.data.frame}{ce_factorial}(x, row.names = NULL, optional = FALSE, attributes_only = FALSE, ...)
\method{as.data.frame}{ce_forced_choice}(x, row.names = NULL, optional = FALSE, attributes_only = FALSE, ...)
\method{as.data.frame}{ce_carryover}(x, row.names = NULL, optional = FALSE, ...)
\method{as.data.frame}{ce_multi_carryover}(x, row.names = NULL, optional = FALSE, ...)

\method{print}{ce_two_arm}(x, digits = 4L, ...)
\method{print}{ce_cr2}(x, digits = 4L, ...)
\method{print}{ce_weighted}(x, digits = 4L, ...)
\method{print}{ce_factorial}(x, digits = 4L, ...)
\method{print}{ce_forced_choice}(x, digits = 4L, ...)
\method{print}{ce_carryover}(x, digits = 4L, ...)
\method{print}{ce_multi_carryover}(x, digits = 4L, ...)

\method{summary}{ce_two_arm}(object, ...)
\method{summary}{ce_cr2}(object, ...)
\method{summary}{ce_weighted}(object, ...)
\method{summary}{ce_factorial}(object, ...)
\method{summary}{ce_forced_choice}(object, ...)
\method{summary}{ce_carryover}(object, ...)
\method{summary}{ce_multi_carryover}(object, ...)
}
\arguments{
  \item{x, object}{A result object returned by \pkg{clusterederrors}.}
  \item{base_fit}{Unconditioned \code{ce_factorial} or \code{ce_forced_choice} fit.}
  \item{lin_fit}{Lin-interacted \code{ce_factorial} or \code{ce_forced_choice} fit.}
  \item{row.names}{Optional character vector of row names for the returned \code{data.frame}.}
  \item{optional}{Logical; unused, included for S3 \code{as.data.frame} generic compatibility.}
  \item{attributes_only}{Logical; return only primary attribute contrasts (excluding covariate/interaction rows).}
  \item{digits}{Number of significant digits to print.}
  \item{...}{Additional arguments (currently unused).}
}
\value{
A \code{data.frame} (for \code{tidy}, \code{as.data.frame}, and \code{moderator_r2})
or the input object invisibly (for \code{print} and \code{summary}).
}
