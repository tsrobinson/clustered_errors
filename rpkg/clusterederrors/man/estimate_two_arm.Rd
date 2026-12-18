\name{estimate_two_arm}
\alias{estimate_two_arm}
\alias{estimate_pate}
\alias{estimate_sate}
\alias{variance_at}
\alias{estimate_cr2}
\alias{estimate_weighted}
\title{Two-Arm Repeated-Measures Variance Interpolation and Heterogeneity Audit}
\description{
Estimates the average treatment effect, finite-population interpolated and
sharpened variances at sampled share \eqn{q = N / M}, and moderator-free
treatment-effect heterogeneity for two-arm repeated-measures survey
experiments, including small-sample exact scalar CR2 and survey-weighted
linear Hajek variants.
}
\usage{
estimate_two_arm(
  data,
  formula = NULL,
  respondent = "respondent",
  round = "round",
  treatment = "treatment",
  outcome = "outcome",
  q = 0,
  alpha = 0.05,
  inference = c("normal", "t", "auto")
)

estimate_pate(
  data,
  formula = NULL,
  respondent = "respondent",
  round = "round",
  treatment = "treatment",
  outcome = "outcome",
  alpha = 0.05,
  inference = c("normal", "t", "auto")
)

estimate_sate(
  data,
  formula = NULL,
  respondent = "respondent",
  round = "round",
  treatment = "treatment",
  outcome = "outcome",
  alpha = 0.05,
  inference = c("normal", "t", "auto")
)

variance_at(object, q)

estimate_cr2(
  data,
  formula = NULL,
  respondent = "respondent",
  round = "round",
  treatment = "treatment",
  outcome = "outcome",
  q = 0,
  alpha = 0.05,
  inference = c("t", "normal", "auto")
)

estimate_weighted(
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
)
}
\arguments{
  \item{data}{A \code{data.frame} with one row per \code{(respondent, round)}.}
  \item{formula}{Optional two-sided formula \code{outcome ~ treatment}.}
  \item{respondent}{Respondent identifier column name.}
  \item{round}{Round identifier column name.}
  \item{treatment}{Binary treatment indicator column taking values in \code{\{0, 1\}}.}
  \item{outcome}{Numeric outcome column.}
  \item{q}{Sampled respondent share \eqn{q = N / M \in [0, 1]} (\code{0} for PATE, \code{1} for SATE).}
  \item{alpha}{Significance level in \code{(0, 1)} for two-sided confidence intervals.}
  \item{inference}{Reference distribution: \code{"normal"}, \code{"t"}, or \code{"auto"}.}
  \item{object}{A fitted \code{ce_two_arm}, \code{ce_cr2}, \code{ce_factorial}, or \code{ce_forced_choice} object.}
  \item{weight}{Strictly positive respondent-constant survey weight column.}
  \item{inclusion_prob}{Optional respondent-constant inclusion probability column in \code{[0, 1]}.}
}
\value{
An S3 object of class \code{"ce_two_arm"}, \code{"ce_cr2"}, or \code{"ce_weighted"}
(or a list / \code{data.frame} for \code{variance_at}).
}
\examples{
set.seed(1)
N <- 80; J <- 5
df <- expand.grid(round = seq_len(J), respondent = seq_len(N))
tau_i <- rnorm(N, 0.5, 0.4)
a_i <- rnorm(N, 0, 1.0)
df$treatment <- rbinom(nrow(df), 1, 0.5)
df$outcome <- a_i[df$respondent] + tau_i[df$respondent] * df$treatment + rnorm(nrow(df), 0, 0.5)

res <- estimate_two_arm(df, outcome ~ treatment, q = 0)
res
variance_at(res, q = 1)
estimate_cr2(df, outcome ~ treatment, q = 0)
}
