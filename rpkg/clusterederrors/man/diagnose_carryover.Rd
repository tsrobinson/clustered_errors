\name{diagnose_carryover}
\alias{diagnose_carryover}
\title{Lag-Stratified Diagnostic for First-Order Interactive Carryover}
\description{
Compares adjacent (\eqn{|j - k| = 1}) versus non-adjacent (\eqn{|j - k| \ge 2})
cross-round or cross-task score products to test for lag-dependent
treatment-effect persistence (\eqn{T_{\mathrm{carry}}}) and report the
non-adjacent heterogeneity estimate.
}
\usage{
diagnose_carryover(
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
)
}
\arguments{
  \item{data}{A \code{data.frame}.}
  \item{formula}{Optional two-sided formula.}
  \item{respondent}{Respondent ID column name.}
  \item{round}{Ordered integer round column name.}
  \item{treatment}{Binary treatment column name.}
  \item{outcome}{Numeric outcome column name.}
  \item{drop_round1}{Logical; drop the initial round/task (requires \eqn{J \ge 4}).}
  \item{alpha}{Significance level in \code{(0, 1)}.}
  \item{inference}{Reference distribution: \code{"normal"}, \code{"t"}, or \code{"auto"}.}
  \item{attributes}{Optional attribute column names for multi-attribute designs.}
  \item{reference_levels}{Optional baseline levels for categorical attributes.}
  \item{pre_encoded}{Logical; treat \code{attributes} as pre-encoded numeric regressors.}
  \item{forced_choice}{Logical; aggregate scores at the task level for forced-choice conjoints.}
  \item{task}{Task ID column name (when \code{forced_choice = TRUE}).}
  \item{profile}{Profile ID column name (when \code{forced_choice = TRUE}).}
  \item{task_order}{Optional explicit integer ordering column.}
  \item{weight}{Optional respondent-constant survey weight column.}
  \item{profile_ipw}{Optional profile-level IPW column.}
  \item{allow_unbalanced}{Logical; allow unequal period counts across respondents.}
  \item{allow_incomplete_tasks}{Logical; allow incomplete forced-choice tasks.}
}
\value{
An object of class \code{"ce_carryover"} (two-arm balanced unweighted) or
\code{"ce_multi_carryover"} (multi-attribute, forced-choice, weighted, or unbalanced).
}
\examples{
set.seed(4)
N <- 80; J <- 5
df <- expand.grid(round = seq_len(J), respondent = seq_len(N))
df$treatment <- rbinom(nrow(df), 1, 0.5)
df$outcome <- rnorm(nrow(df)) + 0.4 * df$treatment
diagnose_carryover(df, outcome ~ treatment)
}
