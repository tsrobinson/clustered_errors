\name{estimate_forced_choice}
\alias{estimate_forced_choice}
\alias{scale_no_tie_profile_diff}
\title{Forced-Choice Conjoint Cross-Task Variance and Heterogeneity Estimator}
\description{
Estimates AMCEs, cross-task finite-population interpolated and sharpened
variances, and moderator-free treatment-effect heterogeneity for forced-choice
conjoint experiments with \eqn{K \ge 2} profiles per choice task.
}
\usage{
estimate_forced_choice(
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
)

scale_no_tie_profile_diff(value, n_levels, is_variance = FALSE)
}
\arguments{
  \item{data}{A \code{data.frame} with one row per \code{(respondent, task, profile)}.}
  \item{formula}{Optional two-sided formula \code{outcome ~ attr1 + attr2}.}
  \item{respondent}{Respondent ID column name.}
  \item{task}{Choice-task ID column name.}
  \item{profile}{Profile-within-task ID column name.}
  \item{outcome}{Numeric outcome column (e.g., binary choice indicator).}
  \item{treatment}{Optional single binary treatment column.}
  \item{attributes}{Optional character vector of attribute column names.}
  \item{reference_levels}{Optional named list/vector of omitted baseline levels.}
  \item{pre_encoded}{Logical; if \code{TRUE}, use \code{attributes} directly as numeric regressors.}
  \item{weight}{Optional respondent-constant survey weight column.}
  \item{inclusion_prob}{Optional respondent-constant inclusion probability column.}
  \item{profile_ipw}{Optional profile-level IPW weight column.}
  \item{stratum}{Optional stratum column for restricted conjoints.}
  \item{stratum_weights}{Optional named numeric vector of positive target stratum weights summing to 1.}
  \item{no_tie_profiles}{\code{FALSE}, \code{TRUE} (auto-detect at \eqn{K=2}), character vector of attributes, or named integer level-count vector.}
  \item{no_tie_target}{Either \code{"amce"} or \code{"profile_diff"}.}
  \item{covariates}{Optional character vector of pre-treatment covariate columns.}
  \item{lin}{Logical; if \code{TRUE}, include centered respondent covariates and attribute interactions.}
  \item{categorical_covariates}{Optional subset of \code{covariates} forced to dummy encoding.}
  \item{covariate_reference_levels}{Optional baseline levels for categorical covariates.}
  \item{q}{Optional scalar sampling share in \code{[0, 1]}.}
  \item{alpha}{Significance level in \code{(0, 1)}.}
  \item{inference}{Reference distribution: \code{"normal"}, \code{"t"}, or \code{"auto"}.}
  \item{allow_incomplete_tasks}{Logical; allow tasks with fewer than \eqn{K} profiles.}
  \item{value}{Numeric scalar or vector to scale.}
  \item{n_levels}{Integer number of attribute levels \eqn{m_\ell \ge 2}.}
  \item{is_variance}{Logical; if \code{TRUE}, multiply by \eqn{(m_\ell / (m_\ell - 1))^2}.}
}
\value{
An object of S3 class \code{"ce_forced_choice"} (or scaled numeric value(s) for
\code{scale_no_tie_profile_diff}).
}
\examples{
set.seed(3)
N <- 60; Tn <- 5; K <- 2
df <- expand.grid(profile = seq_len(K), task = seq_len(Tn), respondent = seq_len(N))
df$a1 <- sample(c("X", "Y"), nrow(df), replace = TRUE)
df$a2 <- sample(c("Low", "Mid", "High"), nrow(df), replace = TRUE)
u <- 0.6 * (df$a1 == "Y") + rnorm(nrow(df))
df$outcome <- ave(u, df$respondent, df$task, FUN = function(z) as.numeric(seq_along(z) == which.max(z)))

res <- estimate_forced_choice(df, outcome ~ a1 + a2)
res
}
