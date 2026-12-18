\name{estimate_factorial}
\alias{estimate_factorial}
\title{Multi-Attribute Factorial and Rating Conjoint Estimator}
\description{
Estimates multi-attribute AMCEs, finite-population interpolated and sharpened
variances, and moderator-free heterogeneity statistics with optional profile
IPW weights, respondent survey weights (linear Hajek heterogeneity),
additive or Lin-interacted covariates, and stratum-conditional restricted-conjoint
estimation.
}
\usage{
estimate_factorial(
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
)
}
\arguments{
  \item{data}{A \code{data.frame} with one row per \code{(respondent, round)}.}
  \item{formula}{Optional two-sided formula \code{outcome ~ attr1 + attr2}.}
  \item{attributes}{Character vector of attribute column names.}
  \item{respondent}{Respondent ID column name.}
  \item{round}{Round ID column name.}
  \item{outcome}{Numeric outcome column name.}
  \item{reference_levels}{Optional named list/vector of omitted baseline levels.}
  \item{pre_encoded}{Logical; if \code{TRUE}, use \code{attributes} columns directly as numeric regressors.}
  \item{profile_ipw}{Optional column name of strictly positive profile-level IPW weights.}
  \item{weight}{Optional column name of respondent-constant survey weights.}
  \item{inclusion_prob}{Optional respondent-constant inclusion probability column.}
  \item{stratum}{Optional stratum column for restricted conjoints.}
  \item{stratum_weights}{Optional named numeric vector of positive target stratum weights summing to 1.}
  \item{covariates}{Optional character vector of pre-treatment covariate columns.}
  \item{lin}{Logical; if \code{TRUE}, include centered respondent covariates and attribute interactions.}
  \item{categorical_covariates}{Optional subset of \code{covariates} forced to dummy encoding.}
  \item{covariate_reference_levels}{Optional baseline levels for categorical covariates.}
  \item{q}{Optional scalar sampling share in \code{[0, 1]}.}
  \item{alpha}{Significance level in \code{(0, 1)}.}
  \item{inference}{Reference distribution: \code{"normal"}, \code{"t"}, or \code{"auto"}.}
}
\value{
An object of S3 class \code{"ce_factorial"} containing per-contrast summary
table \code{$table}, variance matrices, and cross-attribute covariance
\code{$Sigma_tau_hat}.
}
\examples{
set.seed(2)
N <- 80; J <- 6
df <- expand.grid(round = seq_len(J), respondent = seq_len(N))
df$a1 <- sample(c("A", "B", "C"), nrow(df), replace = TRUE)
df$a2 <- sample(c("Low", "High"), nrow(df), replace = TRUE)
df$z <- rnorm(N)[df$respondent]
df$outcome <- 0.5 * (df$a1 == "B") + 0.3 * df$z * (df$a2 == "High") + rnorm(nrow(df))

base <- estimate_factorial(df, outcome ~ a1 + a2)
lin  <- estimate_factorial(df, outcome ~ a1 + a2, covariates = "z", lin = TRUE)
moderator_r2(base, lin)
}
