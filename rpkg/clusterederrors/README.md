# `clusterederrors`

R companion package for *When Should We Cluster Standard Errors in Repeated-Measures Survey Experiments? Finite-Population Inference and Moderator-Free Treatment-Effect Heterogeneity* (Thomas S. Robinson).

Zero non-base dependencies (`stats` only). Implements the complete four-step practitioner workflow from Section 5 of the paper with exact numerical parity to the Python `clustered_errors` reference package:

1. **Match SEs to the target estimand ($q = N / M$):** `estimate_two_arm()`, `estimate_pate()`, `estimate_sate()`, `estimate_factorial()`, `estimate_forced_choice()`, `variance_at()`.
2. **Audit moderator-free persistent heterogeneity ($\hat{\sigma}_\tau^2$, $\hat{\sigma}_\tau$, $T_{\mathrm{IF}}$, BH FDR):** computed directly from the clustered-minus-robust (or respondent-minus-task) variance gap, with small-sample `estimate_cr2()` and survey-weighted `estimate_weighted()`.
3. **Quantify covariate-explained dispersion ($\widehat{R}^2_{\mathrm{het}}$):** Lin-interacted respondent covariates (`covariates = ..., lin = TRUE`) and `moderator_r2(base_fit, lin_fit)`.
4. **Check lag-dependent persistence / interactive carryover:** `diagnose_carryover()` for two-arm, multi-attribute factorial, and forced-choice conjoint designs.

## Installation

```r
# From local source directory:
install.packages("rpkg/clusterederrors", repos = NULL, type = "source")
```

## Quick Start

```r
library(clusterederrors)

# 1. Two-arm repeated vignette (PATE q = 0 vs. SATE q = 1)
res <- estimate_two_arm(vignette_df, outcome ~ treatment, q = 0)
res
variance_at(res, q = 1)

# 2. Forced-choice conjoint (cross-task clustering eliminates zero-sum bias)
fc_base <- estimate_forced_choice(conjoint_df, chosen ~ attr1 + attr2,
                                  respondent = "resp_id", task = "task_id", profile = "prof_id")
tidy(fc_base)

# 3. Lin-interacted moderators & share of heterogeneity explained
fc_lin <- estimate_forced_choice(conjoint_df, chosen ~ attr1 + attr2,
                                 respondent = "resp_id", task = "task_id", profile = "prof_id",
                                 covariates = c("party", "age"), lin = TRUE)
moderator_r2(fc_base, fc_lin)

# 4. Lag-1 interactive carryover diagnostic (J, T >= 4)
diagnose_carryover(conjoint_df, chosen ~ attr1 + attr2,
                   respondent = "resp_id", task = "task_id", profile = "prof_id",
                   forced_choice = TRUE)
```
