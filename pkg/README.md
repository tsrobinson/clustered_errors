# `clustered_errors` (Python Package — A6 Deliverable)

## What It Is
`clustered_errors` is a self-contained Python implementation of the clustered-minus-robust variance gap estimators, finite-population target-share variance bounds, persistent effect heterogeneity estimators/tests, and carryover diagnostics specified in `theory/spec.md` (v1.2) and extended for all pre-registered composite empirical audit routes in `audit/analysis_plan.md` (v1.0) for repeated-measures survey experiments with round-level within-respondent treatment randomization.

Per PI Decision #5 (`status/pi_decisions.md`), Phase 2 delivers the Python package (`pkg/`) only; any companion R port (`pkg_r/`) is deferred until after the Gate 3 format decision.

## How It Was Made
Implemented in strict isolation from `theory/spec.md` (v1.2), `audit/analysis_plan.md`, and `data/registry.csv` metadata alone (without inspecting `theory/results.tex`, `sim/`, or `redteam/`), using IEEE-754 `float64` vectorized NumPy/SciPy/Pandas operations and explicit non-degeneracy guards.

## Installation & Testing

Install in editable mode from the project root:

```bash
pip install --no-build-isolation --no-deps -e pkg/
```

Run the unit and integration test suite (zero warnings/failures enforced with `-W error`):

```bash
make test-pkg
```

Run the worked examples:

```bash
# Frozen CC0 1.0 replication study (Heinzel, Weaver & Jorgensen 2024, APSR)
python3 pkg/examples/worked_example_worldbank2024.py

# Deterministic synthetic benchmark examples (vignette + paired forced-choice)
python3 pkg/examples/worked_example.py
```

## Public API Overview

All functions operate on a long-format `pandas.DataFrame` with one row per `(respondent, round)` (or `(respondent, task, profile)` in forced-choice mode).

| Spec / Audit Section | Function | Purpose |
| --- | --- | --- |
| §1 (C1–C4) | `estimate_two_arm`, `estimate_pate`, `estimate_sate` | Two-arm pooled OLS $\hat\tau$, HC0/HC2/CR0, gap $C$, respondent-scaled $C_{\mathrm{sharp}}$, $\hat V(q)$, $\hat V_{\mathrm{sharp}}(q)$, $\hat V_{\mathrm{lin}}(q)$, signed $\hat\sigma_\tau^2$ & $\hat\sigma_\tau$, simple test $T$, full empirical influence-function $\mathrm{SE}_{\mathrm{IF}}$, $T_{\mathrm{IF}}$, and $(1-\alpha)$ CIs (equal or unequal $J_i$). |
| §2.1 (6a) + Composite | `estimate_factorial` | Multi-level factorial/conjoint joint OLS/WLS, AMCE covariance matrix $\widehat{\boldsymbol{\Sigma}}_\tau$, coordinate-wise $\hat V_k(q)$, $\hat V_{\mathrm{sharp},k}(q)$, $T_k$. Supports respondent survey weights (`weight`, `inclusion_prob`/`q` with linear-$w_i$ Hájek $\hat\sigma_{\tau,w,k}^2$), profile-level IPW (`profile_ipw`), stratum-conditional estimation (`stratum`, `stratum_weights` with automatic empirical shares when `None`), and additive/Lin numeric or categorical covariates (`covariates`, `lin`, `categorical_covariates`). |
| §2.1(4b) + Composite | `estimate_stratum_conditional` | Stratum-conditional combined-score estimation for restricted conjoints with strictly prohibited combinations ($\pi(\mathbf{a}) = 0$), supporting automatic empirical shares, respondent survey weights (`weight`, `inclusion_prob`/`q`), and additive/Lin covariates. |
| §2.2 (6b) + Composite | `estimate_forced_choice`, `scale_no_tie_profile_diff` | Forced-choice $K$-profile ($K \ge 2$) cross-task variance $\widehat{\mathbf{V}}_{\mathrm{task}}$, cross-task gap $\mathbf{C}_{\mathrm{cross}}$, respondent-scaled $1/(T_i - 1)$ sharpening, $\hat V_{\mathrm{FC}}(q)$, $\hat V_{\mathrm{FC,sharp}}(q)$, $\widehat{\boldsymbol{\Sigma}}_{\tau,\mathrm{task}}$, and $T_{\mathrm{cross}}$. Supports respondent survey weights (`weight`, `inclusion_prob`/`q`), `profile_ipw`, `stratum`/`stratum_weights`, per-attribute `no_tie_profiles` $m_\ell / (m_\ell - 1)$ scaling (`no_tie_target="amce"\|"profile_diff"`), additive/Lin numeric or categorical covariates, `allow_incomplete_tasks`, and `include_diagnostic_naive=True` (`C_naive_diagnostic`, `V_hc2_naive`, `sigma_tau_sq_naive`, `p_val_naive`). Never uses naive profile-level $C$ as primary. |
| §2.3 (6c) + S3b | `estimate_round_fe`, `estimate_round_by_treatment` | Additive round fixed effects (RFE) and round-by-treatment (RT) estimators removing common round shifts $\lambda_j$ and round-varying effects $\delta_j$. Supports scalar two-arm balanced designs (`RoundEffectsResult`) and multi-attribute factorial / forced-choice (`forced_choice=True`), `task_order`, respondent `weight`/`inclusion_prob`, `profile_ipw`, and `allow_unbalanced=True` (`MultiAttributeRoundEffectsResult`). |
| §2.4 (6d) + Mod | `estimate_covariate_adjusted`, `estimate_respondent_fe` | Additive and Lin-interacted (respondent-centered or survey-weighted respondent-centered) pre-treatment covariates across two-arm, multi-attribute factorial, forced-choice, weighted, and stratified designs (numeric or categorical `mod_<name>` / `sample_stratum`). Respondent within-FE estimator with boundary dropout diagnostics, DF-adjusted gap $C_{\mathrm{FE}}^{\mathrm{adj}}$, exact $J=2$ non-identification guard, and unequal-$J_i$ warning guardrail. |
| §2.5 (6e) | `estimate_cr2` | Exact scalar CR2 cluster variance $\hat V_{\mathrm{CR2}}$, $C_{\mathrm{CR2}}$, respondent-scaled $C_{\mathrm{CR2,sharp}}$, $\hat V_{\mathrm{sharp,CR2}}(q)$, $T_{\mathrm{CR2}}$, and small-$N$ $t_{N-1}$ inference. |
| §2.6 (6f) | `estimate_weighted` | Survey-weighted Hájek/WLS $\hat\tau_w$, linear-weighted $\hat\sigma_{\tau,w}^2$ and $T_w$ (not $w_i^2$), and inclusion-probability-adjusted $\hat V_w(\boldsymbol\pi)$ and $\hat V_{\mathrm{sharp},w}(\boldsymbol\pi)$. |
| §3 (Task 7) + S3a | `diagnose_carryover` | Lag-stratified adjacent ($|t-t'|=1$) vs. non-adjacent ($|t-t'|\ge 2$) first-order interactive carryover test $T_{\mathrm{carry}}$. Supports scalar two-arm balanced designs (`CarryoverResult`) and multi-attribute factorial / forced-choice (`forced_choice=True`), `task_order`, respondent `weight`, `profile_ipw`, and `allow_unbalanced=True` (`MultiAttributeCarryoverResult`). |

## Quick Usage Examples

```python
from clustered_errors import (
    diagnose_carryover,
    estimate_covariate_adjusted,
    estimate_factorial,
    estimate_forced_choice,
    estimate_round_by_treatment,
    estimate_two_arm,
)

# 1. Two-arm repeated-measures experiment at sampled share q = N / M = 0.25
res = estimate_two_arm(df, q=0.25, alpha=0.05)
print(res.tau_hat, res.se_q, res.se_sharp_q)
print(res.sigma_tau_sq_hat, res.ci_sigma_tau_sq, res.p_value_if)

# Evaluate variance/SE/CI at PATE (q=0) and SATE (q=1) without refitting
se_pate = res.se_at(0.0)
se_sate_sharp = res.se_at(1.0, sharp=True)

# 2. Weighted multi-attribute rating conjoint (e.g., worldbank2024_apsr, q = 178 / 4949)
fac = estimate_factorial(
    df_wb,
    attributes=attrs,
    reference_levels=refs,
    weight="weight",
    q=178 / 4949,
)

# 3. Forced-choice K=2 conjoint with weights, IPW/strata, no-tie m_l/(m_l - 1) scaling, and Lin moderators
fc = estimate_forced_choice(
    df_fc,
    attributes=["attr_a", "attr_b"],
    weight="weight",
    profile_ipw="profile_ipw",
    no_tie_profiles=True,          # auto-detects zero-tie attributes and records m_l / (m_l - 1)
    no_tie_target="amce",          # "amce" (default) or "profile_diff"
    covariates=["mod_party"],
    categorical_covariates=["mod_party"],
    lin=True,
    q=0.0,
)

# 4. Multi-attribute forced-choice RT (S3b) and lag-1 carryover diagnostic (S3a)
rt = estimate_round_by_treatment(
    df_fc,
    attributes=["attr_a", "attr_b"],
    forced_choice=True,
    task_order="task_order",
    weight="weight",
    allow_unbalanced=True,
)
carry = diagnose_carryover(
    df_fc,
    attributes=["attr_a", "attr_b"],
    forced_choice=True,
    task_order="task_order",
    weight="weight",
    drop_round1=True,
    allow_unbalanced=True,
)
```

## Input Validation & Degenerate Preconditions
- Raises `ValueError` on missing/`NaN`/`inf` values in required columns, duplicate `(respondent, round)` or `(respondent, task, profile)` keys, non-binary `{0, 1}` treatment in two-arm mode, non-constant within-respondent survey weights or Lin covariates, invalid `q`/`inclusion_prob` outside `[0, 1]`, `alpha` outside `(0, 1)`, or incomplete tasks in forced-choice mode unless `allow_incomplete_tasks=True`.
- Returns `NaN` with structured flags in `result.warnings` (never divides by zero or emits `±inf`) when non-degeneracy preconditions fail: $\mathcal{E}_1$ (`"degeneracy_E1"`), $\mathcal{E}_2$ (`"degeneracy_E2"`), $P_S = 0$ (`"no_repeated_rounds"`), $P_T = 0$ (`"no_repeated_tasks"`), $N < 2$ (`"insufficient_respondents"`), zero SE (`"zero_se"`), singular designs (`"singular_design"`, `"singular_round_design"`), leverage 1 (`"leverage_one"`), CR2 singular cluster (`"cr2_singular_cluster"`), or Respondent FE at $J = 2$ (`status="not_identified_at_J_equals_2"`).

## Verification & Integration Status
- **A3 numeric truth-table integration tests:** Implemented in `pkg/tests/test_a3_benchmark_integration.py`, verifying `clustered_errors` against A3's published CSV truth tables in `sim/results/` (`ledger_repro.csv`, `validation_grid.csv`, `validation_corr_if.csv`, `benchmarks_ccv_boot.csv`, `conjoint_grid.csv`, and `stress_tests.csv`) under strict A6 isolation (AST-verified zero imports of `sim` or `redteam`).
- **Pre-registered composite routes (P2-MAJOR-1):** Implemented and verified in `pkg/tests/test_composite_routes.py` for every composite route triggered by `data/registry.csv` and `audit/analysis_plan.md` (weighted/IPW/stratified/no-tie forced choice, weighted/stratified factorial, additive/Lin numeric and categorical covariates, multi-attribute & forced-choice RFE/RT, and lag-1 carryover).
- **Frozen CC0 1.0 A4 worked example:** Implemented in `pkg/examples/worked_example_worldbank2024.py` (read-only on `data/worldbank2024_apsr/harmonized.parquet`, Heinzel, Weaver & Jorgensen 2024, *APSR*, CC0 1.0), reproducing all 8 published Table A17 WLS AMCEs within `< 1e-4` and demonstrating weighted PATE/documented-$q$/SATE C2–C3 SEs, C4 heterogeneity, cross-task anchoring, Lin moderator decomposition, RFE/RT, and lag-1 carryover.
- **A7 cross-verification:** Ready for A7's independent implementation parity check to $\ge 10$ decimal places ($10^{-10}$) on shared test fixtures.
