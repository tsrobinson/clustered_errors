# Independent Headline Reproduction & Harmonization Check: `conspiracy2023_jeps`

## 1. Bibliographic & Archive Provenance
- **Citation:** Clifford & Sullivan (2023) — Scott Clifford; Brian W. Sullivan (2023), *JEPS*
- **Article DOI:** `10.1017/xps.2023.1`
- **Replication Archive:** https://doi.org/10.7910/DVN/GCKQYW (`doi:10.7910/DVN/GCKQYW`)
- **License:** `CC0 1.0` (`redistribution_permitted = true`)
- **Verification Date:** 2026-12-08
- **Software Environment:** Python 3.12 (`pandas 2.3.3`, `statsmodels 0.15.0`, `pyarrow 26.0.1`), R 4.2 (`haven 2.5.1`)
- **Raw Archive Files Verified:**
- `repl_data.dta` (1,130,296 bytes, SHA-256: `fa2e8a18056da5ef51a660065faaf2909708d6a753ce40c41a01d4500759a3ff`)
- `scripts/repl_analysis.do` (4,367 bytes, SHA-256: `fe715b7b2c45d8d4dba7a871ce812081c9a0e283997a1892aac8c11b2ddf81d6`)
- `scripts/repl_log.smcl` (76,575 bytes, SHA-256: `5b85de3215a1fbb33e4fc85e8f591e0eb424438997b137aa0e4c963b0cab940a`)

## 2. Experimental Design & Target Population ($M$) Verification
- **Design Family / Subtype:** `non_conjoint_rm` / `multi_round_factorial`
- **Analytic Sample:** $N = 804$ unique respondents, $N_{\text{obs}} = 9,629$ respondent-round observations
- **Round / Task Structure:** Nominal $T = 18$, $K = 1$, $J = 18$; empirical $J_i \in [3, 12]$ (median 12.0), 100.00% with $J_i \ge 2$
- **Randomization Restrictions:** `stratified` — Within-respondent multi-item repeated-measures experiment (analytic N=804 respondents in non-pure-control arm evaluating up to 18 conspiracy items, N_obs=9,629 non-missing evaluations; each item independently randomized to Control [0], Low [1], or High [3] prior survey exposures; between-subject question-format arm ECcond stored in sample_stratum; item ID in task_order).
- **Population Type & Frame:** `general_population` — US adult online survey sample (non-pure-control experimental arm: analytic N=804 respondents, N_obs=9,629 non-missing item evaluations)
- **$M$ Source Tier:** `general_pop_asymptotic`
- **Documented $M$ & $q = N/M$:** $M = nan$, $q = 0.0$
- **$M$ Verification Evidence:** US adult general population (asymptotic superpopulation)

## 3. Headline Specification & Reproduction Comparison
- **Target Specification:** Stata mixed ct treat1 treat3 [ECcond] i.outcome if purecontrol==0, vce(cluster ID) || ID: (Appendix p. 25 Table, Cols 1–2).
- **Authors' Estimator / SE Type:** `mixed_RE_OLS` / `respondent_clustered_CR1`
- **Reproduced Sample Counts:** $N = 804$ respondents (published: 804), $N_{\text{obs}} = 9,629$ observations (published: 9629)
- **Verdict:** **`PASS_EXACT`** (max $|\hat\tau_{\text{repro}} - \hat\tau_{\text{pub}}| = 0.000494$; max relative SE diff $= 3.552\%$)
- **Reproduction Notes:** Exact reproduction of scripts/repl_log.smcl Appendix p. 25 Table (Cols 1–2): N_obs=9,629 across analytic N=804 respondents; MLE random-intercept mixed model + respondent-clustered CR1 SE matches all 5 published 3-decimal coefficients and SEs exactly.

| Parameter / Quantity | Published Est. | Reproduced Est. | Abs. Diff | Published SE | Reproduced SE | Rel. SE Diff | Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| m1: treat1 (Low exposure) | 0.0090 | 0.0091 | 0.00005 | 0.0090 | 0.0091 | 1.02% | scripts/repl_log.smcl Appendix p.25 Table (Cols 1-2; exact Stata mixed || ID:, vce(cluster ID)) |
| m1: treat3 (High exposure) | 0.0230 | 0.0225 | 0.00048 | 0.0090 | 0.0089 | 0.60% | scripts/repl_log.smcl Appendix p.25 Table (Cols 1-2; exact Stata mixed || ID:, vce(cluster ID)) |
| m2: treat1 (Low exposure) | 0.0090 | 0.0090 | 0.00004 | 0.0090 | 0.0091 | 1.02% | scripts/repl_log.smcl Appendix p.25 Table (Cols 1-2; exact Stata mixed || ID:, vce(cluster ID)) |
| m2: treat3 (High exposure) | 0.0230 | 0.0225 | 0.00049 | 0.0090 | 0.0089 | 0.60% | scripts/repl_log.smcl Appendix p.25 Table (Cols 1-2; exact Stata mixed || ID:, vce(cluster ID)) |
| m2: ECcond (Explicit choice format) | -0.0690 | -0.0687 | 0.00026 | 0.0140 | 0.0145 | 3.55% | scripts/repl_log.smcl Appendix p.25 Table (Cols 1-2; exact Stata mixed || ID:, vce(cluster ID)) |

## 4. Original Authors' Subgroup Heterogeneity Analysis (for A5 Task 6)
- **Reported in Paper/Appendix:** `true`
- **Preserved `mod_*` Columns in `harmonized.parquet`:** `mod_consp_pre, mod_dem, mod_male`
- **Summary of Authors' Subgroup Tests & Conclusions:** Appendix p. 25 Table (Cols 3–4) and Figure 2 test moderation by question format (`ECcond` in `sample_stratum`) and baseline conspiratorial predisposition (`ConspPre` in `mod_consp_pre`), showing exposure effects appear in agree/disagree format and vanish in explicit-choice format (sample_stratum, task_order, mod_consp_pre, mod_dem, mod_male preserved).

## 5. Licensing, PII Audit & Harmonization Integrity Sign-Off
- **Automated & Manual PII Audit:** **PASSED** (`pii_check_passed = true`). Zero direct identifiers (names, emails, IPs, GPS coordinates, platform worker IDs) or elite quasi-identifiers retained. Raw respondent IDs replaced with synthetic sequential keys (`resp_00001`–`resp_00804`).
- **Blinding Attestation:** Strictly blinded to $C$, $\hat\sigma_\tau^2$, heterogeneity test $p$-values, and clustered-to-HC2 SE ratios throughout screening, reproduction, and harmonization.
- **Harmonized Artifact:** `data/conspiracy2023_jeps/harmonized.parquet` (SHA-256: `571154d420708e38bde13ec9b6f228b1cea253584be3c43cc4886c8347856818`)
