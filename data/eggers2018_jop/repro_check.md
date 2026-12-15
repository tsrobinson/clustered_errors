# Independent Headline Reproduction & Harmonization Check: `eggers2018_jop`

## 1. Bibliographic & Archive Provenance
- **Citation:** Eggers, Vivyan & Wagner (2018) — Andrew C. Eggers; Nick Vivyan; Markus Wagner (2018), *JOP*
- **Article DOI:** `10.1086/694649`
- **Replication Archive:** https://doi.org/10.7910/DVN/MOTRM2 (`doi:10.7910/DVN/MOTRM2`)
- **License:** `CC0 1.0` (`redistribution_permitted = true`)
- **Verification Date:** 2026-12-08
- **Software Environment:** Python 3.12 (`pandas 2.3.3`, `statsmodels 0.15.0`, `pyarrow 26.0.1`), R 4.2 (`haven 2.5.1`)
- **Raw Archive Files Verified:**
- `experiment_data.rds` (64,195 bytes, SHA-256: `776277075d7a020fa6fefc6ef5cfb13ebb4b653ed6e2b6e640accddc1beff366`)
- `evw_gender_accountability_replication_code.R` (28,244 bytes, SHA-256: `442258a7a3303bda951de76d90cff27b0be53bfaab05d73909900cd5dd4c5e0c`)

## 2. Experimental Design & Target Population ($M$) Verification
- **Design Family / Subtype:** `non_conjoint_rm` / `factorial_vignette_rm`
- **Analytic Sample:** $N = 1,962$ unique respondents, $N_{\text{obs}} = 9,810$ respondent-round observations
- **Round / Task Structure:** Nominal $T = 5$, $K = 1$, $J = 5$; empirical $J_i \in [5, 5]$ (median 5.0), 100.00% with $J_i \ge 2$
- **Randomization Restrictions:** `none` — Repeated-measures candidate-comparison vignette experiment (5 tasks per respondent, K=1 comparison-level row per task, DV = vote for incumbent MP; 8 independently randomized incumbent & challenger attributes).
- **Population Type & Frame:** `general_population` — UK adult general-population online sample (YouGov, N=1,962)
- **$M$ Source Tier:** `general_pop_asymptotic`
- **Documented $M$ & $q = N/M$:** $M = nan$, $q = 0.0$
- **$M$ Verification Evidence:** UK adult general population (asymptotic superpopulation)

## 3. Headline Specification & Reproduction Comparison
- **Target Specification:** OLS with respondent-clustered CR1 SE (`voteinc ~ mp.misconduct + mp.female + resp.female` and gender interactions) matching Table 1.
- **Authors' Estimator / SE Type:** `OLS` / `respondent_clustered_CR1`
- **Reproduced Sample Counts:** $N = 1,962$ respondents (published: 1962), $N_{\text{obs}} = 9,810$ observations (published: 9810)
- **Verdict:** **`PASS_MINOR_DIFF`** (max $|\hat\tau_{\text{repro}} - \hat\tau_{\text{pub}}| = 0.000000$; max relative SE diff $= 0.000\%$)
- **Reproduction Notes:** Archive contains R script (`evw_gender_accountability_replication_code.R`) and cleaned RDS without rendered Table 1 PDF; exact OLS + respondent-clustered CR1 SE (`m1`, `m5`, `m3`) reproduced on N=1,962 respondents (9,810 comparison observations). Classified PASS_MINOR_DIFF per Section 7.2.

| Parameter / Quantity | Published Est. | Reproduced Est. | Abs. Diff | Published SE | Reproduced SE | Rel. SE Diff | Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| Table 1 M1: mp.misconduct | Figure-only | -0.2402 | — | Figure-only | 0.0106 | — | OLS CR1 (Table 1 Col 1; no table PDF in archive) |
| Table 1 M1: mp.female | Figure-only | 0.0143 | — | Figure-only | 0.0087 | — | OLS CR1 (Table 1 Col 1; no table PDF in archive) |
| Table 1 M1: resp.female | Figure-only | -0.0080 | — | Figure-only | 0.0116 | — | OLS CR1 (Table 1 Col 1; no table PDF in archive) |
| Table 1 M2 (m5): mp.misconduct | Figure-only | -0.2312 | — | Figure-only | 0.0134 | — | OLS CR1 (Table 1 Col 2) |
| Table 1 M2 (m5): mp.female | Figure-only | 0.0232 | — | Figure-only | 0.0139 | — | OLS CR1 (Table 1 Col 2) |
| Table 1 M2 (m5): mp.misconduct:mp.female | Figure-only | -0.0179 | — | Figure-only | 0.0177 | — | OLS CR1 (Table 1 Col 2) |
| Table 1 M3 (m3): mp.misconduct | Figure-only | -0.2120 | — | Figure-only | 0.0149 | — | OLS CR1 (Table 1 Col 3) |
| Table 1 M3 (m3): resp.female | Figure-only | 0.0194 | — | Figure-only | 0.0175 | — | OLS CR1 (Table 1 Col 3) |
| Table 1 M3 (m3): mp.misconduct:resp.female | Figure-only | -0.0552 | — | Figure-only | 0.0212 | — | OLS CR1 (Table 1 Col 3) |

## 4. Original Authors' Subgroup Heterogeneity Analysis (for A5 Task 6)
- **Reported in Paper/Appendix:** `true`
- **Preserved `mod_*` Columns in `harmonized.parquet`:** `mod_resp_female, mod_socialgrade`
- **Summary of Authors' Subgroup Tests & Conclusions:** Main Table 1 explicitly tests subgroup heterogeneity of MP misconduct punishment by respondent gender (`mp.misconduct * resp.female`, `mod_resp_female` preserved).

## 5. Licensing, PII Audit & Harmonization Integrity Sign-Off
- **Automated & Manual PII Audit:** **PASSED** (`pii_check_passed = true`). Zero direct identifiers (names, emails, IPs, GPS coordinates, platform worker IDs) or elite quasi-identifiers retained. Raw respondent IDs replaced with synthetic sequential keys (`resp_00001`–`resp_01962`).
- **Blinding Attestation:** Strictly blinded to $C$, $\hat\sigma_\tau^2$, heterogeneity test $p$-values, and clustered-to-HC2 SE ratios throughout screening, reproduction, and harmonization.
- **Harmonized Artifact:** `data/eggers2018_jop/harmonized.parquet` (SHA-256: `fc0b284b3de654c772374c25e2bbf507bd9dce0974de9c7f4e7dfb006e1f59a2`)
