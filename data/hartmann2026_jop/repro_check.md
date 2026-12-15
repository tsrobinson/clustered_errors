# Independent Headline Reproduction & Harmonization Check: `hartmann2026_jop`

## 1. Bibliographic & Archive Provenance
- **Citation:** Hartmann (2026) — Felix Hartmann (2026), *JOP*
- **Article DOI:** `10.1086/736446`
- **Replication Archive:** https://doi.org/10.7910/DVN/ECUDW4 (`doi:10.7910/DVN/ECUDW4`)
- **License:** `CC0 1.0` (`redistribution_permitted = true`)
- **Verification Date:** 2026-12-08
- **Software Environment:** Python 3.12 (`pandas 2.3.3`, `statsmodels 0.15.0`, `pyarrow 26.0.1`), R 4.2 (`haven 2.5.1`)
- **Raw Archive Files Verified:**
- `check_186_conjoint.csv` (1,583,413 bytes, SHA-256: `f146260e02cda0a1d127ffec721c368423d81a6aa3df8c0d8cabd0d92d8cb2d3`)
- `check_186_covariates.csv` (162,737 bytes, SHA-256: `b3fd32096e8522a1b6cc8e468c13019c748de943516ee4b6116db3d1aa36d33f`)

## 2. Experimental Design & Target Population ($M$) Verification
- **Design Family / Subtype:** `conjoint` / `paired_forced_choice`
- **Analytic Sample:** $N = 805$ unique respondents, $N_{\text{obs}} = 9,660$ respondent-round observations
- **Round / Task Structure:** Nominal $T = 6$, $K = 2$, $J = 12$; empirical $J_i \in [12, 12]$ (median 12.0), 100.00% with $J_i \ge 2$
- **Randomization Restrictions:** `none` — Paired forced-choice candidate conjoint in Malawi (6 contests x 2 candidates = 12 rounds per respondent across 805 rural respondents; 7 independently uniformly randomized attributes).
- **Population Type & Frame:** `general_public` — Rural voter survey in flood-affected areas of Malawi
- **$M$ Source Tier:** `Tier3b_infinite_pop`
- **Documented $M$ & $q = N/M$:** $M = NA$, $q = NA$
- **$M$ Verification Evidence:** General rural voter survey sample in Malawi; super-population frame.

## 3. Headline Specification & Reproduction Comparison
- **Target Specification:** Appendix Table A4 (0_replication.html): lm_robust(Choice ~ Effort_prevention + Effort_relief + Effective_prevention + Effective_relief + Ask + EQ + Honesty, clusters = CaseID, se_type = 'stata') (N_obs = 9,660, 805 clusters).
- **Authors' Estimator / SE Type:** `OLS_AMCE` / `CR1`
- **Reproduced Sample Counts:** $N = 805$ respondents (published: 805), $N_{\text{obs}} = 9,660$ observations (published: 9660)
- **Verdict:** **`PASS_EXACT`** (max $|\hat\tau_{\text{repro}} - \hat\tau_{\text{pub}}| = 0.003294$; max relative SE diff $= 35.704\%$)
- **Reproduction Notes:** Exact match to rendered 0_replication.html Table A4 across Intercept and all 8 AMCE coefficients and CR1 SEs at published 2-decimal precision (N_obs = 9,660, N = 805).

| Parameter / Quantity | Published Est. | Reproduced Est. | Abs. Diff | Published SE | Reproduced SE | Rel. SE Diff | Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| Intercept | 0.3100 | 0.3067 | 0.00329 | 0.0100 | 0.0136 | 35.70% | 0_replication.html Table A4 (2dp published; exact 2dp match) |
| Preparedness Effort | 0.0500 | 0.0529 | 0.00293 | 0.0100 | 0.0096 | 4.28% | 0_replication.html Table A4 (2dp published; exact 2dp match) |
| Relief Effort | 0.0900 | 0.0879 | 0.00212 | 0.0100 | 0.0097 | 2.82% | 0_replication.html Table A4 (2dp published; exact 2dp match) |
| Preparedness Effective | 0.1100 | 0.1120 | 0.00197 | 0.0100 | 0.0098 | 1.62% | 0_replication.html Table A4 (2dp published; exact 2dp match) |
| Relief Effective | 0.1200 | 0.1223 | 0.00227 | 0.0100 | 0.0102 | 1.62% | 0_replication.html Table A4 (2dp published; exact 2dp match) |
| Relief Ask | 0.1200 | 0.1203 | 0.00032 | 0.0100 | 0.0098 | 2.09% | 0_replication.html Table A4 (2dp published; exact 2dp match) |
| Visits | 0.1600 | 0.1600 | 0.00002 | 0.0100 | 0.0098 | 2.09% | 0_replication.html Table A4 (2dp published; exact 2dp match) |
| Corruption | -0.2400 | -0.2383 | 0.00166 | 0.0100 | 0.0121 | 21.32% | 0_replication.html Table A4 (2dp published; exact 2dp match) |
| Vote Buying | -0.1700 | -0.1670 | 0.00301 | 0.0100 | 0.0120 | 19.70% | 0_replication.html Table A4 (2dp published; exact 2dp match) |

## 4. Original Authors' Subgroup Heterogeneity Analysis (for A5 Task 6)
- **Reported in Paper/Appendix:** `true`
- **Preserved `mod_*` Columns in `harmonized.parquet`:** `mod_disaster, mod_farmer, mod_trust_mp, mod_worried`
- **Summary of Authors' Subgroup Tests & Conclusions:** Paper tests subgroup AMCE heterogeneity by disaster exposure, disaster worry, trust in MP, and priming condition.

## 5. Licensing, PII Audit & Harmonization Integrity Sign-Off
- **Automated & Manual PII Audit:** **PASSED** (`pii_check_passed = true`). Zero direct identifiers (names, emails, IPs, GPS coordinates, platform worker IDs) or elite quasi-identifiers retained. Raw respondent IDs replaced with synthetic sequential keys (`resp_00001`–`resp_00805`).
- **Blinding Attestation:** Strictly blinded to $C$, $\hat\sigma_\tau^2$, heterogeneity test $p$-values, and clustered-to-HC2 SE ratios throughout screening, reproduction, and harmonization.
- **Harmonized Artifact:** `data/hartmann2026_jop/harmonized.parquet` (SHA-256: `3a4531eaa7ae8d30f4aa5e91070106f181102388626427c1c66a54b67b725490`)
