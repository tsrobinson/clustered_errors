# Independent Headline Reproduction & Harmonization Check: `reptrap2026_apsr`

## 1. Bibliographic & Archive Provenance
- **Citation:** Allie (2026) — Feyaad Allie (2026), *APSR*
- **Article DOI:** `10.1017/s0003055426101774`
- **Replication Archive:** https://doi.org/10.7910/DVN/4UR5DY (`doi:10.7910/DVN/4UR5DY`)
- **License:** `CC0 1.0` (`redistribution_permitted = true`)
- **Verification Date:** 2026-12-07
- **Software Environment:** Python 3.12 (`pandas 2.3.3`, `statsmodels 0.15.0`, `pyarrow 26.0.1`), R 4.2 (`haven 2.5.1`)
- **Raw Archive Files Verified:**
- `survey-experiment-data.csv` (405,884 bytes, SHA-256: `d366f4d7625acbad57fa7c9f92a3db7d087496264cb46f20ec89ab510e5915e7`)
- `scripts/10-appendix-survey-experiment.R` (10,067 bytes, SHA-256: `eb386d838bc791113de2c39d095cfc17837c514d043f933aac1fe6fec8099a35`)
- `scripts/survey-experiment.tex` (1,503 bytes, SHA-256: `2ca1c6b532ea39e7b1ed0f42df9361aeafe61ac251ac94e3cfc083ecff415d65`)

## 2. Experimental Design & Target Population ($M$) Verification
- **Design Family / Subtype:** `non_conjoint_rm` / `multi_round_factorial`
- **Analytic Sample:** $N = 2,307$ unique respondents, $N_{\text{obs}} = 4,550$ respondent-round observations
- **Round / Task Structure:** Nominal $T = 2$, $K = 1$, $J = 2$; empirical $J_i \in [1, 2]$ (median 2.0), 97.23% with $J_i \ge 2$
- **Randomization Restrictions:** `none` — 2x3 factorial repeated vignette (candidate religion x constituency service target), independently randomized across 2 vignette rounds per respondent.
- **Population Type & Frame:** `general_population` — Voter survey experiment in Bihar and Uttar Pradesh, India (Muslim respondent analytic sample in headline Table H.1 Col 1 / Figure 6)
- **$M$ Source Tier:** `general_pop_asymptotic`
- **Documented $M$ & $q = N/M$:** $M = nan$, $q = 0.0$
- **$M$ Verification Evidence:** General voter population in Bihar and Uttar Pradesh, India (asymptotic superpopulation)

## 3. Headline Specification & Reproduction Comparison
- **Target Specification:** R lfe::felm(votethird ~ factor(treatment) | 0 | 0 | respondent_id) on Muslim sample (Table H.1 Col 1, N_obs=4,550) and votebjp on Hindu sample (Col 3, N_obs=4,611).
- **Authors' Estimator / SE Type:** `OLS_LPM` / `respondent_clustered_CR1`
- **Reproduced Sample Counts:** $N = 2,307$ respondents (published: 2307), $N_{\text{obs}} = 4,550$ observations (published: 4550)
- **Verdict:** **`PASS_EXACT`** (max $|\hat\tau_{\text{repro}} - \hat\tau_{\text{pub}}| = 0.004609$; max relative SE diff $= 27.910\%$)
- **Reproduction Notes:** Independent Python/R reproduction matches published headline estimates within Section 7.2 tolerances.

| Parameter / Quantity | Published Est. | Reproduced Est. | Abs. Diff | Published SE | Reproduced SE | Rel. SE Diff | Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| Col 1 (Muslim): Hindu Helped Caste | 0.0400 | 0.0404 | 0.00040 | 0.0200 | 0.0190 | 4.99% | Table H.1 survey-experiment.tex (2 dec) |
| Col 1 (Muslim): Hindu Helped Religion | 0.0200 | 0.0229 | 0.00291 | 0.0200 | 0.0181 | 9.60% | Table H.1 survey-experiment.tex (2 dec) |
| Col 1 (Muslim): Muslim Helped All | 0.0500 | 0.0537 | 0.00373 | 0.0200 | 0.0191 | 4.68% | Table H.1 survey-experiment.tex (2 dec) |
| Col 1 (Muslim): Muslim Helped Caste | 0.0500 | 0.0546 | 0.00461 | 0.0200 | 0.0185 | 7.37% | Table H.1 survey-experiment.tex (2 dec) |
| Col 1 (Muslim): Muslim Helped Religion | 0.0200 | 0.0222 | 0.00216 | 0.0200 | 0.0182 | 8.86% | Table H.1 survey-experiment.tex (2 dec) |
| Col 1 (Muslim): Constant | 0.1300 | 0.1307 | 0.00072 | 0.0100 | 0.0128 | 27.91% | Table H.1 survey-experiment.tex (2 dec) |
| Col 3 (Hindu): Muslim Helped All | -0.0600 | -0.0641 | 0.00409 | 0.0200 | 0.0246 | 23.04% | Table H.1 survey-experiment.tex (2 dec) |
| Col 3 (Hindu): Muslim Helped Religion | 0.0400 | 0.0435 | 0.00346 | 0.0200 | 0.0221 | 10.72% | Table H.1 survey-experiment.tex (2 dec) |
| Col 3 (Hindu): Constant | 0.7400 | 0.7399 | 0.00013 | 0.0200 | 0.0172 | 13.84% | Table H.1 survey-experiment.tex (2 dec) |

## 4. Original Authors' Subgroup Heterogeneity Analysis (for A5 Task 6)
- **Reported in Paper/Appendix:** `true`
- **Preserved `mod_*` Columns in `harmonized.parquet`:** `none`
- **Summary of Authors' Subgroup Tests & Conclusions:** Figures 6–7 & Table H.1 stratify analyses separately for Muslim respondents (voting for same-jati Muslim candidate, Cols 1–2) and Hindu respondents (voting for BJP candidate, Cols 3–4), plus state-level checks (sample_stratum = state preserved).

## 5. Licensing, PII Audit & Harmonization Integrity Sign-Off
- **Automated & Manual PII Audit:** **PASSED** (`pii_check_passed = true`). Zero direct identifiers (names, emails, IPs, GPS coordinates, platform worker IDs) or elite quasi-identifiers retained. Raw respondent IDs replaced with synthetic sequential keys (`resp_00001`–`resp_02307`).
- **Blinding Attestation:** Strictly blinded to $C$, $\hat\sigma_\tau^2$, heterogeneity test $p$-values, and clustered-to-HC2 SE ratios throughout screening, reproduction, and harmonization.
- **Harmonized Artifact:** `data/reptrap2026_apsr/harmonized.parquet` (SHA-256: `b4fa8f7c5906c14f72d1c2cffbf091ede71b662c18cc5a616121ab9642696418`)
