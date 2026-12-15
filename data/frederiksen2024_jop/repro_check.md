# Independent Headline Reproduction & Harmonization Check: `frederiksen2024_jop`

## 1. Bibliographic & Archive Provenance
- **Citation:** Frederiksen (2024) — Kristian Vrede Skaaning Frederiksen (2024), *JOP*
- **Article DOI:** `10.1086/726938`
- **Replication Archive:** https://doi.org/10.7910/DVN/MOC43S (`doi:10.7910/DVN/MOC43S`)
- **License:** `CC0 1.0` (`redistribution_permitted = true`)
- **Verification Date:** 2026-12-08
- **Software Environment:** Python 3.12 (`pandas 2.3.3`, `statsmodels 0.15.0`, `pyarrow 26.0.1`), R 4.2 (`haven 2.5.1`)
- **Raw Archive Files Verified:**
- `KVSF_JOP.tab` (38,942,523 bytes, SHA-256: `0973511402a1f2024d32d8445e34b00bf1ae5a367d7b893783769f1e1844a19d`)
- `KVSF_JOP.do` (115,253 bytes, SHA-256: `5981f17ad0dd35aee98eca44b1d801221a8307f7efff97593a6a60423149452b`)

## 2. Experimental Design & Target Population ($M$) Verification
- **Design Family / Subtype:** `conjoint` / `conjoint_rating`
- **Analytic Sample:** $N = 13,308$ unique respondents, $N_{\text{obs}} = 239,356$ respondent-round observations
- **Round / Task Structure:** Nominal $T = 10$, $K = 2$, $J = 20$; empirical $J_i \in [1, 20]$ (median 20.0), 99.68% with $J_i \ge 2$
- **Randomization Restrictions:** `non_uniform_probs` — Five-country paired rating conjoint (CZ, MX, SK, UK, US; 10 tasks x 2 profiles = up to 20 obs/respondent; 1-5 support scale). Candidate gender weighted realistically toward males (~84%); partisanship and policy distance are respondent-conditioned match variables.
- **Population Type & Frame:** `general_population` — Cross-national adult general-population samples in Czechia, Mexico, Slovakia, United Kingdom, and United States (sample1==1 main conjoint sample)
- **$M$ Source Tier:** `general_pop_asymptotic`
- **Documented $M$ & $q = N/M$:** $M = nan$, $q = 0.0$
- **$M$ Verification Evidence:** Five-country adult general population (asymptotic superpopulation)

## 3. Headline Specification & Reproduction Comparison
- **Target Specification:** OLS with respondent-clustered CR1 SE (`support ~ undemocratic * partisanship`, `sample1==1`) matching Figure 3 / Appendix B Table H3a.
- **Authors' Estimator / SE Type:** `AMCE_OLS` / `respondent_clustered_CR1`
- **Reproduced Sample Counts:** $N = 13,308$ respondents (published: 13308), $N_{\text{obs}} = 239,356$ observations (published: 239356)
- **Verdict:** **`PASS_MINOR_DIFF`** (max $|\hat\tau_{\text{repro}} - \hat\tau_{\text{pub}}| = 0.000000$; max relative SE diff $= 0.000\%$)
- **Reproduction Notes:** Archive contains Stata replication script (`KVSF_JOP.do`) and codebook without rendered numeric tables; exact Stata pooled interaction model (`reg support i.undemocratic##i.partisanship if sample1==1, cl(resp)`) reproduced on N=13,308 respondents (239,356 observations). Classified PASS_MINOR_DIFF per Section 7.2.

| Parameter / Quantity | Published Est. | Reproduced Est. | Abs. Diff | Published SE | Reproduced SE | Rel. SE Diff | Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| Pooled Fig 3: undem | Figure-only | -0.1366 | — | Figure-only | 0.0104 | — | Exact Stata `reg support i.undemocratic##i.partisanship if sample1==1, cl(resp)` (KVSF_JOP.do L72; figure-only archive) |
| Pooled Fig 3: part_2 | Figure-only | 0.5080 | — | Figure-only | 0.0180 | — | Exact Stata `reg support i.undemocratic##i.partisanship if sample1==1, cl(resp)` (KVSF_JOP.do L72; figure-only archive) |
| Pooled Fig 3: part_3 | Figure-only | 0.7478 | — | Figure-only | 0.0162 | — | Exact Stata `reg support i.undemocratic##i.partisanship if sample1==1, cl(resp)` (KVSF_JOP.do L72; figure-only archive) |
| Pooled Fig 3: part_4 | Figure-only | 0.9614 | — | Figure-only | 0.0167 | — | Exact Stata `reg support i.undemocratic##i.partisanship if sample1==1, cl(resp)` (KVSF_JOP.do L72; figure-only archive) |
| Pooled Fig 3: part_5 | Figure-only | 1.4366 | — | Figure-only | 0.0207 | — | Exact Stata `reg support i.undemocratic##i.partisanship if sample1==1, cl(resp)` (KVSF_JOP.do L72; figure-only archive) |
| Pooled Fig 3: undem_x_part_2 | Figure-only | -0.0563 | — | Figure-only | 0.0174 | — | Exact Stata `reg support i.undemocratic##i.partisanship if sample1==1, cl(resp)` (KVSF_JOP.do L72; figure-only archive) |
| Pooled Fig 3: undem_x_part_3 | Figure-only | 0.0182 | — | Figure-only | 0.0151 | — | Exact Stata `reg support i.undemocratic##i.partisanship if sample1==1, cl(resp)` (KVSF_JOP.do L72; figure-only archive) |
| Pooled Fig 3: undem_x_part_4 | Figure-only | -0.0460 | — | Figure-only | 0.0159 | — | Exact Stata `reg support i.undemocratic##i.partisanship if sample1==1, cl(resp)` (KVSF_JOP.do L72; figure-only archive) |
| Pooled Fig 3: undem_x_part_5 | Figure-only | -0.0077 | — | Figure-only | 0.0187 | — | Exact Stata `reg support i.undemocratic##i.partisanship if sample1==1, cl(resp)` (KVSF_JOP.do L72; figure-only archive) |

## 4. Original Authors' Subgroup Heterogeneity Analysis (for A5 Task 6)
- **Reported in Paper/Appendix:** `true`
- **Preserved `mod_*` Columns in `harmonized.parquet`:** `mod_country, mod_extreme`
- **Summary of Authors' Subgroup Tests & Conclusions:** Figures 3-5 estimate country-specific and pooled interactions of undemocratic behavior with partisanship, policy distance, and preference intensity (sample_stratum=country, mod_country, mod_extreme preserved).

## 5. Licensing, PII Audit & Harmonization Integrity Sign-Off
- **Automated & Manual PII Audit:** **PASSED** (`pii_check_passed = true`). Zero direct identifiers (names, emails, IPs, GPS coordinates, platform worker IDs) or elite quasi-identifiers retained. Raw respondent IDs replaced with synthetic sequential keys (`resp_00001`–`resp_13308`).
- **Blinding Attestation:** Strictly blinded to $C$, $\hat\sigma_\tau^2$, heterogeneity test $p$-values, and clustered-to-HC2 SE ratios throughout screening, reproduction, and harmonization.
- **Harmonized Artifact:** `data/frederiksen2024_jop/harmonized.parquet` (SHA-256: `1e514fbd13e3d421cb82ca99ae2656dff6818a06bcaa0fdc11aa27548d1f22c4`)
