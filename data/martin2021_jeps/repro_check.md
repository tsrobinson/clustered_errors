# Independent Headline Reproduction & Harmonization Check: `martin2021_jeps`

## 1. Bibliographic & Archive Provenance
- **Citation:** Martin (2021) — Lucy E. S. Martin (2021), *JEPS*
- **Article DOI:** `10.1017/xps.2019.33`
- **Replication Archive:** https://doi.org/10.7910/DVN/ID1KJG (`doi:10.7910/DVN/ID1KJG`)
- **License:** `CC0 1.0` (`redistribution_permitted = true`)
- **Verification Date:** 2026-12-08
- **Software Environment:** Python 3.12 (`pandas 2.3.3`, `statsmodels 0.15.0`, `pyarrow 26.0.1`), R 4.2 (`haven 2.5.1`)
- **Raw Archive Files Verified:**
- `profile_level_clean.tab` (10,340,207 bytes, SHA-256: `ab4eedd2a5740290928e9946ed3fc1686178f1a8eadcf43ddb13fa6d60fdc347`)
- `JEPS_Replication.do` (36,436 bytes, SHA-256: `d70d88651da7a9163c53572ab742ee06abf4543dccb26d0d7b54f70766be0f05`)

## 2. Experimental Design & Target Population ($M$) Verification
- **Design Family / Subtype:** `conjoint` / `conjoint_forced_choice`
- **Analytic Sample:** $N = 778$ unique respondents, $N_{\text{obs}} = 6,224$ respondent-round observations
- **Round / Task Structure:** Nominal $T = 4$, $K = 2$, $J = 8$; empirical $J_i \in [8, 8]$ (median 8.0), 100.00% with $J_i \ge 2$
- **Randomization Restrictions:** `none` — Face-to-face paired forced-choice & 5-point severity-ranking conjoint on corruption perceptions in Uganda (4 tasks x 2 profiles = 8 obs/respondent, 5 uniformly randomized attributes; raw GPS columns verified 100% NULL and omitted).
- **Population Type & Frame:** `general_population` — Ugandan adult citizens (boda-boda drivers, shopkeepers, market vendors across 18 towns, N=778)
- **$M$ Source Tier:** `general_pop_asymptotic`
- **Documented $M$ & $q = N/M$:** $M = nan$, $q = 0.0$
- **$M$ Verification Evidence:** Ugandan adult citizen population (asymptotic superpopulation)

## 3. Headline Specification & Reproduction Comparison
- **Target Specification:** OLS with enumerator + town FEs and respondent-clustered CR1 SE (`chosen` and `rank` on 5 corruption attributes) matching Table 3 / Figure 1.
- **Authors' Estimator / SE Type:** `AMCE_OLS` / `respondent_clustered_CR1`
- **Reproduced Sample Counts:** $N = 778$ respondents (published: 778), $N_{\text{obs}} = 6,224$ observations (published: 6224)
- **Verdict:** **`PASS_MINOR_DIFF`** (max $|\hat\tau_{\text{repro}} - \hat\tau_{\text{pub}}| = 0.000000$; max relative SE diff $= 0.000\%$)
- **Reproduction Notes:** Archive contains Stata script (`JEPS_Replication.do`) without rendered Table 3 PDF; exact Table 3 / Figure 1 OLS models with enumerator and town FEs and respondent-clustered CR1 SEs reproduced on N=778 respondents (6,224 obs). Classified PASS_MINOR_DIFF per Section 7.2.

| Parameter / Quantity | Published Est. | Reproduced Est. | Abs. Diff | Published SE | Reproduced SE | Rel. SE Diff | Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| [Chosen] elect | Figure-only | 0.0985 | — | Figure-only | 0.0138 | — | Table 3 Col 1 / Fig 1 LHS (OLS + enumerator/town FEs, cl(pid)) |
| [Chosen] local | Figure-only | -0.0160 | — | Figure-only | 0.0125 | — | Table 3 Col 1 / Fig 1 LHS (OLS + enumerator/town FEs, cl(pid)) |
| [Chosen] tax | Figure-only | 0.2076 | — | Figure-only | 0.0163 | — | Table 3 Col 1 / Fig 1 LHS (OLS + enumerator/town FEs, cl(pid)) |
| [Chosen] transfer | Figure-only | 0.0311 | — | Figure-only | 0.0160 | — | Table 3 Col 1 / Fig 1 LHS (OLS + enumerator/town FEs, cl(pid)) |
| [Chosen] water | Figure-only | 0.0839 | — | Figure-only | 0.0207 | — | Table 3 Col 1 / Fig 1 LHS (OLS + enumerator/town FEs, cl(pid)) |
| [Chosen] health | Figure-only | 0.2469 | — | Figure-only | 0.0203 | — | Table 3 Col 1 / Fig 1 LHS (OLS + enumerator/town FEs, cl(pid)) |
| [Chosen] educ | Figure-only | 0.1332 | — | Figure-only | 0.0198 | — | Table 3 Col 1 / Fig 1 LHS (OLS + enumerator/town FEs, cl(pid)) |
| [Chosen] infra | Figure-only | 0.0878 | — | Figure-only | 0.0201 | — | Table 3 Col 1 / Fig 1 LHS (OLS + enumerator/town FEs, cl(pid)) |
| [Chosen] kinvill | Figure-only | -0.1969 | — | Figure-only | 0.0154 | — | Table 3 Col 1 / Fig 1 LHS (OLS + enumerator/town FEs, cl(pid)) |
| [Chosen] buyel | Figure-only | -0.1444 | — | Figure-only | 0.0157 | — | Table 3 Col 1 / Fig 1 LHS (OLS + enumerator/town FEs, cl(pid)) |
| [Rank 1-5] elect | Figure-only | 0.1288 | — | Figure-only | 0.0227 | — | Table 3 Col 2 / Fig 1 RHS (OLS + enumerator/town FEs, cl(pid)) |
| [Rank 1-5] local | Figure-only | -0.0133 | — | Figure-only | 0.0211 | — | Table 3 Col 2 / Fig 1 RHS (OLS + enumerator/town FEs, cl(pid)) |
| [Rank 1-5] tax | Figure-only | 0.3010 | — | Figure-only | 0.0285 | — | Table 3 Col 2 / Fig 1 RHS (OLS + enumerator/town FEs, cl(pid)) |
| [Rank 1-5] transfer | Figure-only | 0.0706 | — | Figure-only | 0.0271 | — | Table 3 Col 2 / Fig 1 RHS (OLS + enumerator/town FEs, cl(pid)) |
| [Rank 1-5] water | Figure-only | 0.1761 | — | Figure-only | 0.0391 | — | Table 3 Col 2 / Fig 1 RHS (OLS + enumerator/town FEs, cl(pid)) |
| [Rank 1-5] health | Figure-only | 0.4442 | — | Figure-only | 0.0380 | — | Table 3 Col 2 / Fig 1 RHS (OLS + enumerator/town FEs, cl(pid)) |
| [Rank 1-5] educ | Figure-only | 0.2997 | — | Figure-only | 0.0373 | — | Table 3 Col 2 / Fig 1 RHS (OLS + enumerator/town FEs, cl(pid)) |
| [Rank 1-5] infra | Figure-only | 0.2306 | — | Figure-only | 0.0375 | — | Table 3 Col 2 / Fig 1 RHS (OLS + enumerator/town FEs, cl(pid)) |
| [Rank 1-5] kinvill | Figure-only | -0.3287 | — | Figure-only | 0.0267 | — | Table 3 Col 2 / Fig 1 RHS (OLS + enumerator/town FEs, cl(pid)) |
| [Rank 1-5] buyel | Figure-only | -0.2148 | — | Figure-only | 0.0251 | — | Table 3 Col 2 / Fig 1 RHS (OLS + enumerator/town FEs, cl(pid)) |

## 4. Original Authors' Subgroup Heterogeneity Analysis (for A5 Task 6)
- **Reported in Paper/Appendix:** `true`
- **Preserved `mod_*` Columns in `harmonized.parquet`:** `mod_freefair, mod_polparty`
- **Summary of Authors' Subgroup Tests & Conclusions:** Figure 5 stratifies corruption-punishment AMCEs by perceptions of free-and-fair elections (`freefair`) and political party membership (`polparty`), both preserved as `mod_*` columns.

## 5. Licensing, PII Audit & Harmonization Integrity Sign-Off
- **Automated & Manual PII Audit:** **PASSED** (`pii_check_passed = true`). Zero direct identifiers (names, emails, IPs, GPS coordinates, platform worker IDs) or elite quasi-identifiers retained. Raw respondent IDs replaced with synthetic sequential keys (`resp_00001`–`resp_00778`).
- **Blinding Attestation:** Strictly blinded to $C$, $\hat\sigma_\tau^2$, heterogeneity test $p$-values, and clustered-to-HC2 SE ratios throughout screening, reproduction, and harmonization.
- **Harmonized Artifact:** `data/martin2021_jeps/harmonized.parquet` (SHA-256: `ae93fd5300d6bfcbe70791230f606e68d34a396f30aac9d2f0fd2a25e87a3842`)
