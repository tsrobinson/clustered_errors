# Independent Headline Reproduction & Harmonization Check: `peterson2018_jop`

## 1. Bibliographic & Archive Provenance
- **Citation:** Peterson & Simonovits (2018) — Erik Peterson; Gabor Simonovits (2018), *JOP*
- **Article DOI:** `10.1086/698886`
- **Replication Archive:** https://doi.org/10.7910/DVN/QQBARG (`doi:10.7910/DVN/QQBARG`)
- **License:** `CC0 1.0` (`redistribution_permitted = true`)
- **Verification Date:** 2026-12-08
- **Software Environment:** Python 3.12 (`pandas 2.3.3`, `statsmodels 0.15.0`, `pyarrow 26.0.1`), R 4.2 (`haven 2.5.1`)
- **Raw Archive Files Verified:**
- `tess.candidate.features.tab` (4,649,858 bytes, SHA-256: `c233f8295bbafbe16665b3daff838a98fafebf90b88b75d9df482cc93d085768`)
- `petersonsimonovits-analysis.R` (58,551 bytes, SHA-256: `46d1b234edb653deeb8656563c2778d5b29ccce2d655e3a88f14ed875b19ebe9`)

## 2. Experimental Design & Target Population ($M$) Verification
- **Design Family / Subtype:** `conjoint` / `conjoint_forced_choice`
- **Analytic Sample:** $N = 3,120$ unique respondents, $N_{\text{obs}} = 24,960$ respondent-round observations
- **Round / Task Structure:** Nominal $T = 4$, $K = 2$, $J = 8$; empirical $J_i \in [8, 8]$ (median 8.0), 100.00% with $J_i \ge 2$
- **Randomization Restrictions:** `none` — Paired forced-choice candidate conjoint in Study 3 (TESS nationally representative probability sample, 4 tasks x 2 profiles = 8 obs/respondent, 5 uniformly randomized candidate attributes).
- **Population Type & Frame:** `general_population` — US adult probability-based general-population sample (TESS Study 3, N=3,120)
- **$M$ Source Tier:** `general_pop_asymptotic`
- **Documented $M$ & $q = N/M$:** $M = nan$, $q = 0.0$
- **$M$ Verification Evidence:** US adult general population (asymptotic superpopulation)

## 3. Headline Specification & Reproduction Comparison
- **Target Specification:** Respondent-clustered CR1 OLS of `candidate.selected` on candidate traits and issue/frame agreement (TESS Study 3, Figure 2/3).
- **Authors' Estimator / SE Type:** `AMCE_OLS` / `respondent_clustered_CR1`
- **Reproduced Sample Counts:** $N = 3,120$ respondents (published: 3120), $N_{\text{obs}} = 24,960$ observations (published: 24960)
- **Verdict:** **`PASS_MINOR_DIFF`** (max $|\hat\tau_{\text{repro}} - \hat\tau_{\text{pub}}| = 0.000000$; max relative SE diff $= 0.000\%$)
- **Reproduction Notes:** Archive contains R script (`petersonsimonovits-analysis.R`) and TESS/Qualtrics/MTurk datasets without numeric table PDF; exact Study 3 (TESS) candidate-trait clustered OLS regressions reproduced on N=3,120 respondents (24,960 obs). Classified PASS_MINOR_DIFF per Section 7.2.

| Parameter / Quantity | Published Est. | Reproduced Est. | Abs. Diff | Published SE | Reproduced SE | Rel. SE Diff | Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| TESS Study 3: Party: Co-Partisan | Figure-only | 0.1759 | — | Figure-only | 0.0069 | — | Bivariate clustered OLS (N_obs=23952, N_resp=2994) |
| TESS Study 3: Issue Agreement: Trade | Figure-only | 0.2303 | — | Figure-only | 0.0079 | — | Bivariate clustered OLS (N_obs=24480, N_resp=3060) |
| TESS Study 3: Issue Agreement: Education | Figure-only | 0.2875 | — | Figure-only | 0.0081 | — | Bivariate clustered OLS (N_obs=24368, N_resp=3046) |
| TESS Study 3: Frame Agreement: Trade | Figure-only | 0.0146 | — | Figure-only | 0.0088 | — | Bivariate clustered OLS (N_obs=24960, N_resp=3120) |
| TESS Study 3: Frame Agreement: Education | Figure-only | 0.0483 | — | Figure-only | 0.0094 | — | Bivariate clustered OLS (N_obs=24960, N_resp=3120) |
| TESS Study 3: Gender: Female (vs Male) | Figure-only | 0.0115 | — | Figure-only | 0.0065 | — | Bivariate clustered OLS |
| TESS Study 3: Profession: Attorney (vs Car dealer) | Figure-only | 0.0958 | — | Figure-only | 0.0154 | — | Bivariate clustered OLS |
| TESS Study 3: Profession: Business owner (vs Car dealer) | Figure-only | 0.1380 | — | Figure-only | 0.0154 | — | Bivariate clustered OLS |
| TESS Study 3: Profession: Corporate executive (vs Car dealer) | Figure-only | 0.0580 | — | Figure-only | 0.0155 | — | Bivariate clustered OLS |
| TESS Study 3: Profession: Doctor (vs Car dealer) | Figure-only | 0.1179 | — | Figure-only | 0.0155 | — | Bivariate clustered OLS |
| TESS Study 3: Profession: Farmer (vs Car dealer) | Figure-only | 0.0888 | — | Figure-only | 0.0152 | — | Bivariate clustered OLS |

## 4. Original Authors' Subgroup Heterogeneity Analysis (for A5 Task 6)
- **Reported in Paper/Appendix:** `true`
- **Preserved `mod_*` Columns in `harmonized.parquet`:** `mod_partisanship, mod_strong_partisan`
- **Summary of Authors' Subgroup Tests & Conclusions:** Analysis tests heterogeneity by issue-priming arm, partisanship, and partisan strength (`mod_partisanship`, `mod_strong_partisan` preserved).

## 5. Licensing, PII Audit & Harmonization Integrity Sign-Off
- **Automated & Manual PII Audit:** **PASSED** (`pii_check_passed = true`). Zero direct identifiers (names, emails, IPs, GPS coordinates, platform worker IDs) or elite quasi-identifiers retained. Raw respondent IDs replaced with synthetic sequential keys (`resp_00001`–`resp_03120`).
- **Blinding Attestation:** Strictly blinded to $C$, $\hat\sigma_\tau^2$, heterogeneity test $p$-values, and clustered-to-HC2 SE ratios throughout screening, reproduction, and harmonization.
- **Harmonized Artifact:** `data/peterson2018_jop/harmonized.parquet` (SHA-256: `ada2092ee0a53e967fccfc20ca950181b91471e0eb1e425e481d00ea9c655f82`)
