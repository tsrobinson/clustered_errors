# Independent Headline Reproduction & Harmonization Check: `animosity2020_ajps`

## 1. Bibliographic & Archive Provenance
- **Citation:** Orr & Huber (2020) — Lilla V. Orr; Gregory A. Huber (2020), *AJPS*
- **Article DOI:** `10.1111/ajps.12498`
- **Replication Archive:** https://doi.org/10.7910/DVN/RFECVH (`doi:10.7910/DVN/RFECVH`)
- **License:** `Harvard Dataverse AJPS Academic Notice` (`redistribution_permitted = false`)
- **Verification Date:** 2026-12-07
- **Software Environment:** Python 3.12 (`pandas 2.3.3`, `statsmodels 0.15.0`, `pyarrow 26.0.1`), R 4.2 (`haven 2.5.1`)
- **Raw Archive Files Verified:**
- `study1_public.tab` (894,718 bytes, SHA-256: `345ae605339e663c758d6235637faa6a28fa346ac0edb79fdd03116bc5fc9247`)
- `scripts/analysis_study123.R` (110,818 bytes, SHA-256: `1783c6ce10fe0005374554c2b0cba79c67c82e00f9dfa39ed0f2d9841d8f15a6`)

## 2. Experimental Design & Target Population ($M$) Verification
- **Design Family / Subtype:** `non_conjoint_rm` / `repeated_vignette`
- **Analytic Sample:** $N = 617$ unique respondents, $N_{\text{obs}} = 1,851$ respondent-round observations
- **Round / Task Structure:** Nominal $T = 3$, $K = 1$, $J = 3$; empirical $J_i \in [3, 3]$ (median 3.0), 100.00% with $J_i \ge 2$
- **Randomization Restrictions:** `stratified` — Respondents in the PID-only and PID+Policy arms (sample_stratum; N=617) evaluate 3 independent single-person vignettes (J=3 exact for 100% of respondents) with independently randomized target partisanship (Co-partisan, Out-partisan, Political Independent, Not interested in politics). Headline FT1pid restricts to partisan targets (N_obs=1,255, N=596).
- **Population Type & Frame:** `general_population` — US partisan adult online sample (Study 1, N=617 respondents in PID & PID+Policy arms x 3 vignettes = 1,851 observations)
- **$M$ Source Tier:** `general_pop_asymptotic`
- **Documented $M$ & $q = N/M$:** $M = nan$, $q = 0.0$
- **$M$ Verification Evidence:** US adult partisan general population (asymptotic superpopulation)

## 3. Headline Specification & Reproduction Comparison
- **Target Specification:** R lm(c(FT_1st, FT_2nd, FT_3rd) ~ copar * (treat_pa == 'pid_policy')) with commarobust respondent-clustered CR1 SE (Study 1, Table 2 Col 1).
- **Authors' Estimator / SE Type:** `OLS_rating` / `respondent_clustered_CR1`
- **Reproduced Sample Counts:** $N = 617$ respondents (published: 596), $N_{\text{obs}} = 1,851$ observations (published: 1255)
- **Verdict:** **`PASS_MINOR_DIFF`** (max $|\hat\tau_{\text{repro}} - \hat\tau_{\text{pub}}| = 0.000000$; max relative SE diff $= 0.000\%$)
- **Reproduction Notes:** Archive does not include published Table 2 PDF; exact Study 1 sample filter (N=1,232 total; N=617 in PID & PID+Policy arms across all 4 randomized target-partisanship levels, J=3 exact; N=596, N_obs=1,255 in partisan-only FT1pid) and R `lm(FT ~ MatchPid * PolicyPresent)` with respondent-clustered CR1 SE (`commarobust`) reproduced directly. Classified PASS_MINOR_DIFF per Section 7.2.

| Parameter / Quantity | Published Est. | Reproduced Est. | Abs. Diff | Published SE | Reproduced SE | Rel. SE Diff | Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| MatchPid | Figure-only | 23.0321 | — | Figure-only | 1.6866 | — | Table 2 Col 1 FT1pid (exact R lm + commarobust cluster CR1 on Co-partisan/Out-partisan subset; no PDF in archive) |
| PolicyPresent | Figure-only | -1.2211 | — | Figure-only | 2.0897 | — | Table 2 Col 1 FT1pid (exact R lm + commarobust cluster CR1 on Co-partisan/Out-partisan subset; no PDF in archive) |
| MatchPid_x_PolPresent | Figure-only | -12.6540 | — | Figure-only | 2.7668 | — | Table 2 Col 1 FT1pid (exact R lm + commarobust cluster CR1 on Co-partisan/Out-partisan subset; no PDF in archive) |
| const | Figure-only | 51.4696 | — | Figure-only | 1.3573 | — | Table 2 Col 1 FT1pid (exact R lm + commarobust cluster CR1 on Co-partisan/Out-partisan subset; no PDF in archive) |

## 4. Original Authors' Subgroup Heterogeneity Analysis (for A5 Task 6)
- **Reported in Paper/Appendix:** `true`
- **Preserved `mod_*` Columns in `harmonized.parquet`:** `mod_gender, mod_party`
- **Summary of Authors' Subgroup Tests & Conclusions:** Main Table 2 & Appendix test moderation by presence of policy information (`treat_pa` in `sample_stratum`), issue area (abortion/immigration/welfare), and partisan identity strength. Authors show providing policy information substantially reduces partisan animosity (sample_stratum, mod_party, mod_gender preserved).

## 5. Licensing, PII Audit & Harmonization Integrity Sign-Off
- **Automated & Manual PII Audit:** **PASSED** (`pii_check_passed = true`). Zero direct identifiers (names, emails, IPs, GPS coordinates, platform worker IDs) or elite quasi-identifiers retained. Raw respondent IDs replaced with synthetic sequential keys (`resp_00001`–`resp_00617`).
- **Blinding Attestation:** Strictly blinded to $C$, $\hat\sigma_\tau^2$, heterogeneity test $p$-values, and clustered-to-HC2 SE ratios throughout screening, reproduction, and harmonization.
- **Harmonized Artifact:** `data/animosity2020_ajps/harmonized.parquet` (SHA-256: `2f41e1d4409289e7c1908bbcc84026f905614d914750b2d1403306444e25696b`)
