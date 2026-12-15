# Independent Headline Reproduction & Harmonization Check: `finseraas2026_jop`

## 1. Bibliographic & Archive Provenance
- **Citation:** Finseraas et al. (2026) — Henning Finseraas; Oliver Heath; Peter Egge Langsæther; Kaat Smets (2026), *JOP*
- **Article DOI:** `10.1086/735505`
- **Replication Archive:** https://doi.org/10.7910/DVN/EKM4B3 (`doi:10.7910/DVN/EKM4B3`)
- **License:** `CC0 1.0` (`redistribution_permitted = true`)
- **Verification Date:** 2026-12-08
- **Software Environment:** Python 3.12 (`pandas 2.3.3`, `statsmodels 0.15.0`, `pyarrow 26.0.1`), R 4.2 (`haven 2.5.1`)
- **Raw Archive Files Verified:**
- `Data_Norway.dta` (2,482,203 bytes, SHA-256: `fe6d668c93ad5e9c4490527c0abc4c4a2c24d014995f12b7de018dd3c19beca9`)
- `Data_Britain.dta` (1,505,401 bytes, SHA-256: `e023bd13ccf5a20b9483e422fc9ef797eb11ce0b47daa313beae6d0f5a9a3c2a`)
- `scripts/code.do` (51,439 bytes, SHA-256: `56061342f9e0a58670e67f5f6d64e4a9169cc0e49942726c0d6b287c23a6752a`)
- `group_appeals_dataverse.pdf` (1,469,156 bytes, SHA-256: `8787d129a577e7e4515af8bad331795d9fd52801548ee6942bc767c5b39b6864`)

## 2. Experimental Design & Target Population ($M$) Verification
- **Design Family / Subtype:** `conjoint` / `conjoint_forced_choice`
- **Analytic Sample:** $N = 3,137$ unique respondents, $N_{\text{obs}} = 12,304$ respondent-round observations
- **Round / Task Structure:** Nominal $T = 2$, $K = 2$, $J = 4$; empirical $J_i \in [2, 4]$ (median 4.0), 100.00% with $J_i \ge 2$
- **Randomization Restrictions:** `none` — Paired forced-choice candidate conjoint in Norway (fielded N=3,190; complete-case analytic N=3,137, N_obs=12,304 across 2 tasks x 2 profiles; 10 full-profile ties observed across 6,152 tasks; companion Britain sample N=2,001 also verified in repro_check.md).
- **Population Type & Frame:** `general_population` — Norwegian adult general-population online panel (fielded N=3,190; complete-case analytic N=3,137 respondents, N_obs=12,304 observations; companion UK sample N=2,001)
- **$M$ Source Tier:** `general_pop_asymptotic`
- **Documented $M$ & $q = N/M$:** $M = nan$, $q = 0.0$
- **$M$ Verification Evidence:** Norwegian adult general population (asymptotic superpopulation)

## 3. Headline Specification & Reproduction Comparison
- **Target Specification:** Stata reg selected $dimensions_no if workingclass==0/1, cl(RespondentSerial) (Figure 1 / Table A3).
- **Authors' Estimator / SE Type:** `OLS_AMCE` / `respondent_clustered_CR1`
- **Reproduced Sample Counts:** $N = 3,137$ respondents (published: 3137), $N_{\text{obs}} = 12,304$ observations (published: 12304)
- **Verdict:** **`PASS_MINOR_DIFF`** (max $|\hat\tau_{\text{repro}} - \hat\tau_{\text{pub}}| = 0.003603$; max relative SE diff $= 0.912\%$)
- **Reproduction Notes:** Exact Stata `code.do` Figure 1 regressions reproduced for Norway (N=3,190) and Britain (N=2,001), closely matching Appendix Table A3 mediation total-effect estimates (`+0.040 [0.028]` working class, `-0.071 [0.028]` middle class on non-missing mediator subset). Classified PASS_MINOR_DIFF as Figure 1 is plot-only.

| Parameter / Quantity | Published Est. | Reproduced Est. | Abs. Diff | Published SE | Reproduced SE | Rel. SE Diff | Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| [Norway Working class] Conflict appeal (vs neutral) | 0.0400 | 0.0436 | 0.00360 | 0.0280 | 0.0282 | 0.74% | Figure 1 / Table A3 Total effect in group_appeals_dataverse.pdf p.31 (Stata reg cl(RespondentSerial)) |
| [Norway Working class] Solidarity appeal (vs neutral) | Figure-only | 0.0042 | — | Figure-only | 0.0272 | — | Figure 1 Norway (Stata reg cl(RespondentSerial)) |
| [Norway Middle class] Conflict appeal (vs neutral) | -0.0710 | -0.0680 | 0.00297 | 0.0280 | 0.0277 | 0.91% | Figure 1 / Table A3 Total effect in group_appeals_dataverse.pdf p.31 (Stata reg cl(RespondentSerial)) |
| [Norway Middle class] Solidarity appeal (vs neutral) | Figure-only | -0.0448 | — | Figure-only | 0.0284 | — | Figure 1 Norway (Stata reg cl(RespondentSerial)) |
| [Britain Working class] Conflict appeal (vs neutral) | Figure-only | 0.0412 | — | Figure-only | 0.0215 | — | Figure 1 Britain (Stata reg cl(RespondentSerial)) |
| [Britain Middle class] Conflict appeal (vs neutral) | Figure-only | -0.0645 | — | Figure-only | 0.0226 | — | Figure 1 Britain (Stata reg cl(RespondentSerial)) |

## 4. Original Authors' Subgroup Heterogeneity Analysis (for A5 Task 6)
- **Reported in Paper/Appendix:** `true`
- **Preserved `mod_*` Columns in `harmonized.parquet`:** `mod_male, mod_uniedu, mod_workingclass`
- **Summary of Authors' Subgroup Tests & Conclusions:** Main Figure 1 and Appendix stratify all AMCEs by respondent social class (`workingclass` in `mod_workingclass`) in both Norway and Britain, demonstrating opposing responses to working-class conflict appeals among working- vs middle-class voters (mod_workingclass, mod_male, mod_uniedu preserved).

## 5. Licensing, PII Audit & Harmonization Integrity Sign-Off
- **Automated & Manual PII Audit:** **PASSED** (`pii_check_passed = true`). Zero direct identifiers (names, emails, IPs, GPS coordinates, platform worker IDs) or elite quasi-identifiers retained. Raw respondent IDs replaced with synthetic sequential keys (`resp_00001`–`resp_03137`).
- **Blinding Attestation:** Strictly blinded to $C$, $\hat\sigma_\tau^2$, heterogeneity test $p$-values, and clustered-to-HC2 SE ratios throughout screening, reproduction, and harmonization.
- **Harmonized Artifact:** `data/finseraas2026_jop/harmonized.parquet` (SHA-256: `d2fdd6df77385a2bc79d1e10bcebc3497b539d582e8babf3f81f4e455c85465e`)
