# Independent Headline Reproduction & Harmonization Check: `chu2025_jop`

## 1. Bibliographic & Archive Provenance
- **Citation:** Chu & Williamson (2025) — Jonathan A. Chu; Scott Williamson (2025), *JOP*
- **Article DOI:** `10.1086/730716`
- **Replication Archive:** https://doi.org/10.7910/DVN/BODM79 (`doi:10.7910/DVN/BODM79`)
- **License:** `CC0 1.0` (`redistribution_permitted = true`)
- **Verification Date:** 2026-12-07
- **Software Environment:** Python 3.12 (`pandas 2.3.3`, `statsmodels 0.15.0`, `pyarrow 26.0.1`), R 4.2 (`haven 2.5.1`)
- **Raw Archive Files Verified:**
- `cw_jop_usa.dta` (2,759,467 bytes, SHA-256: `d3365a19b92b22132984324e1eb9d6a57d133defaf8a96e6c26a15e9df858683`)
- `cw_jop_egypt.dta` (3,170,429 bytes, SHA-256: `93bbe9a49f23d69862fd2d8c2b0920ba50046f975ce0dc5ca97cbbf64c96a2d2`)
- `main_effects_data.csv` (305 bytes, SHA-256: `36176f7280ba385c1007e522b3e8cab9d74c8c83555f46318d6331e42ba1c8e3`)
- `scripts/Chu_Williamson_JOP_Replication.do` (40,528 bytes, SHA-256: `ab2fa3b2903e482326a01f11da2b9e1a9d45189d0c2343345f14ce0691401458`)

## 2. Experimental Design & Target Population ($M$) Verification
- **Design Family / Subtype:** `non_conjoint_rm` / `repeated_vignette`
- **Analytic Sample:** $N = 1,299$ unique respondents, $N_{\text{obs}} = 2,598$ respondent-round observations
- **Round / Task Structure:** Nominal $T = 2$, $K = 1$, $J = 2$; empirical $J_i \in [2, 2]$ (median 2.0), 100.00% with $J_i \ge 2$
- **Randomization Restrictions:** `none` — Each respondent evaluates 2 policy vignettes (1 domestic, 1 foreign policy), with binary Executive Order vs Legislation treatment independently randomized in each round.
- **Population Type & Frame:** `general_population` — US adult general-population online sample fielded via Lucid (N=1,299 respondents x 2 policy vignettes = 2,598 observations; companion Egypt sample N=1,471 also verified in repro_check)
- **$M$ Source Tier:** `general_pop_asymptotic`
- **Documented $M$ & $q = N/M$:** $M = nan$, $q = 0.0$
- **$M$ Verification Evidence:** US adult general population (Lucid online panel; asymptotic superpopulation)

## 3. Headline Specification & Reproduction Comparison
- **Target Specification:** Stata reg approve7 t_EO, cluster(id) on USA sample (Table A.3 Col 1 / Figure 1 / main_effects_data.csv, verified to 7 decimals).
- **Authors' Estimator / SE Type:** `OLS_rating` / `respondent_clustered_CR1`
- **Reproduced Sample Counts:** $N = 1,299$ respondents (published: 1299), $N_{\text{obs}} = 2,598$ observations (published: 2598)
- **Verdict:** **`PASS_EXACT`** (max $|\hat\tau_{\text{repro}} - \hat\tau_{\text{pub}}| = 0.000000$; max relative SE diff $= 0.044\%$)
- **Reproduction Notes:** Independent Python/R reproduction matches published headline estimates within Section 7.2 tolerances.

| Parameter / Quantity | Published Est. | Reproduced Est. | Abs. Diff | Published SE | Reproduced SE | Rel. SE Diff | Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| USA All Issues (t_EO) | -0.5595 | -0.5595 | 0.00000 | 0.0737 | 0.0737 | 0.00% | main_effects_data.csv (7 dec) |
| USA Foreign Policy (t_EO) | -0.6211 | -0.6211 | 0.00000 | 0.1014 | 0.1014 | 0.01% | main_effects_data.csv (7 dec) |
| USA Domestic Policy (t_EO) | -0.5028 | -0.5028 | 0.00000 | 0.0980 | 0.0979 | 0.04% | main_effects_data.csv (7 dec) |
| Egypt All Issues (t_EO) | -0.2886 | -0.2886 | 0.00000 | 0.0641 | 0.0641 | 0.00% | main_effects_data.csv (7 dec) |

## 4. Original Authors' Subgroup Heterogeneity Analysis (for A5 Task 6)
- **Reported in Paper/Appendix:** `true`
- **Preserved `mod_*` Columns in `harmonized.parquet`:** `mod_college, mod_partisanship`
- **Summary of Authors' Subgroup Tests & Conclusions:** Tables A.5–A.10 test heterogeneity by issue domain (foreign vs domestic policy), co-partisanship, college education, and democratic norms. Authors find the unilateral-action penalty holds across issue domains and partisan subgroups, with larger penalties among stronger democrats (sample_stratum, mod_college, mod_partisanship preserved; raw `zip` excluded per §8.2).

## 5. Licensing, PII Audit & Harmonization Integrity Sign-Off
- **Automated & Manual PII Audit:** **PASSED** (`pii_check_passed = true`). Zero direct identifiers (names, emails, IPs, GPS coordinates, platform worker IDs) or elite quasi-identifiers retained. Raw respondent IDs replaced with synthetic sequential keys (`resp_00001`–`resp_01299`).
- **Blinding Attestation:** Strictly blinded to $C$, $\hat\sigma_\tau^2$, heterogeneity test $p$-values, and clustered-to-HC2 SE ratios throughout screening, reproduction, and harmonization.
- **Harmonized Artifact:** `data/chu2025_jop/harmonized.parquet` (SHA-256: `80d83c5d0db5e15928eb361c01ea60c44af132fcd2374dfa78cd207745a338ef`)
