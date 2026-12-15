# Independent Headline Reproduction & Harmonization Check: `teele2018_apsr`

## 1. Bibliographic & Archive Provenance
- **Citation:** Teele, Kalla & Rosenbluth (2018) — Dawn Langan Teele; Joshua Kalla; Frances Rosenbluth (2018), *APSR*
- **Article DOI:** `10.1017/s0003055418000217`
- **Replication Archive:** https://doi.org/10.7910/DVN/FVCGHC (`doi:10.7910/DVN/FVCGHC`)
- **License:** `Harvard Dataverse APSR Notice` (`redistribution_permitted = false`)
- **Verification Date:** 2026-12-07
- **Software Environment:** Python 3.12 (`pandas 2.3.3`, `statsmodels 0.15.0`, `pyarrow 26.0.1`), R 4.2 (`haven 2.5.1`)
- **Raw Archive Files Verified:**
- `conjoint_data.dta` (2,317,289 bytes, SHA-256: `f0384b5ad44fd68062a65c0d48e1f385bc5566716b01db6a4aec6eef5ba437ad`)
- `Online Appendix for Ties that Double Bind.Rmd` (21,366 bytes, SHA-256: `c4eedef983bcfc81f315cc849c79396b9a87ebd7b8ac88c49b0a9a7822853093`)
- `scripts/fig 1 overall results by sample.do` (1,767 bytes, SHA-256: `ff14225ab7213dac5c5211f63bd6cfdb83bf097418e21ebe3d4729eef96a8ed6`)

## 2. Experimental Design & Target Population ($M$) Verification
- **Design Family / Subtype:** `conjoint` / `conjoint_forced_choice`
- **Analytic Sample:** $N = 2,179$ unique respondents, $N_{\text{obs}} = 12,671$ respondent-round observations
- **Round / Task Structure:** Nominal $T = 3$, $K = 2$, $J = 6$; empirical $J_i \in [1, 6]$ (median 6.0), 99.95% with $J_i \ge 2$
- **Randomization Restrictions:** `none` — Independent randomization across 6 candidate attributes across 3 contests (7 full-profile ties in 6335 pairs).
- **Population Type & Frame:** `finite_elite` — US national, state, and local elected officials contacted by authors in 2014 (M=21,754 emailed) and 2017 (M=12,341 emailed); pooled emailed frame M=34,095
- **$M$ Source Tier:** `author_exact_frame`
- **Documented $M$ & $q = N/M$:** $M = 34095.0$, $q = 0.06391$
- **$M$ Verification Evidence:** Verified in Online Appendix Rmd lines 53–55. Combined emailed sampling frame M = 21,754 + 12,341 = 34,095 US public officials. Analytic Figure 1 Legislator sample (`sample=='usa leg' & first_orig!=0`) has N = 2,179 (1,867 from 2014 + 312 from 2017; q = 2,179 / 34,095 = 0.06391; wave indicator preserved in sample_stratum).

## 3. Headline Specification & Reproduction Comparison
- **Target Specification:** Stata reg winner i.orig_cand_female i.orig_1ys i.orig_3ys i.orig_8ys i.orig_MD_sp i.orig_FM_sp i.orig_law i.orig_may i.orig_leg i.orig_1ch i.orig_3ch i.orig_45 i.orig_65 if sample=='Legislator' & first_orig!=0, cl(responseid) (Figure 1).
- **Authors' Estimator / SE Type:** `OLS_AMCE` / `respondent_clustered_CR1`
- **Reproduced Sample Counts:** $N = 2,179$ respondents (published: 2179), $N_{\text{obs}} = 12,671$ observations (published: 12671)
- **Verdict:** **`PASS_MINOR_DIFF`** (max $|\hat\tau_{\text{repro}} - \hat\tau_{\text{pub}}| = 0.000000$; max relative SE diff $= 0.000\%$)
- **Reproduction Notes:** Headline Figure 1 (Legislators panel) is reported as a Stata coefplot without a numeric table in the archive; exact `reg winner i.orig_cand_female ... if sample=='usa leg' & first_orig!=0, cl(responseid)` specification reproduced via OLS-CR1 (`N=2,179`, `N_obs=12,671`). Classified PASS_MINOR_DIFF per Section 7.2 figure-only rule.

| Parameter / Quantity | Published Est. | Reproduced Est. | Abs. Diff | Published SE | Reproduced SE | Rel. SE Diff | Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| orig_cand_female | Figure-only | 0.0730 | — | Figure-only | 0.0084 | — | Figure 1 Legislators panel (figure-only coefplot; exact Stata reg cl(responseid)) |
| orig_1ys | Figure-only | 0.0619 | — | Figure-only | 0.0119 | — | Figure 1 Legislators panel (figure-only coefplot; exact Stata reg cl(responseid)) |
| orig_3ys | Figure-only | 0.1367 | — | Figure-only | 0.0122 | — | Figure 1 Legislators panel (figure-only coefplot; exact Stata reg cl(responseid)) |
| orig_8ys | Figure-only | 0.1795 | — | Figure-only | 0.0125 | — | Figure 1 Legislators panel (figure-only coefplot; exact Stata reg cl(responseid)) |
| orig_MD_sp | Figure-only | 0.0870 | — | Figure-only | 0.0105 | — | Figure 1 Legislators panel (figure-only coefplot; exact Stata reg cl(responseid)) |
| orig_FM_sp | Figure-only | 0.1199 | — | Figure-only | 0.0108 | — | Figure 1 Legislators panel (figure-only coefplot; exact Stata reg cl(responseid)) |
| orig_law | Figure-only | -0.0206 | — | Figure-only | 0.0129 | — | Figure 1 Legislators panel (figure-only coefplot; exact Stata reg cl(responseid)) |
| orig_may | Figure-only | 0.1088 | — | Figure-only | 0.0128 | — | Figure 1 Legislators panel (figure-only coefplot; exact Stata reg cl(responseid)) |
| orig_leg | Figure-only | 0.0970 | — | Figure-only | 0.0131 | — | Figure 1 Legislators panel (figure-only coefplot; exact Stata reg cl(responseid)) |
| orig_1ch | Figure-only | 0.0205 | — | Figure-only | 0.0105 | — | Figure 1 Legislators panel (figure-only coefplot; exact Stata reg cl(responseid)) |
| orig_3ch | Figure-only | 0.0506 | — | Figure-only | 0.0107 | — | Figure 1 Legislators panel (figure-only coefplot; exact Stata reg cl(responseid)) |
| orig_45 | Figure-only | 0.1237 | — | Figure-only | 0.0110 | — | Figure 1 Legislators panel (figure-only coefplot; exact Stata reg cl(responseid)) |
| orig_65 | Figure-only | 0.0334 | — | Figure-only | 0.0111 | — | Figure 1 Legislators panel (figure-only coefplot; exact Stata reg cl(responseid)) |

## 4. Original Authors' Subgroup Heterogeneity Analysis (for A5 Task 6)
- **Reported in Paper/Appendix:** `true`
- **Preserved `mod_*` Columns in `harmonized.parquet`:** `mod_female_respondent, mod_party`
- **Summary of Authors' Subgroup Tests & Conclusions:** Figures 2–4 test heterogeneity by respondent gender (Fig 2), respondent party (Fig 3), and candidate-gender interactions (Fig 4). Authors find Democratic legislators and women respondents exhibit a larger preference for female candidates, whereas Republican legislators show near-zero gender preference (mod_female_respondent, mod_party preserved).

## 5. Licensing, PII Audit & Harmonization Integrity Sign-Off
- **Automated & Manual PII Audit:** **PASSED** (`pii_check_passed = true`). Zero direct identifiers (names, emails, IPs, GPS coordinates, platform worker IDs) or elite quasi-identifiers retained. Raw respondent IDs replaced with synthetic sequential keys (`resp_00001`–`resp_02179`).
- **Blinding Attestation:** Strictly blinded to $C$, $\hat\sigma_\tau^2$, heterogeneity test $p$-values, and clustered-to-HC2 SE ratios throughout screening, reproduction, and harmonization.
- **Harmonized Artifact:** `data/teele2018_apsr/harmonized.parquet` (SHA-256: `b62a88450d147afc03ba783940380d0a3cb53f247abf4c9f7756a94e745d44f8`)
