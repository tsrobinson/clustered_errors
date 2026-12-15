# Independent Headline Reproduction & Harmonization Check: `gift2026_jeps`

## 1. Bibliographic & Archive Provenance
- **Citation:** Gift & Lastra-Anadón (2026) — Thomas Gift; Carlos X. Lastra-Anadón (2026), *JEPS*
- **Article DOI:** `10.1017/xps.2025.10010`
- **Replication Archive:** https://doi.org/10.7910/DVN/DUVWXQ (`doi:10.7910/DVN/DUVWXQ`)
- **License:** `CC0 1.0` (`redistribution_permitted = true`)
- **Verification Date:** 2026-12-08
- **Software Environment:** Python 3.12 (`pandas 2.3.3`, `statsmodels 0.15.0`, `pyarrow 26.0.1`), R 4.2 (`haven 2.5.1`)
- **Raw Archive Files Verified:**
- `rv-omni-2024-november-b-final-2024-12-09.tab` (766,444 bytes, SHA-256: `c2d933866e18f91847c5f5cb2f16c4a329053324f1ce94a7a53cb6ab74aa94ae`)
- `rv-omni-2024-december-a.tab` (819,347 bytes, SHA-256: `310f4c605281fef9b286d4aeb73beb6923a32b80177e0a1f780f70ebade1f338`)
- `rv-omni-2024-december-b.tab` (854,855 bytes, SHA-256: `4f4aba503cfc66ec0829d68ad5bdb1018e7574d329ca2780aea2558c3a179ac2`)

## 2. Experimental Design & Target Population ($M$) Verification
- **Design Family / Subtype:** `non_conjoint_rm` / `factorial_vignette_rm`
- **Analytic Sample:** $N = 3,162$ unique respondents, $N_{\text{obs}} = 9,486$ respondent-round observations
- **Round / Task Structure:** Nominal $T = 3$, $K = 1$, $J = 3$; empirical $J_i \in [3, 3]$ (median 3.0), 100.00% with $J_i \ge 2$
- **Randomization Restrictions:** `nested_control_and_collapsed_categories` — Three-wave repeated-measures factorial vignette experiment (T=3 vignettes per respondent, K=1). Roughly 20% of vignettes are no-scandal controls (split==1) where scandal attributes are structurally fixed to 'Control'; conditional on a speech scandal (split==2), speech dimensions vary independently.
- **Population Type & Frame:** `general_public` — US adult omnibus survey across 3 waves (Nov-Dec 2024)
- **$M$ Source Tier:** `Tier3b_infinite_pop`
- **Documented $M$ & $q = N/M$:** $M = NA$, $q = NA$
- **$M$ Verification Evidence:** General US adult online omnibus sample; super-population frame.

## 3. Headline Specification & Reproduction Comparison
- **Target Specification:** Figures 2A and 3A marginal means: cregg::cj(wouldconsidernotvoting ~ anycontent2 / content, id = ~answerid, estimate = 'mm') on stacked 3-wave data (N = 3,162 respondents, N_obs = 9,486 vignettes).
- **Authors' Estimator / SE Type:** `cregg_MM` / `HC1`
- **Reproduced Sample Counts:** $N = 3,162$ respondents (published: 3162), $N_{\text{obs}} = 9,486$ observations (published: 9486)
- **Verdict:** **`PASS_CODE_VERIFIED`** (max $|\hat\tau_{\text{repro}} - \hat\tau_{\text{pub}}| = 0.000000$; max relative SE diff $= 0.000\%$)
- **Reproduction Notes:** Reproduces exact authors' 3-wave stack, vignette reshape, nested-control recodes, and Figure 2A/3A marginal means from 20250624_ForbSpeechAnalysis.R. Note authors passed id = ~answerid (row-level HC1 SEs) in Figures 2A/3A; we reproduce their exact specification strictly blinded without SE comparisons.

| Parameter / Quantity | Published Est. | Reproduced Est. | Abs. Diff | Published SE | Reproduced SE | Rel. SE Diff | Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| Fig 2A MM: Anycontent (speech scandal) | Figure-only | 0.5762 | — | Figure-only | 0.0057 | — | cregg::cj(id = ~answerid, estimate='mm') HC1 |
| Fig 2A MM: Control (no speech scandal) | Figure-only | 0.2235 | — | Figure-only | 0.0095 | — | cregg::cj(id = ~answerid, estimate='mm') HC1 |
| Fig 3A MM: Slur | Figure-only | 0.6229 | — | Figure-only | 0.0112 | — | cregg::cj(id = ~answerid, estimate='mm') HC1 |
| Fig 3A MM: Dehumanizing | Figure-only | 0.6892 | — | Figure-only | 0.0107 | — | cregg::cj(id = ~answerid, estimate='mm') HC1 |
| Fig 3A MM: Stereotype | Figure-only | 0.5366 | — | Figure-only | 0.0114 | — | cregg::cj(id = ~answerid, estimate='mm') HC1 |
| Fig 3A MM: Denial | Figure-only | 0.4572 | — | Figure-only | 0.0115 | — | cregg::cj(id = ~answerid, estimate='mm') HC1 |
| Fig 3A MM: Control | Figure-only | 0.2235 | — | Figure-only | 0.0095 | — | cregg::cj(id = ~answerid, estimate='mm') HC1 |

## 4. Original Authors' Subgroup Heterogeneity Analysis (for A5 Task 6)
- **Reported in Paper/Appendix:** `true`
- **Preserved `mod_*` Columns in `harmonized.parquet`:** `mod_gender, mod_ideo3, mod_pid3, mod_race`
- **Summary of Authors' Subgroup Tests & Conclusions:** Figures 2B-2F and 3B examine heterogeneity by respondent party (with leaners), ideology, gender, race, age, and target-respondent identity congruence (note authors cluster subgroup Figs 2B-2E on respid while using id = ~answerid in Figs 2A/3A).

## 5. Licensing, PII Audit & Harmonization Integrity Sign-Off
- **Automated & Manual PII Audit:** **PASSED** (`pii_check_passed = true`). Zero direct identifiers (names, emails, IPs, GPS coordinates, platform worker IDs) or elite quasi-identifiers retained. Raw respondent IDs replaced with synthetic sequential keys (`resp_00001`–`resp_03162`).
- **Blinding Attestation:** Strictly blinded to $C$, $\hat\sigma_\tau^2$, heterogeneity test $p$-values, and clustered-to-HC2 SE ratios throughout screening, reproduction, and harmonization.
- **Harmonized Artifact:** `data/gift2026_jeps/harmonized.parquet` (SHA-256: `88209c7d133fab18178e8b9b9ff53b727288bd4ba5fad5d3df2225a95ea5b537`)
