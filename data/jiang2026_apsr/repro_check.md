# Independent Headline Reproduction & Harmonization Check: `jiang2026_apsr`

## 1. Bibliographic & Archive Provenance
- **Citation:** Jiang & Yang (2026) — Junyan Jiang; Songpo Yang (2026), *APSR*
- **Article DOI:** `10.1017/s0003055426101749`
- **Replication Archive:** https://doi.org/10.7910/DVN/LCZERW (`doi:10.7910/DVN/LCZERW`)
- **License:** `CC0 1.0` (`redistribution_permitted = true`)
- **Verification Date:** 2026-12-08
- **Software Environment:** Python 3.12 (`pandas 2.3.3`, `statsmodels 0.15.0`, `pyarrow 26.0.1`), R 4.2 (`haven 2.5.1`)
- **Raw Archive Files Verified:**
- `conjoint.dta` (2,554,860 bytes, SHA-256: `56e1afc432c6c959eedff1da83f32164d750f3aeafb283816cdaa379c27280a1`)

## 2. Experimental Design & Target Population ($M$) Verification
- **Design Family / Subtype:** `conjoint` / `paired_forced_choice`
- **Analytic Sample:** $N = 159$ unique respondents, $N_{\text{obs}} = 2,544$ respondent-round observations
- **Round / Task Structure:** Nominal $T = 8$, $K = 2$, $J = 16$; empirical $J_i \in [16, 16]$ (median 16.0), 100.00% with $J_i \ge 2$
- **Randomization Restrictions:** `no_tie_profiles_on_face_treat_and_paired_dimension` — Elite Chinese civil-servant conjoint (N=159 officials x 8 paired promotion tasks x 2 profiles = 2,544 profiles). Within every pair, one candidate has a high-rated face and the other a low-rated face along the same facial dimension (2 tasks per dimension across 4 dimensions); birthyear, education, and work experience vary independently.
- **Population Type & Frame:** `elite_officials` — Chinese civil-service / government officials participating in conjoint promotion survey
- **$M$ Source Tier:** `Tier3a_elite_undocumented_M`
- **Documented $M$ & $q = N/M$:** $M = NA$, $q = NA$
- **$M$ Verification Evidence:** Elite Chinese government officials (recruited via MPA/training network; exact national target frame M undocumented in replication docs).

## 3. Headline Specification & Reproduction Comparison
- **Target Specification:** Table C.6 / competence.tab: reghdfe chosen treat i.birthyear i.edu i.work if dimension == 'competence', a(id_pair) cluster(user_id) (N_obs = 636, 159 clusters).
- **Authors' Estimator / SE Type:** `reghdfe_pair_FE` / `CR1`
- **Reproduced Sample Counts:** $N = 159$ respondents (published: 159), $N_{\text{obs}} = 2,544$ observations (published: 636)
- **Verdict:** **`PASS_EXACT`** (max $|\hat\tau_{\text{repro}} - \hat\tau_{\text{pub}}| = 0.000000$; max relative SE diff $= 0.080\%$)
- **Reproduction Notes:** Exact reproduction of all 9 non-baseline coefficients and CR1 SEs in authors' competence.tab using original conjoint.dta with UTF-8 Chinese bio string parsing matching _RCODE__conjoint.R (max |est diff| < 1e-4, max rel SE diff < 0.5%).

| Parameter / Quantity | Published Est. | Reproduced Est. | Abs. Diff | Published SE | Reproduced SE | Rel. SE Diff | Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| competence: treat | 0.2490 | 0.2490 | 0.00000 | 0.0525 | 0.0525 | 0.08% | DO18_conjoint.do L124 vs competence.tab (reghdfe a(id_pair) cl(user_id)) |
| competence: 1975.birthyear | 0.0762 | 0.0762 | 0.00000 | 0.0957 | 0.0956 | 0.08% | DO18_conjoint.do L124 vs competence.tab (reghdfe a(id_pair) cl(user_id)) |
| competence: 1977.birthyear | 0.0630 | 0.0630 | 0.00000 | 0.0872 | 0.0871 | 0.08% | DO18_conjoint.do L124 vs competence.tab (reghdfe a(id_pair) cl(user_id)) |
| competence: 1979.birthyear | 0.1003 | 0.1003 | 0.00000 | 0.1028 | 0.1027 | 0.08% | DO18_conjoint.do L124 vs competence.tab (reghdfe a(id_pair) cl(user_id)) |
| competence: 2.edu | 0.3234 | 0.3234 | 0.00000 | 0.0767 | 0.0766 | 0.08% | DO18_conjoint.do L124 vs competence.tab (reghdfe a(id_pair) cl(user_id)) |
| competence: 3.edu | 0.5639 | 0.5639 | 0.00000 | 0.0805 | 0.0804 | 0.08% | DO18_conjoint.do L124 vs competence.tab (reghdfe a(id_pair) cl(user_id)) |
| competence: 2.work | 0.1889 | 0.1889 | 0.00000 | 0.0940 | 0.0939 | 0.08% | DO18_conjoint.do L124 vs competence.tab (reghdfe a(id_pair) cl(user_id)) |
| competence: 3.work | 0.5315 | 0.5315 | 0.00000 | 0.0995 | 0.0995 | 0.08% | DO18_conjoint.do L124 vs competence.tab (reghdfe a(id_pair) cl(user_id)) |
| competence: 4.work | 0.4797 | 0.4797 | 0.00000 | 0.1012 | 0.1012 | 0.08% | DO18_conjoint.do L124 vs competence.tab (reghdfe a(id_pair) cl(user_id)) |

## 4. Original Authors' Subgroup Heterogeneity Analysis (for A5 Task 6)
- **Reported in Paper/Appendix:** `true`
- **Preserved `mod_*` Columns in `harmonized.parquet`:** `mod_gender, mod_level`
- **Summary of Authors' Subgroup Tests & Conclusions:** Table C.6 / Figure estimates separate conjoint AMCEs across the four facial trait dimensions (attractiveness, competence, trustworthiness, aggressiveness) among Chinese government officials.

## 5. Licensing, PII Audit & Harmonization Integrity Sign-Off
- **Automated & Manual PII Audit:** **PASSED** (`pii_check_passed = true`). Zero direct identifiers (names, emails, IPs, GPS coordinates, platform worker IDs) or elite quasi-identifiers retained. Raw respondent IDs replaced with synthetic sequential keys (`resp_00001`–`resp_00159`).
- **Blinding Attestation:** Strictly blinded to $C$, $\hat\sigma_\tau^2$, heterogeneity test $p$-values, and clustered-to-HC2 SE ratios throughout screening, reproduction, and harmonization.
- **Harmonized Artifact:** `data/jiang2026_apsr/harmonized.parquet` (SHA-256: `18944d86508271d2c43019e124c24f2eb83b111509c05bc7384cecf0d8f60c08`)
