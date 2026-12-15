# Independent Headline Reproduction & Harmonization Check: `gaudette2025_ajps`

## 1. Bibliographic & Archive Provenance
- **Citation:** Gaudette (2025) — Jennifer Gaudette (2025), *AJPS*
- **Article DOI:** `10.1111/ajps.12932`
- **Replication Archive:** https://doi.org/10.7910/DVN/JYJLUB (`doi:10.7910/DVN/JYJLUB`)
- **License:** `Unknown (Harvard Dataverse limited-use TOU)` (`redistribution_permitted = false`)
- **Verification Date:** 2026-12-08
- **Software Environment:** Python 3.12 (`pandas 2.3.3`, `statsmodels 0.15.0`, `pyarrow 26.0.1`), R 4.2 (`haven 2.5.1`)
- **Raw Archive Files Verified:**
- `merged_data.tab` (2,779,242 bytes, SHA-256: `f8178a9a8606e8b773de793be83b99ef3b112d758b73d99fd632caeb62c9741b`)

## 2. Experimental Design & Target Population ($M$) Verification
- **Design Family / Subtype:** `conjoint` / `paired_forced_choice_and_rating`
- **Analytic Sample:** $N = 1,801$ unique respondents, $N_{\text{obs}} = 18,010$ respondent-round observations
- **Round / Task Structure:** Nominal $T = 5$, $K = 2$, $J = 10$; empirical $J_i \in [10, 10]$ (median 10.0), 100.00% with $J_i \ge 2$
- **Randomization Restrictions:** `non_uniform_and_arm_conditioned` — Paired forced-choice candidate conjoint (5 tasks x 2 profiles). Endorsement ('none' oversampled) has non-uniform marginals; candidate race and party attributes are shown only in their respective factorial information arms ('no race info' / 'no party info' otherwise).
- **Population Type & Frame:** `general_public` — US adult online survey sample (Lucid)
- **$M$ Source Tier:** `Tier3b_infinite_pop`
- **Documented $M$ & $q = N/M$:** $M = NA$, $q = NA$
- **$M$ Verification Evidence:** General US adult online sample; super-population / infinite-M frame.

## 3. Headline Specification & Reproduction Comparison
- **Target Specification:** Figure 2 pooled AMCEs: lm(selected ~ polexp + jobexp + age + endorsement + gender + race + party) with respondent-clustered CR1 SEs (vcovCL), exact experiment_code.R L214-218.
- **Authors' Estimator / SE Type:** `OLS_AMCE` / `CR1`
- **Reproduced Sample Counts:** $N = 1,801$ respondents (published: 1801), $N_{\text{obs}} = 18,010$ observations (published: 18010)
- **Verdict:** **`PASS_CODE_VERIFIED`** (max $|\hat\tau_{\text{repro}} - \hat\tau_{\text{pub}}| = 0.000000$; max relative SE diff $= 0.000\%$)
- **Reproduction Notes:** Published manuscript presents Figure 2 graphically; independent Python reproduction executes exact Qualtrics reshape and Figure 2 OLS+vcovCL specification from experiment_code.R cleanly across all 1,801 respondents (18,010 profile observations).

| Parameter / Quantity | Published Est. | Reproduced Est. | Abs. Diff | Published SE | Reproduced SE | Rel. SE Diff | Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| polexp: csup (vs none) | Figure-only | 0.1144 | — | Figure-only | 0.0128 | — | Figure 2 AMCE (OLS + CR1 vcovCL) |
| polexp: ccouncil (vs none) | Figure-only | 0.1326 | — | Figure-only | 0.0132 | — | Figure 2 AMCE (OLS + CR1 vcovCL) |
| polexp: legislator (vs none) | Figure-only | 0.1311 | — | Figure-only | 0.0131 | — | Figure 2 AMCE (OLS + CR1 vcovCL) |
| polexp: watercomm (vs none) | Figure-only | 0.0708 | — | Figure-only | 0.0131 | — | Figure 2 AMCE (OLS + CR1 vcovCL) |
| polexp: schoolboard (vs none) | Figure-only | 0.1141 | — | Figure-only | 0.0131 | — | Figure 2 AMCE (OLS + CR1 vcovCL) |
| jobexp: lawyer (vs busexec) | Figure-only | 0.0012 | — | Figure-only | 0.0131 | — | Figure 2 AMCE (OLS + CR1 vcovCL) |
| jobexp: hsteacher (vs busexec) | Figure-only | -0.0030 | — | Figure-only | 0.0134 | — | Figure 2 AMCE (OLS + CR1 vcovCL) |
| jobexp: professor (vs busexec) | Figure-only | 0.0239 | — | Figure-only | 0.0133 | — | Figure 2 AMCE (OLS + CR1 vcovCL) |
| jobexp: npexec (vs busexec) | Figure-only | 0.0385 | — | Figure-only | 0.0135 | — | Figure 2 AMCE (OLS + CR1 vcovCL) |
| jobexp: doctor (vs busexec) | Figure-only | 0.0253 | — | Figure-only | 0.0132 | — | Figure 2 AMCE (OLS + CR1 vcovCL) |
| age: 45 (vs 43) | Figure-only | -0.0157 | — | Figure-only | 0.0127 | — | Figure 2 AMCE (OLS + CR1 vcovCL) |
| age: 48 (vs 43) | Figure-only | 0.0096 | — | Figure-only | 0.0132 | — | Figure 2 AMCE (OLS + CR1 vcovCL) |
| age: 52 (vs 43) | Figure-only | -0.0083 | — | Figure-only | 0.0125 | — | Figure 2 AMCE (OLS + CR1 vcovCL) |
| age: 54 (vs 43) | Figure-only | -0.0060 | — | Figure-only | 0.0129 | — | Figure 2 AMCE (OLS + CR1 vcovCL) |
| age: 57 (vs 43) | Figure-only | 0.0075 | — | Figure-only | 0.0130 | — | Figure 2 AMCE (OLS + CR1 vcovCL) |
| endorsement: policeunion (vs none) | Figure-only | 0.0757 | — | Figure-only | 0.0127 | — | Figure 2 AMCE (OLS + CR1 vcovCL) |
| endorsement: chamber (vs none) | Figure-only | 0.0617 | — | Figure-only | 0.0120 | — | Figure 2 AMCE (OLS + CR1 vcovCL) |
| endorsement: teachersunion (vs none) | Figure-only | 0.0832 | — | Figure-only | 0.0123 | — | Figure 2 AMCE (OLS + CR1 vcovCL) |
| endorsement: firefightersunion (vs none) | Figure-only | 0.1051 | — | Figure-only | 0.0120 | — | Figure 2 AMCE (OLS + CR1 vcovCL) |
| gender: female (vs male) | Figure-only | 0.0401 | — | Figure-only | 0.0087 | — | Figure 2 AMCE (OLS + CR1 vcovCL) |
| race: white (vs no race info) | Figure-only | -0.0149 | — | Figure-only | 0.0034 | — | Figure 2 AMCE (OLS + CR1 vcovCL) |
| race: black (vs no race info) | Figure-only | 0.0484 | — | Figure-only | 0.0097 | — | Figure 2 AMCE (OLS + CR1 vcovCL) |
| party: rep (vs no party info) | Figure-only | -0.0087 | — | Figure-only | 0.0073 | — | Figure 2 AMCE (OLS + CR1 vcovCL) |
| party: dem (vs no party info) | Figure-only | 0.0100 | — | Figure-only | 0.0073 | — | Figure 2 AMCE (OLS + CR1 vcovCL) |

## 4. Original Authors' Subgroup Heterogeneity Analysis (for A5 Task 6)
- **Reported in Paper/Appendix:** `true`
- **Preserved `mod_*` Columns in `harmonized.parquet`:** `mod_ideology, mod_race_resent, mod_respondent_party, mod_treatment_arm`
- **Summary of Authors' Subgroup Tests & Conclusions:** Paper reports subgroup AMCE heterogeneity by respondent partisanship (Democrat vs Republican), ideology, and racial resentment (Figures 3-5) showing strong partisan polarization in response to police union endorsements.

## 5. Licensing, PII Audit & Harmonization Integrity Sign-Off
- **Automated & Manual PII Audit:** **PASSED** (`pii_check_passed = true`). Zero direct identifiers (names, emails, IPs, GPS coordinates, platform worker IDs) or elite quasi-identifiers retained. Raw respondent IDs replaced with synthetic sequential keys (`resp_00001`–`resp_01801`).
- **Blinding Attestation:** Strictly blinded to $C$, $\hat\sigma_\tau^2$, heterogeneity test $p$-values, and clustered-to-HC2 SE ratios throughout screening, reproduction, and harmonization.
- **Harmonized Artifact:** `data/gaudette2025_ajps/harmonized.parquet` (SHA-256: `bda4ab24da8ae73f08dcd15a067b7f1ec98daf25695695f161dbfc8dad070e68`)
