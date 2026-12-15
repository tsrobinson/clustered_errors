# Independent Headline Reproduction & Harmonization Check: `heinzel2026_jop`

## 1. Bibliographic & Archive Provenance
- **Citation:** Heinzel, Reinsberg & Siauwijaya (2026) — Mirko Heinzel; Bernhard Reinsberg; Christian Siauwijaya (2026), *JOP*
- **Article DOI:** `10.1086/736339`
- **Replication Archive:** https://doi.org/10.7910/DVN/0NQPXZ (`doi:10.7910/DVN/0NQPXZ`)
- **License:** `CC0 1.0` (`redistribution_permitted = true`)
- **Verification Date:** 2026-12-07
- **Software Environment:** Python 3.12 (`pandas 2.3.3`, `statsmodels 0.15.0`, `pyarrow 26.0.1`), R 4.2 (`haven 2.5.1`)
- **Raw Archive Files Verified:**
- `Heinzel_Reinsberg_Siauwijaya_24_ACCEPT.dta` (6,613,130 bytes, SHA-256: `8c80b9ae2aecd06aedd250a2d4b2218fb7f955d31c4cf4ae40f97b581201d345`)
- `Heinzel_Reinsberg_Siauwijaya_24_ACCEPT.do` (29,223 bytes, SHA-256: `a1773fc0204fbd8cfb42987129134a7b07acf0218df05a935b5187a53ebe15f2`)
- `Heinzel_Reinsberg_Siauwijaya_24_ACCEPT.smcl` (744,818 bytes, SHA-256: `9f5391cacccba5aaf819652ab37fac68c8800aee4d5dd12556b457b146bcf1d5`)

## 2. Experimental Design & Target Population ($M$) Verification
- **Design Family / Subtype:** `conjoint` / `conjoint_forced_choice`
- **Analytic Sample:** $N = 280$ unique respondents, $N_{\text{obs}} = 3,920$ respondent-round observations
- **Round / Task Structure:** Nominal $T = 7$, $K = 2$, $J = 14$; empirical $J_i \in [14, 14]$ (median 14.0), 100.00% with $J_i \ge 2$
- **Randomization Restrictions:** `none` — Independent uniform randomization across 6 binary UN/IO grant attributes across 7 choice tasks (35 full-profile ties in 1960 pairs).
- **Population Type & Frame:** `finite_elite` — International organization (UN system) staff across 7 IOs (total enumerated frame M undocumented in archive)
- **$M$ Source Tier:** `elite_undocumented_M`
- **Documented $M$ & $q = N/M$:** $M = nan$, $q = nan$
- **$M$ Verification Evidence:** Elite survey of 280 IO staff across 7 international organizations (`io_fe` 1..7 preserved in `sample_stratum`). Exact total staff sampling frame M is not documented in the archive -> Tier 3a.

## 3. Headline Specification & Reproduction Comparison
- **Target Specification:** Stata reg choicevar_clean i.country i.sector i.project i.own_area i.length i.source i.io_fe (Figure 4 forced-choice model; verified to 7 decimals against published .smcl log).
- **Authors' Estimator / SE Type:** `OLS_AMCE` / `classical_OLS`
- **Reproduced Sample Counts:** $N = 280$ respondents (published: 280), $N_{\text{obs}} = 3,920$ observations (published: 3920)
- **Verdict:** **`PASS_EXACT`** (max $|\hat\tau_{\text{repro}} - \hat\tau_{\text{pub}}| = 0.000000$; max relative SE diff $= 0.000\%$)
- **Reproduction Notes:** Independent Python/R reproduction matches published headline estimates within Section 7.2 tolerances.

| Parameter / Quantity | Published Est. | Reproduced Est. | Abs. Diff | Published SE | Reproduced SE | Rel. SE Diff | Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| country=Yes | 0.0059 | 0.0059 | 0.00000 | 0.0157 | 0.0157 | 0.00% | Published Stata .smcl log for Figure 4 OLS (7 dec) |
| sector=Yes | 0.0454 | 0.0454 | 0.00000 | 0.0157 | 0.0157 | 0.00% | Published Stata .smcl log for Figure 4 OLS (7 dec) |
| project=Yes | 0.0102 | 0.0102 | 0.00000 | 0.0157 | 0.0157 | 0.00% | Published Stata .smcl log for Figure 4 OLS (7 dec) |
| own_area=Yes | 0.0803 | 0.0803 | 0.00000 | 0.0157 | 0.0157 | 0.00% | Published Stata .smcl log for Figure 4 OLS (7 dec) |
| length=3 years | 0.1811 | 0.1811 | 0.00000 | 0.0157 | 0.0157 | 0.00% | Published Stata .smcl log for Figure 4 OLS (7 dec) |
| source=Private foundation | -0.0330 | -0.0330 | 0.00000 | 0.0157 | 0.0157 | 0.00% | Published Stata .smcl log for Figure 4 OLS (7 dec) |

## 4. Original Authors' Subgroup Heterogeneity Analysis (for A5 Task 6)
- **Reported in Paper/Appendix:** `true`
- **Preserved `mod_*` Columns in `harmonized.parquet`:** `none`
- **Summary of Authors' Subgroup Tests & Conclusions:** Appendix & .do script examine heterogeneity across IO types, staff seniority, and funding role; main forced-choice model includes IO fixed effects (`io_fe` preserved in `sample_stratum`). Note authors' Figure 4 OLS used classical unclustered OLS SEs (`reg choicevar_clean ... i.io_fe`).

## 5. Licensing, PII Audit & Harmonization Integrity Sign-Off
- **Automated & Manual PII Audit:** **PASSED** (`pii_check_passed = true`). Zero direct identifiers (names, emails, IPs, GPS coordinates, platform worker IDs) or elite quasi-identifiers retained. Raw respondent IDs replaced with synthetic sequential keys (`resp_00001`–`resp_00280`).
- **Blinding Attestation:** Strictly blinded to $C$, $\hat\sigma_\tau^2$, heterogeneity test $p$-values, and clustered-to-HC2 SE ratios throughout screening, reproduction, and harmonization.
- **Harmonized Artifact:** `data/heinzel2026_jop/harmonized.parquet` (SHA-256: `61b3cb65cf2e815e2a514240f70407582efb35595f6d3d2b0139771af56bc635`)
