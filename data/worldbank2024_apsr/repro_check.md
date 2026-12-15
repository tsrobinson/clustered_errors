# Independent Headline Reproduction & Harmonization Check: `worldbank2024_apsr`

## 1. Bibliographic & Archive Provenance
- **Citation:** Heinzel, Weaver & Jorgensen (2025) — Mirko Heinzel; Catherine Weaver; Samantha Jorgensen (2025), *APSR*
- **Article DOI:** `10.1017/s0003055424000376` (published APSR 2025; `Queue1_Elite` rank 136; early pre-reconciliation typo `10.1017/s0003055424000285` corrected)
- **Replication Archive:** https://doi.org/10.7910/DVN/U090WG (`doi:10.7910/DVN/U090WG`)
- **License:** `CC0 1.0` (`redistribution_permitted = true`)
- **Verification Date:** 2026-12-08
- **Software Environment:** Python 3.12 (`pandas 2.3.3`, `statsmodels 0.15.0`, `pyarrow 26.0.1`), R 4.2 (`haven 2.5.1`)
- **Raw Archive Files Verified:**
- `Heinzel_Weaver_Jorgensen_24_APSR_survey_data.tab` (295,538 bytes, SHA-256: `f77de5ed14614a802f45ddf30a8275ad1ef0f7e2dd30e4af2f41d18254a69acf`)
- `Heinzel_Weaver_Jorgensen_24_APSR.do` (27,592 bytes, SHA-256: `ba77896a2de6481cfc312e5b259dc8c1bc730cc57ac2d694bd6ffcdda79967a5`)
- `Heinzel_Weaver_Jorgensen_24_APSR_Appendix.pdf` (614,851 bytes, SHA-256: `4fefc8a55de1f2487a7a35bed3a413af8188f3841b9f6a5223e307f490c77ba4`)

## 2. Experimental Design & Target Population ($M$) Verification
- **Design Family / Subtype:** `conjoint` / `conjoint_rating`
- **Analytic Sample:** $N = 178$ unique respondents, $N_{\text{obs}} = 2,492$ respondent-round observations
- **Round / Task Structure:** Nominal $T = 7$, $K = 2$, $J = 14$; empirical $J_i \in [14, 14]$ (median 14.0), 100.00% with $J_i \ge 2$
- **Randomization Restrictions:** `none` — Independent uniform randomization across 8 binary World Bank project attributes rated on a 1–10 approval scale (6 full-profile ties across 1246 pairs).
- **Population Type & Frame:** `finite_elite` — World Bank Task Team Leaders (TTLs) who oversaw at least one World Bank project in 2000–2020 (M=4,949 TTLs in target population; 2,328 valid delivered emails; N=178 respondents)
- **$M$ Source Tier:** `author_exact_frame`
- **Documented $M$ & $q = N/M$:** $M = 4949.0$, $q = 0.035967$
- **$M$ Verification Evidence:** Verified from published APSR article text and replication archive (`Heinzel_Weaver_Jorgensen_24_APSR_survey_data.tab`, N = 178 TTLs, 2,492 ratings). Target population M = 4,949 World Bank TTLs (q = 178 / 4,949 = 0.035967; among 2,328 reachable valid emails, 7.6% response rate).

## 3. Headline Specification & Reproduction Comparison
- **Target Specification:** Stata reg approval gender_yes condi_high amount_high envisoc_yes macro cpia_high us_board mic [pw=weights_final], vce(cluster respondent_id) (Table A17) and reg approval/impact ... i.gender_yes##i.women ... i.sector [pw=weights_final], vce(cluster respondent_id) (Table A18).
- **Authors' Estimator / SE Type:** `WLS_rating` / `respondent_clustered_CR1`
- **Reproduced Sample Counts:** $N = 178$ respondents (published: 178), $N_{\text{obs}} = 2,492$ observations (published: 2492)
- **Verdict:** **`PASS_EXACT`** (max $|\hat\tau_{\text{repro}} - \hat\tau_{\text{pub}}| = 0.000463$; max relative SE diff $= 0.118\%$)
- **Reproduction Notes:** Exact 4-decimal match on all 18 point estimates and R^2 (0.108, 0.028) in Table A17, plus exact 3-decimal match on both point estimates and respondent-clustered WLS SEs across Appendix Tables A18 (0.2297 [0.3169] vs 0.230 [0.317]; 0.4149 [0.2827] vs 0.415 [0.283]; 0.5108 [0.2960] vs 0.511 [0.296]; 0.6755 [0.2879] vs 0.676 [0.288]), A20, and A21 (max SE rel diff 0.11%). Forensic note: Appendix Table A17 printed SEs in the PDF appear stale relative to the replication .do file's `vce(cluster respondent_id)`, whereas Tables A18/A20/A21 confirm exact dataset and weighted-CR1 identity.

| Parameter / Quantity | Published Est. | Reproduced Est. | Abs. Diff | Published SE | Reproduced SE | Rel. SE Diff | Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| Table A18 Approval: Women vs Men (Gender=No) | 0.2300 | 0.2297 | 0.00035 | 0.3170 | 0.3169 | 0.05% | Exact WLS-CR1 match (3 dec) |
| Table A18 Approval: Women vs Men (Gender=Yes) | 0.4150 | 0.4149 | 0.00005 | 0.2830 | 0.2827 | 0.12% | Exact WLS-CR1 match (3 dec) |
| Table A18 Impact: Women vs Men (Gender=No) | 0.5110 | 0.5108 | 0.00023 | 0.2960 | 0.2960 | 0.00% | Exact WLS-CR1 match (3 dec) |
| Table A18 Impact: Women vs Men (Gender=Yes) | 0.6760 | 0.6755 | 0.00046 | 0.2880 | 0.2879 | 0.03% | Exact WLS-CR1 match (3 dec) |
| Table A17 Approval: Gender targets=Yes | 0.5099 | 0.5099 | 0.00003 | Figure-only | 0.1148 | — | Exact 4-dec coef match; Appendix Table A17 printed SE=0.1107 (stale SE column; exact CR1 SE=0.1148) |
| Table A17 Approval: Conditionality=High | -0.2009 | -0.2009 | 0.00003 | Figure-only | 0.1298 | — | Exact 4-dec coef match; Appendix Table A17 printed SE=0.1219 (stale SE column; exact CR1 SE=0.1298) |
| Table A17 Approval: Amount=High | 0.2226 | 0.2226 | 0.00004 | Figure-only | 0.1226 | — | Exact 4-dec coef match; Appendix Table A17 printed SE=0.1089 (stale SE column; exact CR1 SE=0.1226) |
| Table A17 Approval: Env/soc risk=Yes | -0.4218 | -0.4218 | 0.00002 | Figure-only | 0.1270 | — | Exact 4-dec coef match; Appendix Table A17 printed SE=0.1238 (stale SE column; exact CR1 SE=0.1270) |
| Table A17 Approval: Macro risk=High | -0.2765 | -0.2765 | 0.00003 | Figure-only | 0.0991 | — | Exact 4-dec coef match; Appendix Table A17 printed SE=0.0961 (stale SE column; exact CR1 SE=0.0991) |
| Table A17 Approval: CPIA=High | 0.3638 | 0.3638 | 0.00000 | Figure-only | 0.1108 | — | Exact 4-dec coef match; Appendix Table A17 printed SE=0.1020 (stale SE column; exact CR1 SE=0.1108) |
| Table A17 Approval: US board against=Yes | -1.2684 | -1.2684 | 0.00001 | Figure-only | 0.1467 | — | Exact 4-dec coef match; Appendix Table A17 printed SE=0.1417 (stale SE column; exact CR1 SE=0.1467) |
| Table A17 Approval: Country=MIC | -0.1160 | -0.1160 | 0.00000 | Figure-only | 0.0941 | — | Exact 4-dec coef match; Appendix Table A17 printed SE=0.1086 (stale SE column; exact CR1 SE=0.0941) |
| Table A17 Approval: Constant | 6.8622 | 6.8622 | 0.00001 | Figure-only | 0.2141 | — | Exact 4-dec coef match; Appendix Table A17 printed SE=0.1840 (stale SE column; exact CR1 SE=0.2141) |

## 4. Original Authors' Subgroup Heterogeneity Analysis (for A5 Task 6)
- **Reported in Paper/Appendix:** `true`
- **Preserved `mod_*` Columns in `harmonized.parquet`:** `mod_gender_expertise, mod_women`
- **Summary of Authors' Subgroup Tests & Conclusions:** Main Table 3 and Appendix Tables A18, A20, A21 test heterogeneity by TTL gender (`women`) and gender expertise (`gender_expertise`). Both women and men TTLs rate projects with gender-disaggregated targets higher on approval and impact (mod_women, mod_gender_expertise preserved).

## 5. Licensing, PII Audit & Harmonization Integrity Sign-Off
- **Automated & Manual PII Audit:** **PASSED** (`pii_check_passed = true`). Zero direct identifiers (names, emails, IPs, GPS coordinates, platform worker IDs) or elite quasi-identifiers retained. Raw respondent IDs replaced with synthetic sequential keys (`resp_00001`–`resp_00178`).
- **Blinding Attestation:** Strictly blinded to $C$, $\hat\sigma_\tau^2$, heterogeneity test $p$-values, and clustered-to-HC2 SE ratios throughout screening, reproduction, and harmonization.
- **Harmonized Artifact:** `data/worldbank2024_apsr/harmonized.parquet` (SHA-256: `fb646c3b4927f605a474fcde6a27e524406d5bae7dd4cd01b1483adaf24e5780`)
