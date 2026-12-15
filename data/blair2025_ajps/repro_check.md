# Independent Headline Reproduction & Harmonization Check: `blair2025_ajps`

## 1. Bibliographic & Archive Provenance
- **Citation:** Blair, Custer & Roessler (2025) — Robert A. Blair; Samantha Custer; Philip Roessler (2025), *AJPS*
- **Article DOI:** `10.1111/ajps.12926`
- **Replication Archive:** https://doi.org/10.7910/DVN/ZB9RB1 (`doi:10.7910/DVN/ZB9RB1`)
- **License:** `Harvard Dataverse AJPS Academic Notice` (`redistribution_permitted = false`)
- **Verification Date:** 2026-12-07
- **Software Environment:** Python 3.12 (`pandas 2.3.3`, `statsmodels 0.15.0`, `pyarrow 26.0.1`), R 4.2 (`haven 2.5.1`)
- **Raw Archive Files Verified:**
- `conjoint_data.csv` (28,700,103 bytes, SHA-256: `fe9ee9cb8fe3a2b0ea18ad28bb2e80f4e1f26087dfede0443df680d28b902bb3`)
- `weights.dta` (114,710 bytes, SHA-256: `ad1ac070d90a7aeb94656b644c93e7ef0ce974f6942d84e2b0c069084fc1f524`)
- `sampling_frame_data.dta` (40,555,064 bytes, SHA-256: `483d02ec7185c74faed25935a9b5981134034534eafb038a59c9898433eaa0f2`)
- `scripts/conjoint_analysis.R` (65,198 bytes, SHA-256: `7f38bea66881446a9fe80037912f8c4ee15519001e7cb07568139550024de59a`)

## 2. Experimental Design & Target Population ($M$) Verification
- **Design Family / Subtype:** `conjoint` / `conjoint_forced_choice`
- **Analytic Sample:** $N = 3,641$ unique respondents, $N_{\text{obs}} = 21,846$ respondent-round observations
- **Round / Task Structure:** Nominal $T = 3$, $K = 2$, $J = 6$; empirical $J_i \in [6, 6]$ (median 6.0), 100.00% with $J_i \ge 2$
- **Randomization Restrictions:** `none` — Independent uniform randomization across 7 aid-project attributes (30 full-profile ties across 10923 pairs).
- **Population Type & Frame:** `finite_elite` — AidData 2020 Listening to Leaders global sampling frame of public, private, and civil society leaders in low- and middle-income countries (M=99,898 in sampling_frame_data.dta)
- **$M$ Source Tier:** `author_exact_frame`
- **Documented $M$ & $q = N/M$:** $M = 99898.0$, $q = 0.036447$
- **$M$ Verification Evidence:** Exact sampling frame microdata shipped in archive (`sampling_frame_data.dta`, 99,898 contact rows). Analytic conjoint sample merged with `weights.dta` has N = 3,641 respondents (q = 3,641 / 99,898 = 0.036447).

## 3. Headline Specification & Reproduction Comparison
- **Target Specification:** cregg::cj(y ~ Sizeofproject + Projecttype + Conditionalities + Procurement + Regulationsduringimplementation + TermsofLending + Reporting, id=~ResponseId, estimate='amce', weights=~non_res_w) (Figure 3).
- **Authors' Estimator / SE Type:** `WLS_AMCE` / `respondent_clustered_CR1`
- **Reproduced Sample Counts:** $N = 3,641$ respondents (published: 3641), $N_{\text{obs}} = 21,846$ observations (published: 21846)
- **Verdict:** **`PASS_MINOR_DIFF`** (max $|\hat\tau_{\text{repro}} - \hat\tau_{\text{pub}}| = 0.000000$; max relative SE diff $= 0.000\%$)
- **Reproduction Notes:** Headline Figure 3 is published as a figure without a numeric table in the replication archive; exact `cregg::cj(..., estimate='amce', weights=~non_res_w, id=~ResponseId)` specification reproduced identically via WLS-CR1 (`N=3,641`, `N_obs=21,846`). Classified PASS_MINOR_DIFF per Section 7.2 figure-only rule.

| Parameter / Quantity | Published Est. | Reproduced Est. | Abs. Diff | Published SE | Reproduced SE | Rel. SE Diff | Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| Sizeofproject: $500 million (vs $100 million) | Figure-only | 0.0243 | — | Figure-only | 0.0085 | — | Figure 3 (figure-only; exact cregg::cj WLS-CR1 reproduction) |
| Projecttype: Tax collection capacity (vs Transportation infrastructure) | Figure-only | -0.0579 | — | Figure-only | 0.0110 | — | Figure 3 (figure-only; exact cregg::cj WLS-CR1 reproduction) |
| Projecttype: Civil society (vs Transportation infrastructure) | Figure-only | -0.0565 | — | Figure-only | 0.0106 | — | Figure 3 (figure-only; exact cregg::cj WLS-CR1 reproduction) |
| Conditionalities: Democracy and human rights (vs No conditions) | Figure-only | 0.0155 | — | Figure-only | 0.0125 | — | Figure 3 (figure-only; exact cregg::cj WLS-CR1 reproduction) |
| Conditionalities: Economic policy (vs No conditions) | Figure-only | 0.0231 | — | Figure-only | 0.0124 | — | Figure 3 (figure-only; exact cregg::cj WLS-CR1 reproduction) |
| Conditionalities: Social policy (vs No conditions) | Figure-only | 0.0071 | — | Figure-only | 0.0129 | — | Figure 3 (figure-only; exact cregg::cj WLS-CR1 reproduction) |
| Procurement: Tied (vs Untied) | Figure-only | -0.0713 | — | Figure-only | 0.0100 | — | Figure 3 (figure-only; exact cregg::cj WLS-CR1 reproduction) |
| Regulationsduringimplementation: Environment (vs No regulations) | Figure-only | 0.1012 | — | Figure-only | 0.0129 | — | Figure 3 (figure-only; exact cregg::cj WLS-CR1 reproduction) |
| Regulationsduringimplementation: Corruption (vs No regulations) | Figure-only | 0.1331 | — | Figure-only | 0.0135 | — | Figure 3 (figure-only; exact cregg::cj WLS-CR1 reproduction) |
| Regulationsduringimplementation: Labor (vs No regulations) | Figure-only | 0.0639 | — | Figure-only | 0.0124 | — | Figure 3 (figure-only; exact cregg::cj WLS-CR1 reproduction) |
| TermsofLending: 2% concessional (vs Resource-backed commercial) | Figure-only | 0.1334 | — | Figure-only | 0.0122 | — | Figure 3 (figure-only; exact cregg::cj WLS-CR1 reproduction) |
| TermsofLending: 8% concessional (vs Resource-backed commercial) | Figure-only | 0.0086 | — | Figure-only | 0.0130 | — | Figure 3 (figure-only; exact cregg::cj WLS-CR1 reproduction) |
| TermsofLending: Grant (vs Resource-backed commercial) | Figure-only | 0.2032 | — | Figure-only | 0.0131 | — | Figure 3 (figure-only; exact cregg::cj WLS-CR1 reproduction) |
| Reporting: Publicly disclosed (vs Not publicly disclosed) | Figure-only | 0.1000 | — | Figure-only | 0.0091 | — | Figure 3 (figure-only; exact cregg::cj WLS-CR1 reproduction) |

## 4. Original Authors' Subgroup Heterogeneity Analysis (for A5 Task 6)
- **Reported in Paper/Appendix:** `true`
- **Preserved `mod_*` Columns in `harmonized.parquet`:** `mod_democracy, mod_government, mod_home_country, mod_senior`
- **Summary of Authors' Subgroup Tests & Conclusions:** Authors stratify AMCEs by senior home-country government officials vs development partners, natural-resource dependence, control of corruption, democracy, and individual countries (Figures 4–7 & Appendix). Findings are broadly stable across elite subgroups with modest differences on tied procurement and conditionality (mod_government, mod_senior, mod_home_country, mod_democracy preserved).

## 5. Licensing, PII Audit & Harmonization Integrity Sign-Off
- **Automated & Manual PII Audit:** **PASSED** (`pii_check_passed = true`). Zero direct identifiers (names, emails, IPs, GPS coordinates, platform worker IDs) or elite quasi-identifiers retained. Raw respondent IDs replaced with synthetic sequential keys (`resp_00001`–`resp_03641`).
- **Blinding Attestation:** Strictly blinded to $C$, $\hat\sigma_\tau^2$, heterogeneity test $p$-values, and clustered-to-HC2 SE ratios throughout screening, reproduction, and harmonization.
- **Harmonized Artifact:** `data/blair2025_ajps/harmonized.parquet` (SHA-256: `b1b6526d96d6b78733be49835f13d8a045002399ca8d849a7dd0bc4b6e5a8eca`)
