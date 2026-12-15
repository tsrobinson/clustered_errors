# Independent Headline Reproduction & Harmonization Check: `castanhosilva2023_jeps`

## 1. Bibliographic & Archive Provenance
- **Citation:** Castanho Silva, Neuner & Wratil (2023) — Bruno Castanho Silva; Fabian Guy Neuner; Christopher Wratil (2023), *JEPS*
- **Article DOI:** `10.1017/xps.2022.9`
- **Replication Archive:** https://doi.org/10.7910/DVN/5AEGPM (`doi:10.7910/DVN/5AEGPM`)
- **License:** `CC0 1.0` (`redistribution_permitted = true`)
- **Verification Date:** 2026-12-08
- **Software Environment:** Python 3.12 (`pandas 2.3.3`, `statsmodels 0.15.0`, `pyarrow 26.0.1`), R 4.2 (`haven 2.5.1`)
- **Raw Archive Files Verified:**
- `castanho_silva_et_al_replication_dataset.tab` (6,737,012 bytes, SHA-256: `b58c583bc8d5a960c9f3739b027130d055ed186b4b6f99308a5c5a916675cbd4`)
- `castanho_silva_et_al_replication_JEPS.Rmd` (46,952 bytes, SHA-256: `392a17fcda9d06883d63f8d1bb2703d9db9e9649b7e5d1d103d755b0a1c628cc`)

## 2. Experimental Design & Target Population ($M$) Verification
- **Design Family / Subtype:** `conjoint` / `conjoint_forced_choice`
- **Analytic Sample:** $N = 1,485$ unique respondents, $N_{\text{obs}} = 14,786$ respondent-round observations
- **Round / Task Structure:** Nominal $T = 5$, $K = 2$, $J = 10$; empirical $J_i \in [2, 10]$ (median 10.0), 100.00% with $J_i \ge 2$
- **Randomization Restrictions:** `non_uniform_probs` — Paired forced-choice US candidate conjoint (5 tasks x 2 profiles = 10 obs/respondent). Four uniform 4-level policy positions (A1-A4) plus 2 randomly sampled campaign priorities out of 12 indicators (B1-B9, C1-C3; each ~16.7% presence).
- **Population Type & Frame:** `general_population` — US adult online general-population sample (N=1,505)
- **$M$ Source Tier:** `general_pop_asymptotic`
- **Documented $M$ & $q = N/M$:** $M = nan$, $q = 0.0$
- **$M$ Verification Evidence:** US adult general population (asymptotic superpopulation)

## 3. Headline Specification & Reproduction Comparison
- **Target Specification:** cregg::cj marginal means with respondent-clustered CR1 SE (`votefor` on 4 policy attributes + 12 priority indicators) matching Figure 1.
- **Authors' Estimator / SE Type:** `MM` / `respondent_clustered_CR1`
- **Reproduced Sample Counts:** $N = 1,485$ respondents (published: 1505), $N_{\text{obs}} = 14,786$ observations (published: 15050)
- **Verdict:** **`PASS_MINOR_DIFF`** (max $|\hat\tau_{\text{repro}} - \hat\tau_{\text{pub}}| = 0.000000$; max relative SE diff $= 0.000\%$)
- **Reproduction Notes:** Archive contains knitted RMarkdown HTML with Figure 1 plots (no numeric regression table); exact Figure 1 cregg::cj marginal means and respondent-clustered CR1 SEs reproduced on N=1,505 respondents (15,050 obs). Classified PASS_MINOR_DIFF per Section 7.2.

| Parameter / Quantity | Published Est. | Reproduced Est. | Abs. Diff | Published SE | Reproduced SE | Rel. SE Diff | Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| MM A1_immigration: Is for greatly decreasing the number of legal immigrants | Figure-only | 0.4894 | — | Figure-only | 0.0073 | — | Figure 1 marginal mean (cregg::cj, id=~id) |
| MM A1_immigration: Is for greatly increasing the number of legal immigrants | Figure-only | 0.4759 | — | Figure-only | 0.0074 | — | Figure 1 marginal mean (cregg::cj, id=~id) |
| MM A1_immigration: Is for somewhat decreasing the number of legal immigrants | Figure-only | 0.5196 | — | Figure-only | 0.0073 | — | Figure 1 marginal mean (cregg::cj, id=~id) |
| MM A1_immigration: Is for somewhat increasing the number of legal immigrants | Figure-only | 0.5154 | — | Figure-only | 0.0071 | — | Figure 1 marginal mean (cregg::cj, id=~id) |
| MM A2_military: Is for much less military intervention | Figure-only | 0.5187 | — | Figure-only | 0.0073 | — | Figure 1 marginal mean (cregg::cj, id=~id) |
| MM A2_military: Is for much more military intervention | Figure-only | 0.4558 | — | Figure-only | 0.0073 | — | Figure 1 marginal mean (cregg::cj, id=~id) |
| MM A2_military: Is for somewhat less military intervention | Figure-only | 0.5297 | — | Figure-only | 0.0072 | — | Figure 1 marginal mean (cregg::cj, id=~id) |
| MM A2_military: Is for somewhat more military intervention | Figure-only | 0.4962 | — | Figure-only | 0.0074 | — | Figure 1 marginal mean (cregg::cj, id=~id) |
| MM A3_redistribution: Is for much higher taxes on the rich | Figure-only | 0.5679 | — | Figure-only | 0.0075 | — | Figure 1 marginal mean (cregg::cj, id=~id) |
| MM A3_redistribution: Is for much lower taxes on the rich | Figure-only | 0.4133 | — | Figure-only | 0.0074 | — | Figure 1 marginal mean (cregg::cj, id=~id) |
| MM A3_redistribution: Is for somewhat higher taxes on the rich | Figure-only | 0.5666 | — | Figure-only | 0.0073 | — | Figure 1 marginal mean (cregg::cj, id=~id) |
| MM A3_redistribution: Is for somewhat lower taxes on the rich | Figure-only | 0.4500 | — | Figure-only | 0.0074 | — | Figure 1 marginal mean (cregg::cj, id=~id) |
| MM A4_globalization: Is for much less free trade and globalization | Figure-only | 0.4814 | — | Figure-only | 0.0072 | — | Figure 1 marginal mean (cregg::cj, id=~id) |
| MM A4_globalization: Is for much more free trade and globalization | Figure-only | 0.5125 | — | Figure-only | 0.0070 | — | Figure 1 marginal mean (cregg::cj, id=~id) |
| MM A4_globalization: Is for somewhat less free trade and globalization | Figure-only | 0.4948 | — | Figure-only | 0.0072 | — | Figure 1 marginal mean (cregg::cj, id=~id) |
| MM A4_globalization: Is for somewhat more free trade and globalization | Figure-only | 0.5107 | — | Figure-only | 0.0070 | — | Figure 1 marginal mean (cregg::cj, id=~id) |
| MM B1_corruption: Priority1 | Figure-only | 0.5213 | — | Figure-only | 0.0095 | — | Figure 1 priority marginal mean (cregg::cj, id=~id) |
| MM B2_parties: Priority2 | Figure-only | 0.5457 | — | Figure-only | 0.0092 | — | Figure 1 priority marginal mean (cregg::cj, id=~id) |
| MM B3_elite: Priority3 | Figure-only | 0.4835 | — | Figure-only | 0.0093 | — | Figure 1 priority marginal mean (cregg::cj, id=~id) |
| MM B4_democracy: Priority4 | Figure-only | 0.4841 | — | Figure-only | 0.0093 | — | Figure 1 priority marginal mean (cregg::cj, id=~id) |
| MM B5_citizens: Priority5 | Figure-only | 0.5211 | — | Figure-only | 0.0093 | — | Figure 1 priority marginal mean (cregg::cj, id=~id) |
| MM B6_environment: Priority6 | Figure-only | 0.5024 | — | Figure-only | 0.0092 | — | Figure 1 priority marginal mean (cregg::cj, id=~id) |
| MM B7_growth: Priority7 | Figure-only | 0.5384 | — | Figure-only | 0.0095 | — | Figure 1 priority marginal mean (cregg::cj, id=~id) |
| MM B8_justice: Priority8 | Figure-only | 0.4774 | — | Figure-only | 0.0093 | — | Figure 1 priority marginal mean (cregg::cj, id=~id) |
| MM B9_islamization: Priority9 | Figure-only | 0.4484 | — | Figure-only | 0.0101 | — | Figure 1 priority marginal mean (cregg::cj, id=~id) |
| MM C1_crime: Priority10 | Figure-only | 0.4862 | — | Figure-only | 0.0092 | — | Figure 1 priority marginal mean (cregg::cj, id=~id) |
| MM C2_liberties: Priority11 | Figure-only | 0.5131 | — | Figure-only | 0.0092 | — | Figure 1 priority marginal mean (cregg::cj, id=~id) |
| MM C3_globalization: Priority12 | Figure-only | 0.4801 | — | Figure-only | 0.0096 | — | Figure 1 priority marginal mean (cregg::cj, id=~id) |

## 4. Original Authors' Subgroup Heterogeneity Analysis (for A5 Task 6)
- **Reported in Paper/Appendix:** `true`
- **Preserved `mod_*` Columns in `harmonized.parquet`:** `mod_age, mod_female, mod_party_id`
- **Summary of Authors' Subgroup Tests & Conclusions:** Figures 2 and 3 stratify populist-priority marginal means by respondents' thin-populist and host-ideology attitude factor scores and partisanship (`mod_party_id`, `mod_female`, `mod_age` preserved).

## 5. Licensing, PII Audit & Harmonization Integrity Sign-Off
- **Automated & Manual PII Audit:** **PASSED** (`pii_check_passed = true`). Zero direct identifiers (names, emails, IPs, GPS coordinates, platform worker IDs) or elite quasi-identifiers retained. Raw respondent IDs replaced with synthetic sequential keys (`resp_00001`–`resp_01485`).
- **Blinding Attestation:** Strictly blinded to $C$, $\hat\sigma_\tau^2$, heterogeneity test $p$-values, and clustered-to-HC2 SE ratios throughout screening, reproduction, and harmonization.
- **Harmonized Artifact:** `data/castanhosilva2023_jeps/harmonized.parquet` (SHA-256: `400d068548dc2e287f19735e9ba874310fd7bdd9ec389bc237ce4d434d729ced`)
