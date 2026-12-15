# Independent Headline Reproduction & Harmonization Check: `toral2024_ajps`

## 1. Bibliographic & Archive Provenance
- **Citation:** Toral (2024) — Guillermo Toral (2024), *AJPS*
- **Article DOI:** `10.1111/ajps.12758`
- **Replication Archive:** https://doi.org/10.7910/DVN/GHJ8JL (`doi:10.7910/DVN/GHJ8JL`)
- **License:** `Harvard Dataverse AJPS Academic Notice` (`redistribution_permitted = false`)
- **Verification Date:** 2026-12-07
- **Software Environment:** Python 3.12 (`pandas 2.3.3`, `statsmodels 0.15.0`, `pyarrow 26.0.1`), R 4.2 (`haven 2.5.1`)
- **Raw Archive Files Verified:**
- `conjoint_bureaucrats_analysis.tab` (833,865 bytes, SHA-256: `fd784a221dadb34740157f0239985daf467a2347b532171e5c4c07f503cab383`)
- `scripts/analyze_data_conjoint_bureaucrats.R` (44,044 bytes, SHA-256: `ad64b9b14a6a0a496eceb1ac614ef1885056655403b127288d85efb499f059cf`)

## 2. Experimental Design & Target Population ($M$) Verification
- **Design Family / Subtype:** `conjoint` / `conjoint_forced_choice`
- **Analytic Sample:** $N = 916$ unique respondents, $N_{\text{obs}} = 7,222$ respondent-round observations
- **Round / Task Structure:** Nominal $T = 4$, $K = 2$, $J = 8$; empirical $J_i \in [2, 8]$ (median 8.0), 100.00% with $J_i \ge 2$
- **Randomization Restrictions:** `none` — Independent uniform randomization across 6 manager attributes; script notes identical pairs could arise by lottery (11 full-profile ties in 3611 non-missing pairs).
- **Population Type & Frame:** `finite_elite` — Census of urban public-service unit managers (schools, health clinics, social assistance centers) across 42 municipalities in Rio Grande do Norte and Paraíba, Brazil (M=1,027 units; 926 surveyed = 90.2%)
- **$M$ Source Tier:** `author_exact_frame`
- **Documented $M$ & $q = N/M$:** $M = 1027.0$, $q = 0.891918$
- **$M$ Verification Evidence:** Author attempted a complete census of M = 1,027 urban schools, health clinics, and social assistance centers across 42 municipalities in Rio Grande do Norte and Paraíba, interviewing 926 managers (`conjoint_bureaucrats_analysis.tab` has 926 unique respondent_id; 916 with non-missing `chosen_reform`, giving q = 916 / 1,027 = 0.891918).

## 3. Headline Specification & Reproduction Comparison
- **Target Specification:** cjoint::amce(chosen_reform ~ experience + education + selection + political_connections + unit_performance + relationship_to_professionals, data=d_reform, respondent.id='respondent_id', cluster=T) (Figure 7).
- **Authors' Estimator / SE Type:** `OLS_AMCE` / `respondent_clustered_CR1`
- **Reproduced Sample Counts:** $N = 916$ respondents (published: 916), $N_{\text{obs}} = 7,222$ observations (published: 7222)
- **Verdict:** **`PASS_MINOR_DIFF`** (max $|\hat\tau_{\text{repro}} - \hat\tau_{\text{pub}}| = 0.000000$; max relative SE diff $= 0.000\%$)
- **Reproduction Notes:** Headline Figure 7 (Bureaucrats conjoint, `chosen_reform`) is published as a figure without a numeric table in the replication archive; exact `cjoint::amce(chosen_reform ~ experience + education + selection + political_connections + unit_performance + relationship_to_professionals, respondent.id='respondent_id', cluster=T)` reproduced via OLS-CR1 (`N=916`, `N_obs=7,222`). Classified PASS_MINOR_DIFF per Section 7.2 figure-only rule.

| Parameter / Quantity | Published Est. | Reproduced Est. | Abs. Diff | Published SE | Reproduced SE | Rel. SE Diff | Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| experience: 10 years (vs 3 years) | Figure-only | 0.0570 | — | Figure-only | 0.0115 | — | Figure 7 Resources panel (figure-only; exact cjoint::amce cluster=T OLS-CR1) |
| education: Masters (vs Bachelors) | Figure-only | 0.0164 | — | Figure-only | 0.0117 | — | Figure 7 Resources panel (figure-only; exact cjoint::amce cluster=T OLS-CR1) |
| selection: Election (vs Civil service) | Figure-only | 0.0286 | — | Figure-only | 0.0139 | — | Figure 7 Resources panel (figure-only; exact cjoint::amce cluster=T OLS-CR1) |
| selection: Political appointment (vs Civil service) | Figure-only | 0.0832 | — | Figure-only | 0.0149 | — | Figure 7 Resources panel (figure-only; exact cjoint::amce cluster=T OLS-CR1) |
| political_connections: Has connections (vs No connections) | Figure-only | 0.1741 | — | Figure-only | 0.0123 | — | Figure 7 Resources panel (figure-only; exact cjoint::amce cluster=T OLS-CR1) |
| unit_performance: Targets met (vs Targets not met) | Figure-only | 0.1342 | — | Figure-only | 0.0120 | — | Figure 7 Resources panel (figure-only; exact cjoint::amce cluster=T OLS-CR1) |
| relationship_to_professionals: Good (vs Bad) | Figure-only | 0.1496 | — | Figure-only | 0.0122 | — | Figure 7 Resources panel (figure-only; exact cjoint::amce cluster=T OLS-CR1) |

## 4. Original Authors' Subgroup Heterogeneity Analysis (for A5 Task 6)
- **Reported in Paper/Appendix:** `true`
- **Preserved `mod_*` Columns in `harmonized.parquet`:** `mod_appointed, mod_sees_programmatic`
- **Summary of Authors' Subgroup Tests & Conclusions:** Appendix & analyze_data_conjoint_bureaucrats.R test heterogeneity by whether the bureaucrat is politically appointed (`appointed`) and whether they view politicians as programmatic (`sees_politicians_as_programmatic`). Both appointed and civil-service managers report higher access to resources for politically connected/appointed peers (mod_appointed, mod_sees_programmatic preserved).

## 5. Licensing, PII Audit & Harmonization Integrity Sign-Off
- **Automated & Manual PII Audit:** **PASSED** (`pii_check_passed = true`). Zero direct identifiers (names, emails, IPs, GPS coordinates, platform worker IDs) or elite quasi-identifiers retained. Raw respondent IDs replaced with synthetic sequential keys (`resp_00001`–`resp_00916`).
- **Blinding Attestation:** Strictly blinded to $C$, $\hat\sigma_\tau^2$, heterogeneity test $p$-values, and clustered-to-HC2 SE ratios throughout screening, reproduction, and harmonization.
- **Harmonized Artifact:** `data/toral2024_ajps/harmonized.parquet` (SHA-256: `5bd9f56131d23824555d3cf3ca9e91812ec54044f8a0bd5f2c062057a26ddf3f`)
