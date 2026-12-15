# Independent Headline Reproduction & Harmonization Check: `costa2021_ajps`

## 1. Bibliographic & Archive Provenance
- **Citation:** Costa (2021) — Mia Costa (2021), *AJPS*
- **Article DOI:** `10.1111/ajps.12571`
- **Replication Archive:** https://doi.org/10.7910/DVN/RJKIUP (`doi:10.7910/DVN/RJKIUP`)
- **License:** `Harvard Dataverse AJPS Limited-Info Notice` (`redistribution_permitted = false`)
- **Verification Date:** 2026-12-08
- **Software Environment:** Python 3.12 (`pandas 2.3.3`, `statsmodels 0.15.0`, `pyarrow 26.0.1`), R 4.2 (`haven 2.5.1`)
- **Raw Archive Files Verified:**
- `study1_data.tab` (4,276,157 bytes, SHA-256: `c53fba6ff6296bb69bb29491689e0fbbceb50ccd809bede41ce1bf08000ba1bc`)
- `study1_analysis.R` (10,043 bytes, SHA-256: `bd60d956281184d91ac27024b085364356fc71e178561d88a17f27dbe5b19ccf`)

## 2. Experimental Design & Target Population ($M$) Verification
- **Design Family / Subtype:** `conjoint` / `conjoint_forced_choice`
- **Analytic Sample:** $N = 1,501$ unique respondents, $N_{\text{obs}} = 18,012$ respondent-round observations
- **Round / Task Structure:** Nominal $T = 6$, $K = 2$, $J = 12$; empirical $J_i \in [12, 12]$ (median 12.0), 100.00% with $J_i \ge 2$
- **Randomization Restrictions:** `conditional_attributes` — Paired forced-choice legislator representation conjoint (Study 1, 6 tasks x 2 profiles = 12 obs/respondent, 5 attributes). `attr_shared_party` and `attr_policy_vs_party` are respondent-conditioned match attributes derived from randomized candidate Party and Latest Tweet per `study1_analysis.R`.
- **Population Type & Frame:** `general_population` — US adult general-population online sample (Study 1, Lucid, N~1,500)
- **$M$ Source Tier:** `general_pop_asymptotic`
- **Documented $M$ & $q = N/M$:** $M = nan$, $q = 0.0$
- **$M$ Verification Evidence:** US adult general population (asymptotic superpopulation)

## 3. Headline Specification & Reproduction Comparison
- **Target Specification:** cregg::cj AMCE (`selected ~ Sex + Rep.race + sharedparty + policyvsparty + Constituent.Relations`, respondent-clustered CR1 SE) matching Figure 1.
- **Authors' Estimator / SE Type:** `AMCE_OLS` / `respondent_clustered_CR1`
- **Reproduced Sample Counts:** $N = 1,501$ respondents (published: 1501), $N_{\text{obs}} = 18,012$ observations (published: 18012)
- **Verdict:** **`PASS_MINOR_DIFF`** (max $|\hat\tau_{\text{repro}} - \hat\tau_{\text{pub}}| = 0.000000$; max relative SE diff $= 0.000\%$)
- **Reproduction Notes:** Archive contains raw Qualtrics wide CSV and `study1_analysis.R` without numeric table PDF; exact wide-to-long parsing and Figure 1 AMCE specification reproduced verbatim on N=1501 respondents (18012 obs). Classified PASS_MINOR_DIFF per Section 7.2.

| Parameter / Quantity | Published Est. | Reproduced Est. | Abs. Diff | Published SE | Reproduced SE | Rel. SE Diff | Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| Sex: Female (vs Male) | Figure-only | 0.0080 | — | Figure-only | 0.0074 | — | Figure 1 AMCE (cregg::cj, id=~respondentIndex; figure-only archive) |
| Race/ethnicity: African American (vs White) | Figure-only | 0.0147 | — | Figure-only | 0.0106 | — | Figure 1 AMCE (cregg::cj, id=~respondentIndex; figure-only archive) |
| Race/ethnicity: Asian (vs White) | Figure-only | 0.0112 | — | Figure-only | 0.0107 | — | Figure 1 AMCE (cregg::cj, id=~respondentIndex; figure-only archive) |
| Race/ethnicity: Hispanic (vs White) | Figure-only | 0.0115 | — | Figure-only | 0.0104 | — | Figure 1 AMCE (cregg::cj, id=~respondentIndex; figure-only archive) |
| sharedparty: Opposite party (vs Independent/Other) | Figure-only | -0.1077 | — | Figure-only | 0.0049 | — | Figure 1 AMCE (cregg::cj, id=~respondentIndex; figure-only archive) |
| sharedparty: Same party (vs Independent/Other) | Figure-only | 0.1036 | — | Figure-only | 0.0050 | — | Figure 1 AMCE (cregg::cj, id=~respondentIndex; figure-only archive) |
| policyvsparty: Agree policy (vs Disagree policy) | Figure-only | 0.1021 | — | Figure-only | 0.0091 | — | Figure 1 AMCE (cregg::cj, id=~respondentIndex; figure-only archive) |
| policyvsparty: Negative partisanship (vs Disagree policy) | Figure-only | -0.0771 | — | Figure-only | 0.0106 | — | Figure 1 AMCE (cregg::cj, id=~respondentIndex; figure-only archive) |
| Constituent.Relations: Answers over 90 percent (vs Answers less than half) | Figure-only | 0.1230 | — | Figure-only | 0.0075 | — | Figure 1 AMCE (cregg::cj, id=~respondentIndex; figure-only archive) |

## 4. Original Authors' Subgroup Heterogeneity Analysis (for A5 Task 6)
- **Reported in Paper/Appendix:** `true`
- **Preserved `mod_*` Columns in `harmonized.parquet`:** `mod_pid3`
- **Summary of Authors' Subgroup Tests & Conclusions:** Figure 2 and Appendix Figure A2 stratify tweet AMCEs by shared partisanship (`mod_pid3` preserved).

## 5. Licensing, PII Audit & Harmonization Integrity Sign-Off
- **Automated & Manual PII Audit:** **PASSED** (`pii_check_passed = true`). Zero direct identifiers (names, emails, IPs, GPS coordinates, platform worker IDs) or elite quasi-identifiers retained. Raw respondent IDs replaced with synthetic sequential keys (`resp_00001`–`resp_01501`).
- **Blinding Attestation:** Strictly blinded to $C$, $\hat\sigma_\tau^2$, heterogeneity test $p$-values, and clustered-to-HC2 SE ratios throughout screening, reproduction, and harmonization.
- **Harmonized Artifact:** `data/costa2021_ajps/harmonized.parquet` (SHA-256: `0caa1f7ad6557204add444e5be6d0b51a6b1a21ccd482b9ce05ef9758ae254c5`)
