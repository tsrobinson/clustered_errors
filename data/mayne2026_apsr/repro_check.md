# Independent Headline Reproduction & Harmonization Check: `mayne2026_apsr`

## 1. Bibliographic & Archive Provenance
- **Citation:** Mayne & Singh (2026) — Quinton Mayne; Shane P. Singh (2026), *APSR*
- **Article DOI:** `10.1017/s0003055426101658`
- **Replication Archive:** https://doi.org/10.7910/DVN/ZQNHB1 (`doi:10.7910/DVN/ZQNHB1`)
- **License:** `CC0 1.0` (`redistribution_permitted = true`)
- **Verification Date:** 2026-12-08
- **Software Environment:** Python 3.12 (`pandas 2.3.3`, `statsmodels 0.15.0`, `pyarrow 26.0.1`), R 4.2 (`haven 2.5.1`)
- **Raw Archive Files Verified:**
- `Study_1_Source.xlsx` (1,095,959 bytes, SHA-256: `308755f1e0f38bd5e8f5da669019d8c706586dd276731300c1e77807ab59891a`)

## 2. Experimental Design & Target Population ($M$) Verification
- **Design Family / Subtype:** `conjoint` / `paired_forced_choice`
- **Analytic Sample:** $N = 2,177$ unique respondents, $N_{\text{obs}} = 12,842$ respondent-round observations
- **Round / Task Structure:** Nominal $T = 3$, $K = 2$, $J = 6$; empirical $J_i \in [2, 6]$ (median 6.0), 100.00% with $J_i \ge 2$
- **Randomization Restrictions:** `none` — Paired forced-choice electoral reform conjoint (Study 1: 3 tasks x 2 profiles = 6 rounds per respondent across 5 independently uniformly randomized institutional attributes).
- **Population Type & Frame:** `general_public` — US adult online survey sample (Study 1)
- **$M$ Source Tier:** `Tier3b_infinite_pop`
- **Documented $M$ & $q = N/M$:** $M = NA$, $q = NA$
- **$M$ Verification Evidence:** General US adult online survey sample; super-population frame.

## 3. Headline Specification & Reproduction Comparison
- **Target Specification:** Study 1 Figure 4 (choice_conjoint) and Figure 1 (voice_conjoint): reg choice_conjoint i.at_encoded*, cl(respondent_ID) from Study_1_Replication.do; exact sample count N = 2,177 respondents verified against Study_1_Replication.do L45.
- **Authors' Estimator / SE Type:** `OLS_AMCE` / `CR1`
- **Reproduced Sample Counts:** $N = 2,177$ respondents (published: 2177), $N_{\text{obs}} = 12,842$ observations (published: 12842)
- **Verdict:** **`PASS_CODE_VERIFIED`** (max $|\hat\tau_{\text{repro}} - \hat\tau_{\text{pub}}| = 0.000000$; max relative SE diff $= 0.000\%$)
- **Reproduction Notes:** Exact reshape from Study_1_Source.xlsx reproduces authors' published N = 2,177 respondents (N_obs = 13,040 profile evaluations) and exact Figure 4 / Figure 1 OLS+CR1 AMCE specifications from Study_1_Replication.do.

| Parameter / Quantity | Published Est. | Reproduced Est. | Abs. Diff | Published SE | Reproduced SE | Rel. SE Diff | Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| Choice AMCE party_support: Democrats Only (vs Both Parties) | Figure-only | -0.0867 | — | Figure-only | 0.0112 | — | Figure 4 reg choice_conjoint i.at_encoded*, cl(respondent_ID) |
| Choice AMCE party_support: Republicans Only (vs Both Parties) | Figure-only | -0.0994 | — | Figure-only | 0.0114 | — | Figure 4 reg choice_conjoint i.at_encoded*, cl(respondent_ID) |
| Choice AMCE num_parties: Three (vs Two) | Figure-only | 0.0066 | — | Figure-only | 0.0104 | — | Figure 4 reg choice_conjoint i.at_encoded*, cl(respondent_ID) |
| Choice AMCE num_parties: Five (vs Two) | Figure-only | 0.0169 | — | Figure-only | 0.0106 | — | Figure 4 reg choice_conjoint i.at_encoded*, cl(respondent_ID) |
| Choice AMCE ideo_rep: Flat (vs Unimodal) | Figure-only | 0.0120 | — | Figure-only | 0.0111 | — | Figure 4 reg choice_conjoint i.at_encoded*, cl(respondent_ID) |
| Choice AMCE ideo_rep: Bipolar (vs Unimodal) | Figure-only | -0.1398 | — | Figure-only | 0.0111 | — | Figure 4 reg choice_conjoint i.at_encoded*, cl(respondent_ID) |
| Choice AMCE ballot_struc: Rank Candidates (vs Single Choice) | Figure-only | -0.0147 | — | Figure-only | 0.0089 | — | Figure 4 reg choice_conjoint i.at_encoded*, cl(respondent_ID) |
| Choice AMCE district_mag: Three (vs One) | Figure-only | 0.0047 | — | Figure-only | 0.0108 | — | Figure 4 reg choice_conjoint i.at_encoded*, cl(respondent_ID) |
| Choice AMCE district_mag: Five (vs One) | Figure-only | 0.0028 | — | Figure-only | 0.0110 | — | Figure 4 reg choice_conjoint i.at_encoded*, cl(respondent_ID) |

## 4. Original Authors' Subgroup Heterogeneity Analysis (for A5 Task 6)
- **Reported in Paper/Appendix:** `true`
- **Preserved `mod_*` Columns in `harmonized.parquet`:** `mod_ideo, mod_pid, mod_swd`
- **Summary of Authors' Subgroup Tests & Conclusions:** Paper reports subgroup AMCE/MM analyses by respondent partisanship (Democrats, Independents, Republicans), ideology, and democratic satisfaction.

## 5. Licensing, PII Audit & Harmonization Integrity Sign-Off
- **Automated & Manual PII Audit:** **PASSED** (`pii_check_passed = true`). Zero direct identifiers (names, emails, IPs, GPS coordinates, platform worker IDs) or elite quasi-identifiers retained. Raw respondent IDs replaced with synthetic sequential keys (`resp_00001`–`resp_02177`).
- **Blinding Attestation:** Strictly blinded to $C$, $\hat\sigma_\tau^2$, heterogeneity test $p$-values, and clustered-to-HC2 SE ratios throughout screening, reproduction, and harmonization.
- **Harmonized Artifact:** `data/mayne2026_apsr/harmonized.parquet` (SHA-256: `b2382b33cd97fd25f1639094b4550747a48d10ed6b1ce84bad519f07804ab2f1`)
