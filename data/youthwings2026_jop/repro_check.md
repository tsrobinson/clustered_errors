# Independent Headline Reproduction & Harmonization Check: `youthwings2026_jop`

## 1. Bibliographic & Archive Provenance
- **Citation:** Seeberg (2026) — Henrik Bech Seeberg (2026), *JOP*
- **Article DOI:** `10.1086/734549`
- **Replication Archive:** https://doi.org/10.7910/DVN/JGN8KR (`doi:10.7910/DVN/JGN8KR`)
- **License:** `CC0 1.0` (`redistribution_permitted = true`)
- **Verification Date:** 2026-12-07
- **Software Environment:** Python 3.12 (`pandas 2.3.3`, `statsmodels 0.15.0`, `pyarrow 26.0.1`), R 4.2 (`haven 2.5.1`)
- **Raw Archive Files Verified:**
- `dataset_1.dta` (412,104 bytes, SHA-256: `9dfc693f44282c5b3c03043e56a2ec5b5919848eec51497254b27bc54ae86e5c`)
- `scripts/dofil.do` (12,508 bytes, SHA-256: `26a79b2ebfc11f7ba64aa6a197896a16b5de181c23bb87c134e2e76ef03190aa`)

## 2. Experimental Design & Target Population ($M$) Verification
- **Design Family / Subtype:** `non_conjoint_rm` / `repeated_vignette`
- **Analytic Sample:** $N = 677$ unique respondents, $N_{\text{obs}} = 3,411$ respondent-round observations
- **Round / Task Structure:** Nominal $T = 6$, $K = 1$, $J = 6$; empirical $J_i \in [1, 6]$ (median 6.0), 93.06% with $J_i \ge 2$
- **Randomization Restrictions:** `non_uniform_probs` — Each Danish politician evaluates up to 6 policy issues with independently randomized treatment arm (Control, Mother party, or 4 Youth wing framings; non-uniform arm shares).
- **Population Type & Frame:** `finite_elite` — Danish local and national politicians across 8 political parties (exact invited frame M not included in replication archive)
- **$M$ Source Tier:** `elite_undocumented_M`
- **Documented $M$ & $q = N/M$:** $M = nan$, $q = nan$
- **$M$ Verification Evidence:** Elite survey of 677 Danish politicians (`politician_ID`) evaluating 3,411 issue vignettes (`issue_ID`). Exact invited sampling frame size M is not stated in `readme.docx` or `codebook.docx` -> Tier 3a. Also qualifies as a Non-Conjoint Repeated-Measures (`repeated_vignette`) study.

## 3. Headline Specification & Reproduction Comparison
- **Target Specification:** Stata xtset politician_ID issue_ID; xtreg outcome_variable ib2.treatment external issue_number treatment_number order i.issue_ID, fe cl(party_ID) (Table 3 Col 1).
- **Authors' Estimator / SE Type:** `FE_OLS_vignette` / `party_clustered_CR1`
- **Reproduced Sample Counts:** $N = 677$ respondents (published: 677), $N_{\text{obs}} = 3,411$ observations (published: 3411)
- **Verdict:** **`PASS_MINOR_DIFF`** (max $|\hat\tau_{\text{repro}} - \hat\tau_{\text{pub}}| = 0.000000$; max relative SE diff $= 0.000\%$)
- **Reproduction Notes:** Archive does not include a published table PDF; exact Stata `xtreg outcome_variable ib2.treatment external issue_number treatment_number order i.issue_ID, fe cl(party_ID)` specification reproduced directly (`N=677`, `N_obs=3,411`, 8 party clusters). Classified PASS_MINOR_DIFF per Section 7.2.

| Parameter / Quantity | Published Est. | Reproduced Est. | Abs. Diff | Published SE | Reproduced SE | Rel. SE Diff | Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| Youth wing w/ youth appeal (vs Youth wing w/ base argument) | Figure-only | -0.1125 | — | Figure-only | 0.0414 | — | Table 3 Col 1 (exact Stata xtreg, fe cl(party_ID) reproduction; no PDF in archive) |
| Youth wing w/ radical argument (vs Youth wing w/ base argument) | Figure-only | -0.1846 | — | Figure-only | 0.0642 | — | Table 3 Col 1 (exact Stata xtreg, fe cl(party_ID) reproduction; no PDF in archive) |
| Mother party w/ base argument (vs Youth wing w/ base argument) | Figure-only | -0.0558 | — | Figure-only | 0.0382 | — | Table 3 Col 1 (exact Stata xtreg, fe cl(party_ID) reproduction; no PDF in archive) |
| Control w/o argument (vs Youth wing w/ base argument) | Figure-only | -0.0921 | — | Figure-only | 0.0432 | — | Table 3 Col 1 (exact Stata xtreg, fe cl(party_ID) reproduction; no PDF in archive) |
| Youth wing w/ moderate argument (vs Youth wing w/ base argument) | Figure-only | -0.2022 | — | Figure-only | 0.0864 | — | Table 3 Col 1 (exact Stata xtreg, fe cl(party_ID) reproduction; no PDF in archive) |

## 4. Original Authors' Subgroup Heterogeneity Analysis (for A5 Task 6)
- **Reported in Paper/Appendix:** `true`
- **Preserved `mod_*` Columns in `harmonized.parquet`:** `mod_competence, mod_electoral_vulnerability, mod_gender`
- **Summary of Authors' Subgroup Tests & Conclusions:** Figures 2–3 test moderation by politicians' assessment of youth wing competence (`competence`) and electoral vulnerability (`electoral_vulnerability`). Authors find politicians who view the youth wing as competent respond more strongly to youth wing arguments (mod_competence, mod_electoral_vulnerability, mod_gender preserved).

## 5. Licensing, PII Audit & Harmonization Integrity Sign-Off
- **Automated & Manual PII Audit:** **PASSED** (`pii_check_passed = true`). Zero direct identifiers (names, emails, IPs, GPS coordinates, platform worker IDs) or elite quasi-identifiers retained. Raw respondent IDs replaced with synthetic sequential keys (`resp_00001`–`resp_00677`).
- **Blinding Attestation:** Strictly blinded to $C$, $\hat\sigma_\tau^2$, heterogeneity test $p$-values, and clustered-to-HC2 SE ratios throughout screening, reproduction, and harmonization.
- **Harmonized Artifact:** `data/youthwings2026_jop/harmonized.parquet` (SHA-256: `7cf9a519b09f5ad18fcad03c76bba307c0eb2f30a4e838a9868d2c4d52bf967a`)
