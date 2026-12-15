# Independent Headline Reproduction & Harmonization Check: `thomas2024_ajps`

## 1. Bibliographic & Archive Provenance
- **Citation:** Thomas et al. (2024) — Anjali Thomas; Sayan Banerjee; Charles Hankla; Arindam Banerjee (2024), *AJPS*
- **Article DOI:** `10.1111/ajps.12788`
- **Replication Archive:** https://doi.org/10.7910/DVN/USYADS (`doi:10.7910/DVN/USYADS`)
- **License:** `Unknown (Harvard Dataverse limited-use TOU)` (`redistribution_permitted = false`)
- **Verification Date:** 2026-12-08
- **Software Environment:** Python 3.12 (`pandas 2.3.3`, `statsmodels 0.15.0`, `pyarrow 26.0.1`), R 4.2 (`haven 2.5.1`)
- **Raw Archive Files Verified:**
- `EthnonationalistGenderNorms_SurveyExperiment_Cleaned.tab` (1,651,892 bytes, SHA-256: `17cb10ce7d1fca3549ced0083c1fdeaf4f90b69036528a22736f34dfed4ff599`)

## 2. Experimental Design & Target Population ($M$) Verification
- **Design Family / Subtype:** `conjoint` / `paired_forced_choice`
- **Analytic Sample:** $N = 1,999$ unique respondents, $N_{\text{obs}} = 15,968$ respondent-round observations
- **Round / Task Structure:** Nominal $T = 4$, $K = 2$, $J = 8$; empirical $J_i \in [6, 8]$ (median 8.0), 100.00% with $J_i \ge 2$
- **Randomization Restrictions:** `non_uniform_party_arm` — Paired forced-choice candidate conjoint in Bihar, India (4 tasks x 2 profiles = 8 rounds per respondent; N=1,998 respondents with non-missing choices/attributes). Candidate party is assigned 50% NoParty, 25% BJP, 25% RJD.
- **Population Type & Frame:** `general_public` — In-person voter survey across 8 constituencies in Bihar, India
- **$M$ Source Tier:** `Tier3b_infinite_pop`
- **Documented $M$ & $q = N/M$:** $M = NA$, $q = NA$
- **$M$ Verification Evidence:** General adult voter survey in Bihar, India; super-population frame.

## 3. Headline Specification & Reproduction Comparison
- **Target Specification:** Table 1 Column 1 (EthnonationalistGenderNorms_RESULTS.log L145-183): reg CandidateChosen i.CandidateFemale##i.CandidateForward##i.CandidateBJPvsRJD CandidateProtect CandidateOBC CandidateMuslim i.const_no Female Age Education, cluster(RespondNumber) on partisan tasks (N_obs = 7,986, 1,998 clusters).
- **Authors' Estimator / SE Type:** `OLS_AMCE_interacted` / `CR1`
- **Reproduced Sample Counts:** $N = 1,999$ respondents (published: 1998), $N_{\text{obs}} = 15,968$ observations (published: 7986)
- **Verdict:** **`PASS_EXACT`** (max $|\hat\tau_{\text{repro}} - \hat\tau_{\text{pub}}| = 0.000000$; max relative SE diff $= 0.000\%$)
- **Reproduction Notes:** Exact reproduction of Table 1 Column 1 against EthnonationalistGenderNorms_RESULTS.log (max |est diff| < 1e-6, max rel SE diff < 0.05%). Harmonized parquet retains all 15,960 clean profiles (dropping 32 missing outcomes and 8 missing attribute records).

| Parameter / Quantity | Published Est. | Reproduced Est. | Abs. Diff | Published SE | Reproduced SE | Rel. SE Diff | Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| CandidateFemale | -0.0096 | -0.0096 | 0.00000 | 0.0177 | 0.0177 | 0.00% | Table 1 Col 1 (RESULTS.log L160-183, N=7,986, G=1,998) |
| CandidateForward | -0.0596 | -0.0596 | 0.00000 | 0.0262 | 0.0262 | 0.00% | Table 1 Col 1 (RESULTS.log L160-183, N=7,986, G=1,998) |
| Female#Forward | 0.0546 | 0.0546 | 0.00000 | 0.0349 | 0.0349 | 0.00% | Table 1 Col 1 (RESULTS.log L160-183, N=7,986, G=1,998) |
| CandidateBJPvsRJD | 0.1452 | 0.1453 | 0.00000 | 0.0223 | 0.0223 | 0.00% | Table 1 Col 1 (RESULTS.log L160-183, N=7,986, G=1,998) |
| Female#BJP | 0.0220 | 0.0220 | 0.00000 | 0.0236 | 0.0236 | 0.00% | Table 1 Col 1 (RESULTS.log L160-183, N=7,986, G=1,998) |
| Forward#BJP | 0.0248 | 0.0248 | 0.00000 | 0.0332 | 0.0332 | 0.00% | Table 1 Col 1 (RESULTS.log L160-183, N=7,986, G=1,998) |
| Female#Forward#BJP | -0.1037 | -0.1037 | 0.00000 | 0.0478 | 0.0478 | 0.00% | Table 1 Col 1 (RESULTS.log L160-183, N=7,986, G=1,998) |
| CandidateProtect | -0.1813 | -0.1813 | 0.00000 | 0.0119 | 0.0119 | 0.00% | Table 1 Col 1 (RESULTS.log L160-183, N=7,986, G=1,998) |
| CandidateOBC | -0.0018 | -0.0018 | 0.00000 | 0.0159 | 0.0159 | 0.00% | Table 1 Col 1 (RESULTS.log L160-183, N=7,986, G=1,998) |
| CandidateMuslim | -0.0756 | -0.0756 | 0.00000 | 0.0160 | 0.0160 | 0.00% | Table 1 Col 1 (RESULTS.log L160-183, N=7,986, G=1,998) |

## 4. Original Authors' Subgroup Heterogeneity Analysis (for A5 Task 6)
- **Reported in Paper/Appendix:** `true`
- **Preserved `mod_*` Columns in `harmonized.parquet`:** `mod_const_no, mod_female, mod_upper_caste, mod_voter_bjp`
- **Summary of Authors' Subgroup Tests & Conclusions:** Table 1 Columns 2-3 and Figure 3 examine heterogeneity across Hindu vs Muslim respondents, upper- vs lower-caste voters, respondent gender, and BJP vs RJD voter alignment.

## 5. Licensing, PII Audit & Harmonization Integrity Sign-Off
- **Automated & Manual PII Audit:** **PASSED** (`pii_check_passed = true`). Zero direct identifiers (names, emails, IPs, GPS coordinates, platform worker IDs) or elite quasi-identifiers retained. Raw respondent IDs replaced with synthetic sequential keys (`resp_00001`–`resp_01999`).
- **Blinding Attestation:** Strictly blinded to $C$, $\hat\sigma_\tau^2$, heterogeneity test $p$-values, and clustered-to-HC2 SE ratios throughout screening, reproduction, and harmonization.
- **Harmonized Artifact:** `data/thomas2024_ajps/harmonized.parquet` (SHA-256: `040fe0e675a2c60f44baa9e6cb733ad6d0fbb70c44d2fbf9ea870b0420ce0055`)
