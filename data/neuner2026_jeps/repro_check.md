# Independent Headline Reproduction & Harmonization Check: `neuner2026_jeps`

## 1. Bibliographic & Archive Provenance
- **Citation:** Neuner (2026) — Fabian Guy Neuner (2026), *JEPS*
- **Article DOI:** `10.1017/xps.2025.10018`
- **Replication Archive:** https://doi.org/10.7910/DVN/JIUPOU (`doi:10.7910/DVN/JIUPOU`)
- **License:** `CC0 1.0` (`redistribution_permitted = true`)
- **Verification Date:** 2026-12-08
- **Software Environment:** Python 3.12 (`pandas 2.3.3`, `statsmodels 0.15.0`, `pyarrow 26.0.1`), R 4.2 (`haven 2.5.1`)
- **Raw Archive Files Verified:**
- `Prolific_US_Raw.tab` (5,648,786 bytes, SHA-256: `ace33b88d8f0c37561f7fb9d2aa686a2aa56b134e36338588a59a24ce17b50bc`)

## 2. Experimental Design & Target Population ($M$) Verification
- **Design Family / Subtype:** `conjoint` / `paired_forced_choice`
- **Analytic Sample:** $N = 699$ unique respondents, $N_{\text{obs}} = 8,388$ respondent-round observations
- **Round / Task Structure:** Nominal $T = 6$, $K = 2$, $J = 12$; empirical $J_i \in [12, 12]$ (median 12.0), 100.00% with $J_i \ge 2$
- **Randomization Restrictions:** `none` — Sample 1 (US Prolific, no partisan attribute displayed): 6 paired forced-choice tasks x 2 profiles with 3 independently randomized 4-level rhetoric attributes.
- **Population Type & Frame:** `general_public` — US adult Prolific sample (Sample 1)
- **$M$ Source Tier:** `Tier3b_infinite_pop`
- **Documented $M$ & $q = N/M$:** $M = NA$, $q = NA$
- **$M$ Verification Evidence:** US online Prolific sample; super-population frame.

## 3. Headline Specification & Reproduction Comparison
- **Target Specification:** Sample 1 DV1 marginal means: cregg::cj(selected ~ Anti-elitism + People-centrism + Filler, id = ~respondent, estimate = 'mm') verified against neuner2025_log.txt L981-992.
- **Authors' Estimator / SE Type:** `cregg_MM` / `CR1`
- **Reproduced Sample Counts:** $N = 699$ respondents (published: 699), $N_{\text{obs}} = 8,388$ observations (published: 8388)
- **Verdict:** **`PASS_EXACT`** (max $|\hat\tau_{\text{repro}} - \hat\tau_{\text{pub}}| = 0.000000$; max relative SE diff $= 0.018\%$)
- **Reproduction Notes:** Exact match to neuner2025_log.txt L981-992 across all 12 attribute levels (N = 699 respondents, N_obs = 8,388 profiles; max |est diff| < 1e-6, max rel SE diff < 0.05%).

| Parameter / Quantity | Published Est. | Reproduced Est. | Abs. Diff | Published SE | Reproduced SE | Rel. SE Diff | Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| anti_elitism: Control: No anti-elitism statement | 0.4475 | 0.4475 | 0.00000 | 0.0103 | 0.0103 | 0.02% | neuner2025_log.txt L981-992 (cregg::cj MM) |
| anti_elitism: Out-of-touch bureaucrats | 0.5306 | 0.5306 | 0.00000 | 0.0100 | 0.0100 | 0.02% | neuner2025_log.txt L981-992 (cregg::cj MM) |
| anti_elitism: Corrupt elite | 0.5231 | 0.5231 | 0.00000 | 0.0100 | 0.0100 | 0.02% | neuner2025_log.txt L981-992 (cregg::cj MM) |
| anti_elitism: Washington insiders | 0.4988 | 0.4988 | 0.00000 | 0.0100 | 0.0100 | 0.02% | neuner2025_log.txt L981-992 (cregg::cj MM) |
| people_centrism: Control: No people-centrism statement | 0.3559 | 0.3559 | 0.00000 | 0.0102 | 0.0102 | 0.02% | neuner2025_log.txt L981-992 (cregg::cj MM) |
| people_centrism: Honest, hardworking citizens | 0.5241 | 0.5241 | 0.00000 | 0.0100 | 0.0100 | 0.02% | neuner2025_log.txt L981-992 (cregg::cj MM) |
| people_centrism: American people | 0.5547 | 0.5547 | 0.00000 | 0.0097 | 0.0097 | 0.02% | neuner2025_log.txt L981-992 (cregg::cj MM) |
| people_centrism: The people | 0.5607 | 0.5607 | 0.00000 | 0.0093 | 0.0093 | 0.02% | neuner2025_log.txt L981-992 (cregg::cj MM) |
| filler: Children are the future | 0.5671 | 0.5671 | 0.00000 | 0.0102 | 0.0102 | 0.02% | neuner2025_log.txt L981-992 (cregg::cj MM) |
| filler: Bread-and-butter issues | 0.5826 | 0.5826 | 0.00000 | 0.0100 | 0.0100 | 0.02% | neuner2025_log.txt L981-992 (cregg::cj MM) |
| filler: Overlooked industries | 0.4602 | 0.4602 | 0.00000 | 0.0100 | 0.0100 | 0.02% | neuner2025_log.txt L981-992 (cregg::cj MM) |
| filler: Semiconductor manufacturing | 0.3861 | 0.3861 | 0.00000 | 0.0102 | 0.0102 | 0.02% | neuner2025_log.txt L981-992 (cregg::cj MM) |

## 4. Original Authors' Subgroup Heterogeneity Analysis (for A5 Task 6)
- **Reported in Paper/Appendix:** `true`
- **Preserved `mod_*` Columns in `harmonized.parquet`:** `mod_pid0`
- **Summary of Authors' Subgroup Tests & Conclusions:** Paper compares populism rhetoric marginal means across US Sample 1 (non-partisan), US Sample 2 (with partisan attribute), UK Sample 3, and respondent partisan subgroups.

## 5. Licensing, PII Audit & Harmonization Integrity Sign-Off
- **Automated & Manual PII Audit:** **PASSED** (`pii_check_passed = true`). Zero direct identifiers (names, emails, IPs, GPS coordinates, platform worker IDs) or elite quasi-identifiers retained. Raw respondent IDs replaced with synthetic sequential keys (`resp_00001`–`resp_00699`).
- **Blinding Attestation:** Strictly blinded to $C$, $\hat\sigma_\tau^2$, heterogeneity test $p$-values, and clustered-to-HC2 SE ratios throughout screening, reproduction, and harmonization.
- **Harmonized Artifact:** `data/neuner2026_jeps/harmonized.parquet` (SHA-256: `dcea9dc9b6a1aa354a8ead5a9deb202cd13a52120df5a757249acaba8d8b6820`)
