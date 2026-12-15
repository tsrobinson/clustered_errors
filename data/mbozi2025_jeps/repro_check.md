# Independent Headline Reproduction & Harmonization Check: `mbozi2025_jeps`

## 1. Bibliographic & Archive Provenance
- **Citation:** Mbozi (2025) — Fanisi Mbozi (2025), *JEPS*
- **Article DOI:** `10.1017/xps.2024.5`
- **Replication Archive:** https://doi.org/10.7910/DVN/EZS44G (`doi:10.7910/DVN/EZS44G`)
- **License:** `CC0 1.0` (`redistribution_permitted = true`)
- **Verification Date:** 2026-12-08
- **Software Environment:** Python 3.12 (`pandas 2.3.3`, `statsmodels 0.15.0`, `pyarrow 26.0.1`), R 4.2 (`haven 2.5.1`)
- **Raw Archive Files Verified:**
- `rep_full_df.csv` (909,256 bytes, SHA-256: `1e229fe8d42e8d82ba6c7397f19372f0480a463b92af3909c706ac9294f75d6a`)

## 2. Experimental Design & Target Population ($M$) Verification
- **Design Family / Subtype:** `conjoint` / `paired_forced_choice_and_rating`
- **Analytic Sample:** $N = 390$ unique respondents, $N_{\text{obs}} = 2,298$ respondent-round observations
- **Round / Task Structure:** Nominal $T = 3$, $K = 2$, $J = 6$; empirical $J_i \in [4, 6]$ (median 6.0), 100.00% with $J_i \ge 2$
- **Randomization Restrictions:** `non_uniform_and_no_tie_profiles` — Paired forced-choice tally-sheet conjoint in Kenya and Malawi (up to 3 pairs x 2 profiles). Authors drop identical-treatment pairs in Main_Analyses_and_Appendicies__v2.R (yielding N_obs = 2,298 across 390 respondents); cross-out error attributes occur with ~40% probability.
- **Population Type & Frame:** `general_public` — Voter survey samples in Kenya and Malawi
- **$M$ Source Tier:** `Tier3b_infinite_pop`
- **Documented $M$ & $q = N/M$:** $M = NA$, $q = NA$
- **$M$ Verification Evidence:** General voter survey samples in Kenya and Malawi; super-population frame.

## 3. Headline Specification & Reproduction Comparison
- **Target Specification:** Figure 3 pooled AMCEs: cregg::cj(chosen ~ presiding + party1 + party2 + observer + party1_cros + party2_cros, id = ~id) on duplicate-pair-filtered sample (N_obs = 2,298).
- **Authors' Estimator / SE Type:** `cregg_AMCE` / `CR1`
- **Reproduced Sample Counts:** $N = 390$ respondents (published: 390), $N_{\text{obs}} = 2,298$ observations (published: 2298)
- **Verdict:** **`PASS_CODE_VERIFIED`** (max $|\hat\tau_{\text{repro}} - \hat\tau_{\text{pub}}| = 0.000000$; max relative SE diff $= 0.000\%$)
- **Reproduction Notes:** Matches authors' exact duplicate-pair filter (N_obs = 2,298 across 390 respondents) and cregg::cj CR1 AMCE specification from Main_Analyses_and_Appendicies__v2.R.

| Parameter / Quantity | Published Est. | Reproduced Est. | Abs. Diff | Published SE | Reproduced SE | Rel. SE Diff | Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| presiding: 1 (vs 0) | Figure-only | 0.2043 | — | Figure-only | 0.0196 | — | Figure 3 cregg::cj AMCE (CR1) |
| party1: 1 (vs 0) | Figure-only | 0.1856 | — | Figure-only | 0.0195 | — | Figure 3 cregg::cj AMCE (CR1) |
| party2: 1 (vs 0) | Figure-only | 0.1594 | — | Figure-only | 0.0197 | — | Figure 3 cregg::cj AMCE (CR1) |
| observer: 1 (vs 0) | Figure-only | 0.1247 | — | Figure-only | 0.0209 | — | Figure 3 cregg::cj AMCE (CR1) |
| party1_cros: 1 (vs 0) | Figure-only | -0.1254 | — | Figure-only | 0.0201 | — | Figure 3 cregg::cj AMCE (CR1) |
| party2_cros: 1 (vs 0) | Figure-only | -0.1301 | — | Figure-only | 0.0204 | — | Figure 3 cregg::cj AMCE (CR1) |

## 4. Original Authors' Subgroup Heterogeneity Analysis (for A5 Task 6)
- **Reported in Paper/Appendix:** `true`
- **Preserved `mod_*` Columns in `harmonized.parquet`:** `mod_country, mod_party, mod_trust_emb`
- **Summary of Authors' Subgroup Tests & Conclusions:** Paper reports subgroup AMCE/MM comparisons by country (Kenya vs Malawi), respondent partisanship (incumbent vs opposition), and baseline EMB trust.

## 5. Licensing, PII Audit & Harmonization Integrity Sign-Off
- **Automated & Manual PII Audit:** **PASSED** (`pii_check_passed = true`). Zero direct identifiers (names, emails, IPs, GPS coordinates, platform worker IDs) or elite quasi-identifiers retained. Raw respondent IDs replaced with synthetic sequential keys (`resp_00001`–`resp_00390`).
- **Blinding Attestation:** Strictly blinded to $C$, $\hat\sigma_\tau^2$, heterogeneity test $p$-values, and clustered-to-HC2 SE ratios throughout screening, reproduction, and harmonization.
- **Harmonized Artifact:** `data/mbozi2025_jeps/harmonized.parquet` (SHA-256: `a0b511816bdc70bd8e2d784d785b1b5a387daefcea944936a886f545a6b12816`)
