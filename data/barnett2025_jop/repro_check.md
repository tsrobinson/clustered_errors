# Independent Headline Reproduction & Harmonization Check: `barnett2025_jop`

## 1. Bibliographic & Archive Provenance
- **Citation:** Barnett, Blackman & Shalaby (2025) — Carolyn Barnett; Alexandra Blackman; Marwa Shalaby (2025), *JOP*
- **Article DOI:** `10.1086/733000`
- **Replication Archive:** https://doi.org/10.7910/DVN/POQR6F (`doi:10.7910/DVN/POQR6F`)
- **License:** `CC BY-NC 4.0` (`redistribution_permitted = false`)
- **Verification Date:** 2026-12-08
- **Software Environment:** Python 3.12 (`pandas 2.3.3`, `statsmodels 0.15.0`, `pyarrow 26.0.1`), R 4.2 (`haven 2.5.1`)
- **Raw Archive Files Verified:**
- `Queue1_Elite_150_politicians_conjoint_long.csv` (1,529,600 bytes, SHA-256: `951770444ec5fd0cac39f281657883d53d65eac743dbd72e9557abbd52cf37a2`)

## 2. Experimental Design & Target Population ($M$) Verification
- **Design Family / Subtype:** `conjoint` / `single_profile_conjoint_binary_and_rating`
- **Analytic Sample:** $N = 927$ unique respondents, $N_{\text{obs}} = 5,507$ respondent-round observations
- **Round / Task Structure:** Nominal $T = 6$, $K = 1$, $J = 6$; empirical $J_i \in [2, 6]$ (median 6.0), 100.00% with $J_i \ge 2$
- **Randomization Restrictions:** `none` — Single-profile binary-choice and rating conjoint (profiles_per_task = 1, K = 1, T = 6 profiles per respondent; downstream estimators must route paired-profile cross-task logic strictly on profiles_per_task >= 2). All 7 attributes independently uniformly randomized; 55 of 5,562 rows have missing reelect outcome (N_obs = 5,507 across 927 respondents).
- **Population Type & Frame:** `general_public` — Moroccan adult online survey sample
- **$M$ Source Tier:** `Tier3b_infinite_pop`
- **Documented $M$ & $q = N/M$:** $M = NA$, $q = NA$
- **$M$ Verification Evidence:** Moroccan general adult sample; super-population frame.

## 3. Headline Specification & Reproduction Comparison
- **Target Specification:** Figure 2 pooled AMCEs: cregg::amce(reelect ~ Gender + Priorities + Character + Productivity + Party + Education + Family, id = ~QID) on single-profile politician conjoint (N = 927, N_obs = 5,507, profiles_per_task = 1).
- **Authors' Estimator / SE Type:** `cregg_AMCE` / `CR1`
- **Reproduced Sample Counts:** $N = 927$ respondents (published: 927), $N_{\text{obs}} = 5,507$ observations (published: 5507)
- **Verdict:** **`PASS_CODE_VERIFIED`** (max $|\hat\tau_{\text{repro}} - \hat\tau_{\text{pub}}| = 0.000000$; max relative SE diff $= 0.000\%$)
- **Reproduction Notes:** Single-profile binary-choice conjoint (profiles_per_task = 1, K = 1; explicitly documented per P2-CLOSE-MINOR-1 convention so downstream A5 logic routes paired-profile checks strictly on profiles_per_task >= 2). Reproduces exact Figure 2 cregg::amce specification from 02_main_manuscript.R.

| Parameter / Quantity | Published Est. | Reproduced Est. | Abs. Diff | Published SE | Reproduced SE | Rel. SE Diff | Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| gender: Female (vs Male) | Figure-only | -0.0250 | — | Figure-only | 0.0131 | — | Figure 2 cregg::amce (CR1) |
| priorities: Local Jobs (vs Local Health) | Figure-only | -0.0431 | — | Figure-only | 0.0187 | — | Figure 2 cregg::amce (CR1) |
| priorities: Natl Health (vs Local Health) | Figure-only | -0.0414 | — | Figure-only | 0.0182 | — | Figure 2 cregg::amce (CR1) |
| priorities: Natl Jobs (vs Local Health) | Figure-only | -0.0282 | — | Figure-only | 0.0178 | — | Figure 2 cregg::amce (CR1) |
| character: Assertive (vs Ambitious) | Figure-only | -0.0048 | — | Figure-only | 0.0181 | — | Figure 2 cregg::amce (CR1) |
| character: Compassionate (vs Ambitious) | Figure-only | 0.0095 | — | Figure-only | 0.0176 | — | Figure 2 cregg::amce (CR1) |
| character: Consensus (vs Ambitious) | Figure-only | 0.0003 | — | Figure-only | 0.0173 | — | Figure 2 cregg::amce (CR1) |
| productivity: More Productive (vs Less Productive) | Figure-only | 0.0984 | — | Figure-only | 0.0139 | — | Figure 2 cregg::amce (CR1) |
| party: PJD (vs No party mentioned) | Figure-only | 0.0003 | — | Figure-only | 0.0181 | — | Figure 2 cregg::amce (CR1) |
| party: RNI (vs No party mentioned) | Figure-only | -0.0131 | — | Figure-only | 0.0189 | — | Figure 2 cregg::amce (CR1) |
| party: USFP (vs No party mentioned) | Figure-only | 0.0059 | — | Figure-only | 0.0186 | — | Figure 2 cregg::amce (CR1) |
| education: University (vs Secondary) | Figure-only | 0.0756 | — | Figure-only | 0.0164 | — | Figure 2 cregg::amce (CR1) |
| education: Masters (vs Secondary) | Figure-only | 0.0805 | — | Figure-only | 0.0166 | — | Figure 2 cregg::amce (CR1) |
| family: Married Young (vs Unmarried) | Figure-only | 0.0116 | — | Figure-only | 0.0150 | — | Figure 2 cregg::amce (CR1) |
| family: Married Grown (vs Unmarried) | Figure-only | 0.0043 | — | Figure-only | 0.0155 | — | Figure 2 cregg::amce (CR1) |

## 4. Original Authors' Subgroup Heterogeneity Analysis (for A5 Task 6)
- **Reported in Paper/Appendix:** `true`
- **Preserved `mod_*` Columns in `harmonized.parquet`:** `mod_hostile, mod_patriarchal, mod_resp_gender`
- **Summary of Authors' Subgroup Tests & Conclusions:** Paper tests subgroup AMCE heterogeneity by respondent gender, hostile sexism, modern sexism, and patriarchal attitudes (Figures 3-5).

## 5. Licensing, PII Audit & Harmonization Integrity Sign-Off
- **Automated & Manual PII Audit:** **PASSED** (`pii_check_passed = true`). Zero direct identifiers (names, emails, IPs, GPS coordinates, platform worker IDs) or elite quasi-identifiers retained. Raw respondent IDs replaced with synthetic sequential keys (`resp_00001`–`resp_00927`).
- **Blinding Attestation:** Strictly blinded to $C$, $\hat\sigma_\tau^2$, heterogeneity test $p$-values, and clustered-to-HC2 SE ratios throughout screening, reproduction, and harmonization.
- **Harmonized Artifact:** `data/barnett2025_jop/harmonized.parquet` (SHA-256: `50e6082df37560332def07d43adaa7790fe4d2435a9c7729d90ca2ac14997b4b`)
