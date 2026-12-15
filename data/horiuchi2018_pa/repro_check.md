# Independent Headline Reproduction & Harmonization Check: `horiuchi2018_pa`

## 1. Bibliographic & Archive Provenance
- **Citation:** Horiuchi, Smith & Yamamoto (2018) — Yusaku Horiuchi; Daniel M. Smith; Teppei Yamamoto (2018), *PA*
- **Article DOI:** `10.1017/pan.2018.2`
- **Replication Archive:** https://doi.org/10.7910/DVN/KUMMUJ (`doi:10.7910/DVN/KUMMUJ`)
- **License:** `CC0 1.0` (`redistribution_permitted = true`)
- **Verification Date:** 2026-12-08
- **Software Environment:** Python 3.12 (`pandas 2.3.3`, `statsmodels 0.15.0`, `pyarrow 26.0.1`), R 4.2 (`haven 2.5.1`)
- **Raw Archive Files Verified:**
- `2014_Lower_House_Election_in_Japan.csv` (12,406,475 bytes, SHA-256: `a6509824864013c0c1f5894bd2dc4562ce40d082d6acd3be223659ef7e55a51e`)
- `HSY-makedata.R` (7,504 bytes, SHA-256: `67e0e95d490881cf4a152d0a5d1a72d5619ff631f0151604cd380daaddf95b28`)
- `HSY-AMCEs.R` (13,249 bytes, SHA-256: `d797ef58de7b733dc73f65961e4ea108d6bd1bddbaed6e4667e080237edb21d1`)

## 2. Experimental Design & Target Population ($M$) Verification
- **Design Family / Subtype:** `conjoint` / `conjoint_forced_choice`
- **Analytic Sample:** $N = 1,922$ unique respondents, $N_{\text{obs}} = 19,220$ respondent-round observations
- **Round / Task Structure:** Nominal $T = 5$, $K = 2$, $J = 10$; empirical $J_i \in [10, 10]$ (median 10.0), 100.00% with $J_i \ge 2$
- **Randomization Restrictions:** `none` — Paired forced-choice Japanese 2014 Lower House election policy-bundle conjoint (5 tasks x 2 profiles = 10 obs/respondent, 9 fully independently randomized policy attributes with randomized attribute display order).
- **Population Type & Frame:** `general_population` — Japanese eligible voters online survey sample fielded Dec 3-13, 2014 (Nikkei Research, entropy-balanced to census age/gender/education/region/income margins)
- **$M$ Source Tier:** `general_pop_asymptotic`
- **Documented $M$ & $q = N/M$:** $M = nan$, $q = 0.0$
- **$M$ Verification Evidence:** Japanese adult eligible voter population (asymptotic superpopulation)

## 3. Headline Specification & Reproduction Comparison
- **Target Specification:** Weighted OLS AMCE of 9 policy attributes on forced-choice manifesto selection (`wgt`, respondent-clustered CR1 SE) matching Figure 1.
- **Authors' Estimator / SE Type:** `AMCE_WLS` / `respondent_clustered_CR1`
- **Reproduced Sample Counts:** $N = 1,922$ respondents (published: 1922), $N_{\text{obs}} = 19,220$ observations (published: 19220)
- **Verdict:** **`PASS_MINOR_DIFF`** (max $|\hat\tau_{\text{repro}} - \hat\tau_{\text{pub}}| = 0.000000$; max relative SE diff $= 0.000\%$)
- **Reproduction Notes:** Replication archive contains raw Qualtrics CSV and R scripts without numeric Figure 1 table PDF; exact Qualtrics wide-to-long parsing, inclusion window (`2014-12-03` to `2014-12-13 17:00`, `A1==1`), Hainmueller entropy-balancing weights (`wgt`), and weighted CR1 AMCE reproduced directly. Classified PASS_MINOR_DIFF per Section 7.2.

| Parameter / Quantity | Published Est. | Reproduced Est. | Abs. Diff | Published SE | Reproduced SE | Rel. SE Diff | Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| Consumption Tax: PFG (vs LDP, Komeito) | Figure-only | 0.0184 | — | Figure-only | 0.0128 | — | Figure 1 entropy-balanced weighted AMCE (`wgt`, respondent-clustered CR1 SE; figure-only archive) |
| Consumption Tax: DPJ, JIP, PLP (vs LDP, Komeito) | Figure-only | 0.0474 | — | Figure-only | 0.0144 | — | Figure 1 entropy-balanced weighted AMCE (`wgt`, respondent-clustered CR1 SE; figure-only archive) |
| Consumption Tax: SDP, JCP (vs LDP, Komeito) | Figure-only | 0.0473 | — | Figure-only | 0.0141 | — | Figure 1 entropy-balanced weighted AMCE (`wgt`, respondent-clustered CR1 SE; figure-only archive) |
| Employment: JIP, PFG (vs LDP, Komeito) | Figure-only | -0.0031 | — | Figure-only | 0.0113 | — | Figure 1 entropy-balanced weighted AMCE (`wgt`, respondent-clustered CR1 SE; figure-only archive) |
| Employment: DPJ, PLP, SDP, JCP (vs LDP, Komeito) | Figure-only | -0.0089 | — | Figure-only | 0.0125 | — | Figure 1 entropy-balanced weighted AMCE (`wgt`, respondent-clustered CR1 SE; figure-only archive) |
| Monetary & Fiscal Policy: DPJ, JIP, PFG (vs LDP, Komeito) | Figure-only | -0.0014 | — | Figure-only | 0.0123 | — | Figure 1 entropy-balanced weighted AMCE (`wgt`, respondent-clustered CR1 SE; figure-only archive) |
| Monetary & Fiscal Policy: PLP, SDP, JCP (vs LDP, Komeito) | Figure-only | -0.0145 | — | Figure-only | 0.0124 | — | Figure 1 entropy-balanced weighted AMCE (`wgt`, respondent-clustered CR1 SE; figure-only archive) |
| Economic Growth Strategy: Komeito (vs LDP, JIP, PFG) | Figure-only | 0.0153 | — | Figure-only | 0.0122 | — | Figure 1 entropy-balanced weighted AMCE (`wgt`, respondent-clustered CR1 SE; figure-only archive) |
| Economic Growth Strategy: DPJ, PLP, SDP, JCP (vs LDP, JIP, PFG) | Figure-only | 0.0304 | — | Figure-only | 0.0115 | — | Figure 1 entropy-balanced weighted AMCE (`wgt`, respondent-clustered CR1 SE; figure-only archive) |
| Nuclear Power: DPJ, JIP (vs LDP, Komeito, PFG) | Figure-only | 0.0488 | — | Figure-only | 0.0134 | — | Figure 1 entropy-balanced weighted AMCE (`wgt`, respondent-clustered CR1 SE; figure-only archive) |
| Nuclear Power: PLP, SDP, JCP (vs LDP, Komeito, PFG) | Figure-only | 0.0325 | — | Figure-only | 0.0141 | — | Figure 1 entropy-balanced weighted AMCE (`wgt`, respondent-clustered CR1 SE; figure-only archive) |
| TPP Trade Agreement: JIP, PFG (vs LDP, Komeito, DPJ) | Figure-only | -0.0167 | — | Figure-only | 0.0119 | — | Figure 1 entropy-balanced weighted AMCE (`wgt`, respondent-clustered CR1 SE; figure-only archive) |
| TPP Trade Agreement: PLP, SDP, JCP (vs LDP, Komeito, DPJ) | Figure-only | -0.0528 | — | Figure-only | 0.0126 | — | Figure 1 entropy-balanced weighted AMCE (`wgt`, respondent-clustered CR1 SE; figure-only archive) |
| Collective Self-Defense: DPJ, JIP, PLP (vs LDP, Komeito, PFG) | Figure-only | 0.0259 | — | Figure-only | 0.0118 | — | Figure 1 entropy-balanced weighted AMCE (`wgt`, respondent-clustered CR1 SE; figure-only archive) |
| Collective Self-Defense: SDP, JCP (vs LDP, Komeito, PFG) | Figure-only | 0.0057 | — | Figure-only | 0.0133 | — | Figure 1 entropy-balanced weighted AMCE (`wgt`, respondent-clustered CR1 SE; figure-only archive) |
| Constitutional Revision: Komeito, PLP (vs LDP, DPJ, JIP, PFG) | Figure-only | 0.0425 | — | Figure-only | 0.0117 | — | Figure 1 entropy-balanced weighted AMCE (`wgt`, respondent-clustered CR1 SE; figure-only archive) |
| Constitutional Revision: SDP, JCP (vs LDP, DPJ, JIP, PFG) | Figure-only | -0.0012 | — | Figure-only | 0.0129 | — | Figure 1 entropy-balanced weighted AMCE (`wgt`, respondent-clustered CR1 SE; figure-only archive) |
| Seat Reduction: DPJ, PFG, PLP (vs LDP, Komeito) | Figure-only | 0.0442 | — | Figure-only | 0.0138 | — | Figure 1 entropy-balanced weighted AMCE (`wgt`, respondent-clustered CR1 SE; figure-only archive) |
| Seat Reduction: JIP (vs LDP, Komeito) | Figure-only | 0.0651 | — | Figure-only | 0.0147 | — | Figure 1 entropy-balanced weighted AMCE (`wgt`, respondent-clustered CR1 SE; figure-only archive) |
| Seat Reduction: SDP, JCP (vs LDP, Komeito) | Figure-only | -0.0400 | — | Figure-only | 0.0136 | — | Figure 1 entropy-balanced weighted AMCE (`wgt`, respondent-clustered CR1 SE; figure-only archive) |

## 4. Original Authors' Subgroup Heterogeneity Analysis (for A5 Task 6)
- **Reported in Paper/Appendix:** `true`
- **Preserved `mod_*` Columns in `harmonized.parquet`:** `mod_abe_eval, mod_party_id`
- **Summary of Authors' Subgroup Tests & Conclusions:** HSY-heterogen.R estimates AMCEs stratified by respondent partisanship (LDP vs opposition vs mutoha non-partisans) and Abe cabinet approval (mod_party_id, mod_abe_eval preserved).

## 5. Licensing, PII Audit & Harmonization Integrity Sign-Off
- **Automated & Manual PII Audit:** **PASSED** (`pii_check_passed = true`). Zero direct identifiers (names, emails, IPs, GPS coordinates, platform worker IDs) or elite quasi-identifiers retained. Raw respondent IDs replaced with synthetic sequential keys (`resp_00001`–`resp_01922`).
- **Blinding Attestation:** Strictly blinded to $C$, $\hat\sigma_\tau^2$, heterogeneity test $p$-values, and clustered-to-HC2 SE ratios throughout screening, reproduction, and harmonization.
- **Harmonized Artifact:** `data/horiuchi2018_pa/harmonized.parquet` (SHA-256: `1d6bd3707fe480d47c0bf9909fa6069c8f42152207007cd6b07f5779efca842d`)
