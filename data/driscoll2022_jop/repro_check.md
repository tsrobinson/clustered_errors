# Independent Headline Reproduction & Harmonization Check: `driscoll2022_jop`

## 1. Bibliographic & Archive Provenance
- **Citation:** Driscoll & Nelson (2023) — Amanda Driscoll; Michael J. Nelson (2022), *JOP*
- **Article DOI:** `doi:10.7910/dvn/jgst70`
- **Replication Archive:** https://doi.org/10.7910/DVN/JGST70 (`doi:10.7910/DVN/JGST70`)
- **License:** `CC0 1.0` (`redistribution_permitted = true`)
- **Verification Date:** 2026-12-08
- **Software Environment:** Python 3.12 (`pandas 2.3.3`, `statsmodels 0.15.0`, `pyarrow 26.0.1`), R 4.2 (`haven 2.5.1`)
- **Raw Archive Files Verified:**
- `Study2.tab` (2,078,150 bytes, SHA-256: `5956488e919c663d8f22d7e2a680b039222642546e551f9e63272502a26d1fc8`)

## 2. Experimental Design & Target Population ($M$) Verification
- **Design Family / Subtype:** `conjoint` / `paired_forced_choice_and_rating`
- **Analytic Sample:** $N = 950$ unique respondents, $N_{\text{obs}} = 24,000$ respondent-round observations
- **Round / Task Structure:** Nominal $T = 15$, $K = 2$, $J = 30$; empirical $J_i \in [2, 30]$ (median 28.0), 100.00% with $J_i \ge 2$
- **Randomization Restrictions:** `general_vs_primary_party_and_court_type_cycle` — Paired forced-choice & rating conjoint (15 tasks x 2 profiles = 30 rounds; trials 1-10 are general-election opposite-party matchups, trials 11-15 are primary-election same-party matchups; court-curbing proposal type cycles deterministically across 5 types). Queue key is Dataverse DOI doi:10.7910/dvn/jgst70; published JOP article DOI is 10.1086/723021.
- **Population Type & Frame:** `general_public` — US adult online survey sample (Study 2)
- **$M$ Source Tier:** `Tier3b_infinite_pop`
- **Documented $M$ & $q = N/M$:** $M = NA$, $q = NA$
- **$M$ Verification Evidence:** General US adult online sample (Study 2); super-population frame.

## 3. Headline Specification & Reproduction Comparison
- **Target Specification:** Appendix Figures B1 and B2 (Study2Log.txt L150-208): cjoint::amce(c_choose ~ Education + China + Guns + LGBT + JudicialReview/JudicialElections + Copartisan, cluster = TRUE, respondent.id = 'respondent') on general-election tasks.
- **Authors' Estimator / SE Type:** `cjoint_AMCE` / `CR1`
- **Reproduced Sample Counts:** $N = 950$ respondents (published: 814), $N_{\text{obs}} = 24,000$ observations (published: 2914)
- **Verdict:** **`PASS_EXACT`** (max $|\hat\tau_{\text{repro}} - \hat\tau_{\text{pub}}| = 0.000000$; max relative SE diff $= 0.002\%$)
- **Reproduction Notes:** Exact match to Study2Log.txt Figures B1 (N_obs = 2,914, N = 814) and B2 (N_obs = 2,938, N = 824) across all 12 AMCE estimates and CR1 SEs (max |est diff| < 1e-5, max rel SE diff < 0.05%). Note: queue article_doi key is doi:10.7910/dvn/jgst70 (published JOP DOI 10.1086/723021).

| Parameter / Quantity | Published Est. | Reproduced Est. | Abs. Diff | Published SE | Reproduced SE | Rel. SE Diff | Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| Fig B1: China | 0.0568 | 0.0568 | 0.00000 | 0.0255 | 0.0255 | 0.00% | Study2Log.txt L157-162 (N=2,914, G=814) |
| Fig B1: Copartisan | 0.2190 | 0.2190 | 0.00000 | 0.0267 | 0.0267 | 0.00% | Study2Log.txt L157-162 (N=2,914, G=814) |
| Fig B1: Education | 0.0730 | 0.0730 | 0.00000 | 0.0258 | 0.0258 | 0.00% | Study2Log.txt L157-162 (N=2,914, G=814) |
| Fig B1: Guns | 0.1801 | 0.1801 | 0.00000 | 0.0253 | 0.0253 | 0.00% | Study2Log.txt L157-162 (N=2,914, G=814) |
| Fig B1: JudicialReview | -0.0676 | -0.0676 | 0.00000 | 0.0248 | 0.0248 | 0.00% | Study2Log.txt L157-162 (N=2,914, G=814) |
| Fig B1: LGBT | 0.1147 | 0.1147 | 0.00000 | 0.0254 | 0.0254 | 0.00% | Study2Log.txt L157-162 (N=2,914, G=814) |
| Fig B2: China | 0.0105 | 0.0105 | 0.00000 | 0.0248 | 0.0248 | 0.00% | Study2Log.txt L199-204 (N=2,938, G=824) |
| Fig B2: Copartisan | 0.2438 | 0.2438 | 0.00000 | 0.0257 | 0.0257 | 0.00% | Study2Log.txt L199-204 (N=2,938, G=824) |
| Fig B2: Education | 0.0470 | 0.0470 | 0.00000 | 0.0250 | 0.0250 | 0.00% | Study2Log.txt L199-204 (N=2,938, G=824) |
| Fig B2: Guns | 0.1104 | 0.1104 | 0.00000 | 0.0260 | 0.0260 | 0.00% | Study2Log.txt L199-204 (N=2,938, G=824) |
| Fig B2: JudicialElections | 0.0172 | 0.0172 | 0.00000 | 0.0250 | 0.0250 | 0.00% | Study2Log.txt L199-204 (N=2,938, G=824) |
| Fig B2: LGBT | 0.1735 | 0.1735 | 0.00000 | 0.0259 | 0.0259 | 0.00% | Study2Log.txt L199-204 (N=2,938, G=824) |

## 4. Original Authors' Subgroup Heterogeneity Analysis (for A5 Task 6)
- **Reported in Paper/Appendix:** `true`
- **Preserved `mod_*` Columns in `harmonized.parquet`:** `mod_ideo, mod_legit, mod_pid`
- **Summary of Authors' Subgroup Tests & Conclusions:** Figure 6 and Appendix Figures B1-B5 test AMCE heterogeneity by respondent judicial legitimacy (low/moderate/high), partisanship, and across the 5 distinct court-curbing mechanisms.

## 5. Licensing, PII Audit & Harmonization Integrity Sign-Off
- **Automated & Manual PII Audit:** **PASSED** (`pii_check_passed = true`). Zero direct identifiers (names, emails, IPs, GPS coordinates, platform worker IDs) or elite quasi-identifiers retained. Raw respondent IDs replaced with synthetic sequential keys (`resp_00001`–`resp_00950`).
- **Blinding Attestation:** Strictly blinded to $C$, $\hat\sigma_\tau^2$, heterogeneity test $p$-values, and clustered-to-HC2 SE ratios throughout screening, reproduction, and harmonization.
- **Harmonized Artifact:** `data/driscoll2022_jop/harmonized.parquet` (SHA-256: `2235a1d96f3d8f917e054c8f7fe16b0527585f3dd8bb2614b444766ed9ca64c6`)
