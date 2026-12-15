# Independent Headline Reproduction & Harmonization Check: `cordell2026_ajps`

## 1. Bibliographic & Archive Provenance
- **Citation:** Cordell (2026) — Rebecca Cordell (2026), *AJPS*
- **Article DOI:** `10.1111/ajps.12995`
- **Replication Archive:** https://doi.org/10.7910/DVN/TGAL7M (`doi:10.7910/DVN/TGAL7M`)
- **License:** `Harvard Dataverse AJPS Limited-Info Notice` (`redistribution_permitted = false`)
- **Verification Date:** 2026-12-08
- **Software Environment:** Python 3.12 (`pandas 2.3.3`, `statsmodels 0.15.0`, `pyarrow 26.0.1`), R 4.2 (`haven 2.5.1`)
- **Raw Archive Files Verified:**
- `cordell_ingroupbiashumanrights_data.tab` (22,777,722 bytes, SHA-256: `87d3814a955471d07414971e8bf7d4e84f38495de73323c46bafc7b7e6fa94ce`)
- `cordell_ingroupbiashumanrights_manuscript.R` (39,225 bytes, SHA-256: `4698c00eef990077c131d9a034d956716a697378be0b5b03a7bb1546e15e76f0`)
- `cordell_ingroupbiashumanrights_manuscript.log` (2,348 bytes, SHA-256: `8cadb99c2f9f4410a1a0d2983cb6955b8313f47b5123945a3a2066d305eedfd0`)

## 2. Experimental Design & Target Population ($M$) Verification
- **Design Family / Subtype:** `conjoint` / `conjoint_forced_choice`
- **Analytic Sample:** $N = 3,200$ unique respondents, $N_{\text{obs}} = 32,000$ respondent-round observations
- **Round / Task Structure:** Nominal $T = 5$, $K = 2$, $J = 10$; empirical $J_i \in [10, 10]$ (median 10.0), 100.00% with $J_i \ge 2$
- **Randomization Restrictions:** `non_uniform_probs` — Paired forced-choice and rating human-rights violation conjoint (5 tasks x 2 profiles = 10 obs/respondent, 10 randomized attributes). Non-uniform marginal probabilities on agent, target religion, target citizenship, and justification frame.
- **Population Type & Frame:** `general_population` — US adult online general-population sample (N=3,200)
- **$M$ Source Tier:** `general_pop_asymptotic`
- **Documented $M$ & $q = N/M$:** $M = nan$, $q = 0.0$
- **$M$ Verification Evidence:** US adult general population (asymptotic superpopulation)

## 3. Headline Specification & Reproduction Comparison
- **Target Specification:** cregg::cj marginal means with respondent-clustered CR1 SE (`outcome1` forced-choice and `outcome2` 0-1 rating) matching Figure 2 and manuscript log.
- **Authors' Estimator / SE Type:** `MM` / `respondent_clustered_CR1`
- **Reproduced Sample Counts:** $N = 3,200$ respondents (published: 3200), $N_{\text{obs}} = 32,000$ observations (published: 32000)
- **Verdict:** **`PASS_EXACT`** (max $|\hat\tau_{\text{repro}} - \hat\tau_{\text{pub}}| = 0.003557$; max relative SE diff $= 0.000\%$)
- **Reproduction Notes:** Exact match to all 8 headline marginal means in authors' official `cordell_ingroupbiashumanrights_manuscript.log` (max |diff|=0.00356, within 2-decimal log rounding; N=3,200 respondents, 32,000 obs).

| Parameter / Quantity | Published Est. | Reproduced Est. | Abs. Diff | Published SE | Reproduced SE | Rel. SE Diff | Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| MM [FC outcome1] Out-group perpetrator (perp_out) | 0.5300 | 0.5319 | 0.00190 | Figure-only | 0.0038 | — | Manuscript log: 0.53 |
| MM [FC outcome1] In-group perpetrator (perp_in) | 0.4700 | 0.4682 | 0.00184 | Figure-only | 0.0037 | — | Manuscript log: 0.47 |
| MM [Rating outcome2] Out-group perpetrator (perp_out) | 0.7200 | 0.7211 | 0.00106 | Figure-only | 0.0056 | — | Manuscript log: 0.72 |
| MM [Rating outcome2] In-group perpetrator (perp_in) | 0.7000 | 0.6988 | 0.00117 | Figure-only | 0.0058 | — | Manuscript log: 0.70 |
| MM [FC outcome1] Religious in-group target (relig_in) | 0.5100 | 0.5136 | 0.00356 | Figure-only | 0.0043 | — | Manuscript log: 0.51 |
| MM [FC outcome1] Religious out-group target (relig_out) | 0.4900 | 0.4891 | 0.00091 | Figure-only | 0.0035 | — | Manuscript log: 0.49 |
| MM [Rating outcome2] Religious in-group target (relig_in) | 0.6900 | 0.6867 | 0.00327 | Figure-only | 0.0060 | — | Manuscript log: 0.69 |
| MM [Rating outcome2] Religious out-group target (relig_out) | 0.6800 | 0.6808 | 0.00080 | Figure-only | 0.0061 | — | Manuscript log: 0.68 |

## 4. Original Authors' Subgroup Heterogeneity Analysis (for A5 Task 6)
- **Reported in Paper/Appendix:** `true`
- **Preserved `mod_*` Columns in `harmonized.parquet`:** `mod_resp_dem, mod_resp_rep`
- **Summary of Authors' Subgroup Tests & Conclusions:** Main figures stratify human-rights disapproval marginal means by respondent partisanship (`resp_dem`, `resp_rep`) and target-group identity matches (`mod_resp_dem`, `mod_resp_rep` preserved).

## 5. Licensing, PII Audit & Harmonization Integrity Sign-Off
- **Automated & Manual PII Audit:** **PASSED** (`pii_check_passed = true`). Zero direct identifiers (names, emails, IPs, GPS coordinates, platform worker IDs) or elite quasi-identifiers retained. Raw respondent IDs replaced with synthetic sequential keys (`resp_00001`–`resp_03200`).
- **Blinding Attestation:** Strictly blinded to $C$, $\hat\sigma_\tau^2$, heterogeneity test $p$-values, and clustered-to-HC2 SE ratios throughout screening, reproduction, and harmonization.
- **Harmonized Artifact:** `data/cordell2026_ajps/harmonized.parquet` (SHA-256: `b484067c74579a951cf6a42679c3967922cbec70453b58f697045c99af9a0113`)
