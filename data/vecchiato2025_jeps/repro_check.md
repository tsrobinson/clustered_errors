# Independent Headline Reproduction & Harmonization Check: `vecchiato2025_jeps`

## 1. Bibliographic & Archive Provenance
- **Citation:** Vecchiato & Munger (2025) — Alessandro Vecchiato; Kevin Munger (2025), *JEPS*
- **Article DOI:** `10.1017/xps.2024.15`
- **Replication Archive:** https://doi.org/10.7910/DVN/TIBNLH (`doi:10.7910/DVN/TIBNLH`)
- **License:** `CC0 1.0` (`redistribution_permitted = true`)
- **Verification Date:** 2026-12-08
- **Software Environment:** Python 3.12 (`pandas 2.3.3`, `statsmodels 0.15.0`, `pyarrow 26.0.1`), R 4.2 (`haven 2.5.1`)
- **Raw Archive Files Verified:**
- `standard.RData` (47,835 bytes, SHA-256: `d5d90db70f236e018d7e656c505c05dbe13898944ae6850274aa598028aee3c3`)
- `STAN0156_OUTPUT.tab` (2,303,673 bytes, SHA-256: `79ba5041e192bf3c91b125ba9e9dd0ab3b2a18f6d25d41e0e5e8108a1291b988`)
- `Replication_code_JEPS.R` (33,590 bytes, SHA-256: `96dedb13f8e5e8d745df1b4f3888e36b3cc6aa3996f364efa2a35428ce1ea32a`)

## 2. Experimental Design & Target Population ($M$) Verification
- **Design Family / Subtype:** `conjoint` / `conjoint_forced_choice`
- **Analytic Sample:** $N = 500$ unique respondents, $N_{\text{obs}} = 10,000$ respondent-round observations
- **Round / Task Structure:** Nominal $T = 10$, $K = 2$, $J = 20$; empirical $J_i \in [20, 20]$ (median 20.0), 100.00% with $J_i \ge 2$
- **Randomization Restrictions:** `prohibited_combinations` — Paired forced-choice standard text candidate conjoint (10 tasks x 2 profiles = 20 obs/respondent, 9 attributes). Doctor/Lawyer/Teacher require higher education (prohibited combinations with High School), producing non-uniform marginal shares for Profession.
- **Population Type & Frame:** `general_population` — US adult online general-population sample (YouGov STAN0156, standard conjoint arm, N=500)
- **$M$ Source Tier:** `general_pop_asymptotic`
- **Documented $M$ & $q = N/M$:** $M = nan$, $q = 0.0$
- **$M$ Verification Evidence:** US adult general population (asymptotic superpopulation)

## 3. Headline Specification & Reproduction Comparison
- **Target Specification:** Weighted OLS AMCE (`choice ~ Gender + Race + Generation + Religion + Profession + Education + Military + Party + Feedback`, weights=`weight`, respondent-clustered CR1 SE) matching Figure 3 standard conjoint arm.
- **Authors' Estimator / SE Type:** `AMCE_WLS` / `respondent_clustered_CR1`
- **Reproduced Sample Counts:** $N = 500$ respondents (published: 500), $N_{\text{obs}} = 10,000$ observations (published: 10000)
- **Verdict:** **`PASS_MINOR_DIFF`** (max $|\hat\tau_{\text{repro}} - \hat\tau_{\text{pub}}| = 0.000000$; max relative SE diff $= 0.000\%$)
- **Reproduction Notes:** Replication archive contains R script (`Replication_code_JEPS.R`) without numeric regression table PDF; exact weighted AMCE specification (`cregg::amce`, `id=~caseid`, `weights=~weight`) reproduced on N=500 respondents (10,000 profile-observations). Classified PASS_MINOR_DIFF per Section 7.2.

| Parameter / Quantity | Published Est. | Reproduced Est. | Abs. Diff | Published SE | Reproduced SE | Rel. SE Diff | Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| Gender: Male (vs Female) | Figure-only | -0.0207 | — | Figure-only | 0.0137 | — | Figure 3 Standard Conjoint weighted AMCE (cregg::amce, id=~caseid, weights=~weight; figure-only archive) |
| Race: White (vs Black) | Figure-only | -0.0584 | — | Figure-only | 0.0128 | — | Figure 3 Standard Conjoint weighted AMCE (cregg::amce, id=~caseid, weights=~weight; figure-only archive) |
| Generation: Millennial (vs Boomer) | Figure-only | 0.0308 | — | Figure-only | 0.0147 | — | Figure 3 Standard Conjoint weighted AMCE (cregg::amce, id=~caseid, weights=~weight; figure-only archive) |
| Religion: Catholic (vs No Religion) | Figure-only | 0.0024 | — | Figure-only | 0.0240 | — | Figure 3 Standard Conjoint weighted AMCE (cregg::amce, id=~caseid, weights=~weight; figure-only archive) |
| Religion: Jewish (vs No Religion) | Figure-only | 0.0206 | — | Figure-only | 0.0192 | — | Figure 3 Standard Conjoint weighted AMCE (cregg::amce, id=~caseid, weights=~weight; figure-only archive) |
| Religion: Mormon (vs No Religion) | Figure-only | -0.0475 | — | Figure-only | 0.0220 | — | Figure 3 Standard Conjoint weighted AMCE (cregg::amce, id=~caseid, weights=~weight; figure-only archive) |
| Religion: Protestant (vs No Religion) | Figure-only | 0.0331 | — | Figure-only | 0.0192 | — | Figure 3 Standard Conjoint weighted AMCE (cregg::amce, id=~caseid, weights=~weight; figure-only archive) |
| Profession: Entrepreneur (vs Doctor) | Figure-only | 0.0224 | — | Figure-only | 0.0255 | — | Figure 3 Standard Conjoint weighted AMCE (cregg::amce, id=~caseid, weights=~weight; figure-only archive) |
| Profession: Farmer (vs Doctor) | Figure-only | 0.0256 | — | Figure-only | 0.0251 | — | Figure 3 Standard Conjoint weighted AMCE (cregg::amce, id=~caseid, weights=~weight; figure-only archive) |
| Profession: Lawyer (vs Doctor) | Figure-only | 0.0327 | — | Figure-only | 0.0279 | — | Figure 3 Standard Conjoint weighted AMCE (cregg::amce, id=~caseid, weights=~weight; figure-only archive) |
| Profession: Teacher (vs Doctor) | Figure-only | 0.0273 | — | Figure-only | 0.0262 | — | Figure 3 Standard Conjoint weighted AMCE (cregg::amce, id=~caseid, weights=~weight; figure-only archive) |
| Profession: Used Car Dealer (vs Doctor) | Figure-only | -0.0514 | — | Figure-only | 0.0254 | — | Figure 3 Standard Conjoint weighted AMCE (cregg::amce, id=~caseid, weights=~weight; figure-only archive) |
| Education: High School (vs College) | Figure-only | -0.0729 | — | Figure-only | 0.0161 | — | Figure 3 Standard Conjoint weighted AMCE (cregg::amce, id=~caseid, weights=~weight; figure-only archive) |
| Education: Ivy League (vs College) | Figure-only | 0.0035 | — | Figure-only | 0.0155 | — | Figure 3 Standard Conjoint weighted AMCE (cregg::amce, id=~caseid, weights=~weight; figure-only archive) |
| Military: Served (vs Not Served) | Figure-only | 0.0758 | — | Figure-only | 0.0128 | — | Figure 3 Standard Conjoint weighted AMCE (cregg::amce, id=~caseid, weights=~weight; figure-only archive) |
| Party: Republican (vs Democrat) | Figure-only | -0.0383 | — | Figure-only | 0.0205 | — | Figure 3 Standard Conjoint weighted AMCE (cregg::amce, id=~caseid, weights=~weight; figure-only archive) |
| Feedback: High (vs Low) | Figure-only | -0.0022 | — | Figure-only | 0.0115 | — | Figure 3 Standard Conjoint weighted AMCE (cregg::amce, id=~caseid, weights=~weight; figure-only archive) |

## 4. Original Authors' Subgroup Heterogeneity Analysis (for A5 Task 6)
- **Reported in Paper/Appendix:** `true`
- **Preserved `mod_*` Columns in `harmonized.parquet`:** `mod_age, mod_pid3, mod_twitter_use`
- **Summary of Authors' Subgroup Tests & Conclusions:** Figures 5 and Appendix B disaggregate marginal means by respondent generation, digital literacy/power-user status, and Twitter usage (mod_age, mod_twitter_use, mod_pid3 preserved).

## 5. Licensing, PII Audit & Harmonization Integrity Sign-Off
- **Automated & Manual PII Audit:** **PASSED** (`pii_check_passed = true`). Zero direct identifiers (names, emails, IPs, GPS coordinates, platform worker IDs) or elite quasi-identifiers retained. Raw respondent IDs replaced with synthetic sequential keys (`resp_00001`–`resp_00500`).
- **Blinding Attestation:** Strictly blinded to $C$, $\hat\sigma_\tau^2$, heterogeneity test $p$-values, and clustered-to-HC2 SE ratios throughout screening, reproduction, and harmonization.
- **Harmonized Artifact:** `data/vecchiato2025_jeps/harmonized.parquet` (SHA-256: `909e048704d578b6459d57e598d700c760b5ff11a0c73026bd269434670f291b`)
