# Independent Headline Reproduction & Harmonization Check: `debruin2025_apsr`

## 1. Bibliographic & Archive Provenance
- **Citation:** De Bruin et al. (2025) — Erica De Bruin; Gabriella Levy; Livia I. Schubiger; Michael Weintraub (2025), *APSR*
- **Article DOI:** `10.1017/s0003055424000789`
- **Replication Archive:** https://doi.org/10.7910/DVN/NKPW79 (`doi:10.7910/DVN/NKPW79`)
- **License:** `Harvard Dataverse Restricted Terms of Use (no redistribution outside Dataverse)` (`redistribution_permitted = false`)
- **Verification Date:** 2026-12-08
- **Software Environment:** Python 3.12 (`pandas 2.3.3`, `statsmodels 0.15.0`, `pyarrow 26.0.1`), R 4.2 (`haven 2.5.1`)
- **Raw Archive Files Verified:**
- `DeBruinetal_Cleaned_Data.tab` (6,751,605 bytes, SHA-256: `2e0138b340c624b0e6701b9b8d289f4d65493dccf7f1a0b2400bc536b22b15cf`)
- `DeBruinetal.R` (97,086 bytes, SHA-256: `b7b49dd5bb5306c5b3c2658afb5fb837a19eb2e81ed5d5eacf06558a874ce8a8`)

## 2. Experimental Design & Target Population ($M$) Verification
- **Design Family / Subtype:** `conjoint` / `conjoint_forced_choice`
- **Analytic Sample:** $N = 2,357$ unique respondents, $N_{\text{obs}} = 23,004$ respondent-round observations
- **Round / Task Structure:** Nominal $T = 5$, $K = 2$, $J = 10$; empirical $J_i \in [2, 10]$ (median 10.0), 100.00% with $J_i \ge 2$
- **Randomization Restrictions:** `none` — Paired forced-choice & rating conjoint on armed group governance in Colombia (5 tasks x 2 profiles = 10 obs/respondent, 5 uniformly randomized governance attributes).
- **Population Type & Frame:** `general_population` — Colombian adult civilian survey sample across conflict-affected and non-conflict municipalities (N=2,357 FC, N=2,376 Rating)
- **$M$ Source Tier:** `general_pop_asymptotic`
- **Documented $M$ & $q = N/M$:** $M = nan$, $q = 0.0$
- **$M$ Verification Evidence:** Colombian adult civilian population (asymptotic superpopulation)

## 3. Headline Specification & Reproduction Comparison
- **Target Specification:** OLS AMCE with respondent-clustered CR1 SE (`Peor ~ Goods + Rules + Support + Punishment + Ideology` and `Negativo ~ ...`) matching Figure 2 and Appendix Table A4.
- **Authors' Estimator / SE Type:** `AMCE_OLS` / `respondent_clustered_CR1`
- **Reproduced Sample Counts:** $N = 2,357$ respondents (published: 2357), $N_{\text{obs}} = 23,004$ observations (published: 23004)
- **Verdict:** **`PASS_EXACT`** (max $|\hat\tau_{\text{repro}} - \hat\tau_{\text{pub}}| = 0.000494$; max relative SE diff $= 5.405\%$)
- **Reproduction Notes:** Exact match to published Appendix Table A4 (both Forced Choice N=23,004 / 2,357 clusters and Rating N=23,555 / 2,376 clusters; max |diff|=0.00049, within 3-decimal rounding).

| Parameter / Quantity | Published Est. | Reproduced Est. | Abs. Diff | Published SE | Reproduced SE | Rel. SE Diff | Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| [FC Peor] Goods::Medicine | -0.0820 | -0.0825 | 0.00049 | 0.0090 | 0.0094 | 4.37% | Appendix Table A4 Col 1 (lm.cluster CR1) |
| [FC Peor] Goods::Roads | -0.1000 | -0.0999 | 0.00009 | 0.0090 | 0.0095 | 5.41% | Appendix Table A4 Col 1 (lm.cluster CR1) |
| [FC Peor] Goods::Dispute resolution | -0.0710 | -0.0710 | 0.00004 | 0.0090 | 0.0093 | 2.98% | Appendix Table A4 Col 1 (lm.cluster CR1) |
| [FC Peor] Rules::Reflect local traditions | -0.0510 | -0.0512 | 0.00025 | 0.0080 | 0.0081 | 1.86% | Appendix Table A4 Col 1 (lm.cluster CR1) |
| [FC Peor] Rules::Consults with local leaders | -0.0600 | -0.0597 | 0.00026 | 0.0080 | 0.0081 | 1.23% | Appendix Table A4 Col 1 (lm.cluster CR1) |
| [FC Peor] Support::Community members | -0.0110 | -0.0109 | 0.00008 | 0.0080 | 0.0081 | 0.99% | Appendix Table A4 Col 1 (lm.cluster CR1) |
| [FC Peor] Support::Friends and family | -0.0160 | -0.0165 | 0.00047 | 0.0080 | 0.0080 | 0.60% | Appendix Table A4 Col 1 (lm.cluster CR1) |
| [FC Peor] Punishment::Little violence | -0.1310 | -0.1306 | 0.00039 | 0.0070 | 0.0069 | 1.07% | Appendix Table A4 Col 1 (lm.cluster CR1) |
| [FC Peor] Ideology::Left-wing | 0.0180 | 0.0178 | 0.00017 | 0.0080 | 0.0082 | 1.92% | Appendix Table A4 Col 1 (lm.cluster CR1) |
| [FC Peor] Ideology::Right-wing | 0.0030 | 0.0025 | 0.00047 | 0.0080 | 0.0082 | 2.24% | Appendix Table A4 Col 1 (lm.cluster CR1) |
| [Rating Negativo] Goods::Medicine | -0.1380 | -0.1384 | 0.00036 | 0.0250 | 0.0246 | 1.66% | Appendix Table A4 Col 2 (lm.cluster CR1) |
| [Rating Negativo] Goods::Roads | -0.1780 | -0.1778 | 0.00021 | 0.0250 | 0.0254 | 1.57% | Appendix Table A4 Col 2 (lm.cluster CR1) |
| [Rating Negativo] Goods::Dispute resolution | -0.1520 | -0.1520 | 0.00001 | 0.0250 | 0.0250 | 0.02% | Appendix Table A4 Col 2 (lm.cluster CR1) |
| [Rating Negativo] Rules::Reflect local traditions | -0.1000 | -0.0999 | 0.00008 | 0.0210 | 0.0209 | 0.29% | Appendix Table A4 Col 2 (lm.cluster CR1) |
| [Rating Negativo] Rules::Consults with local leaders | -0.1420 | -0.1423 | 0.00026 | 0.0210 | 0.0215 | 2.35% | Appendix Table A4 Col 2 (lm.cluster CR1) |
| [Rating Negativo] Support::Community members | -0.0540 | -0.0536 | 0.00035 | 0.0210 | 0.0209 | 0.58% | Appendix Table A4 Col 2 (lm.cluster CR1) |
| [Rating Negativo] Support::Friends and family | -0.0530 | -0.0530 | 0.00002 | 0.0220 | 0.0218 | 0.96% | Appendix Table A4 Col 2 (lm.cluster CR1) |
| [Rating Negativo] Punishment::Little violence | -0.2620 | -0.2621 | 0.00011 | 0.0190 | 0.0195 | 2.61% | Appendix Table A4 Col 2 (lm.cluster CR1) |
| [Rating Negativo] Ideology::Left-wing | -0.0170 | -0.0175 | 0.00045 | 0.0210 | 0.0212 | 0.97% | Appendix Table A4 Col 2 (lm.cluster CR1) |
| [Rating Negativo] Ideology::Right-wing | -0.0400 | -0.0396 | 0.00043 | 0.0210 | 0.0214 | 1.97% | Appendix Table A4 Col 2 (lm.cluster CR1) |

## 4. Original Authors' Subgroup Heterogeneity Analysis (for A5 Task 6)
- **Reported in Paper/Appendix:** `true`
- **Preserved `mod_*` Columns in `harmonized.parquet`:** `mod_left, mod_rural, mod_victim, mod_woman`
- **Summary of Authors' Subgroup Tests & Conclusions:** Main paper and Appendix test heterogeneity by historical armed-group territorial control, state presence, victimization, and ideology (sample_stratum=Region, mod_rural, mod_woman, mod_victim, mod_left preserved).

## 5. Licensing, PII Audit & Harmonization Integrity Sign-Off
- **Automated & Manual PII Audit:** **PASSED** (`pii_check_passed = true`). Zero direct identifiers (names, emails, IPs, GPS coordinates, platform worker IDs) or elite quasi-identifiers retained. Raw respondent IDs replaced with synthetic sequential keys (`resp_00001`–`resp_02357`).
- **Blinding Attestation:** Strictly blinded to $C$, $\hat\sigma_\tau^2$, heterogeneity test $p$-values, and clustered-to-HC2 SE ratios throughout screening, reproduction, and harmonization.
- **Harmonized Artifact:** `data/debruin2025_apsr/harmonized.parquet` (SHA-256: `47b114adf1f3ab0411bec3830cab8e0d5e61f7b9d0f2023f1139b28d32413f72`)
