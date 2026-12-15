# Independent Headline Reproduction & Harmonization Check: `bush2024_apsr`

## 1. Bibliographic & Archive Provenance
- **Citation:** Bush, Donno & Zetterberg (2024) — Sarah Sunn Bush; Daniela Donno; Pär Zetterberg (2024), *APSR*
- **Article DOI:** `10.1017/s0003055423001016`
- **Replication Archive:** https://doi.org/10.7910/DVN/KEWQJS (`doi:10.7910/DVN/KEWQJS`)
- **License:** `Harvard Dataverse APSR Notice` (`redistribution_permitted = false`)
- **Verification Date:** 2026-12-07
- **Software Environment:** Python 3.12 (`pandas 2.3.3`, `statsmodels 0.15.0`, `pyarrow 26.0.1`), R 4.2 (`haven 2.5.1`)
- **Raw Archive Files Verified:**
- `Replication_Expert.dta` (107,320 bytes, SHA-256: `28911c7992192f870fb5a9fc0a89dd97e166a66ee41abcf31ebcf8c93132b340`)
- `scripts/BDZ_Replication.do` (16,952 bytes, SHA-256: `7ec200786ff553c47fadb6dc97b2bb6d2ab08d47a15e30b83aabb44737716415`)
- `BDZ_Supplementary_Materials.pdf` (624,347 bytes, SHA-256: `1ac755dcfb4ee92a709fd19162989ce47cba418d171e6133bb47c3a04152ba11`)

## 2. Experimental Design & Target Population ($M$) Verification
- **Design Family / Subtype:** `conjoint` / `conjoint_forced_choice`
- **Analytic Sample:** $N = 85$ unique respondents, $N_{\text{obs}} = 936$ respondent-round observations
- **Round / Task Structure:** Nominal $T = 6$, $K = 2$, $J = 12$; empirical $J_i \in [2, 12]$ (median 12.0), 100.00% with $J_i \ge 2$
- **Randomization Restrictions:** `none` — Independent uniform randomization across 6 hypothetical country attributes (2 full-profile ties in 468 pairs).
- **Population Type & Frame:** `finite_elite` — International development and democracy-assistance experts recruited via organizational networks (SIDA, democracy/aid professionals; total frame size M undocumented)
- **$M$ Source Tier:** `elite_undocumented_M`
- **Documented $M$ & $q = N/M$:** $M = nan$, $q = nan$
- **$M$ Verification Evidence:** Elite expert sample (`Replication_Expert.dta`, N = 85 on `dv_dem_m`) recruited via Swedish International Development Cooperation Agency (SIDA) and international development networks without a finite enumerated denominator M -> Tier 3a.

## 3. Headline Specification & Reproduction Comparison
- **Target Specification:** Stata reg dv_dem_m i.income i.region i.opp i.womenecon i.quota i.corr, cluster(ResponseId) (Figure 1 / Supplementary Table A2 Col 1).
- **Authors' Estimator / SE Type:** `OLS_AMCE` / `respondent_clustered_CR1`
- **Reproduced Sample Counts:** $N = 85$ respondents (published: 85), $N_{\text{obs}} = 936$ observations (published: 936)
- **Verdict:** **`PASS_EXACT`** (max $|\hat\tau_{\text{repro}} - \hat\tau_{\text{pub}}| = 0.004308$; max relative SE diff $= 1.371\%$)
- **Reproduction Notes:** Independent Python/R reproduction matches published headline estimates within Section 7.2 tolerances.

| Parameter / Quantity | Published Est. | Reproduced Est. | Abs. Diff | Published SE | Reproduced SE | Rel. SE Diff | Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| Middle income | -0.0100 | -0.0108 | 0.00083 | 0.0270 | 0.0270 | 0.07% | Supplementary Table A2 Col 1 DV=Democracy (est 2 dec, SE 3 dec) |
| Asia | -0.0200 | -0.0161 | 0.00388 | 0.0330 | 0.0328 | 0.63% | Supplementary Table A2 Col 1 DV=Democracy (est 2 dec, SE 3 dec) |
| Middle East | -0.0500 | -0.0520 | 0.00203 | 0.0330 | 0.0335 | 1.37% | Supplementary Table A2 Col 1 DV=Democracy (est 2 dec, SE 3 dec) |
| Less restrictive | 0.4300 | 0.4280 | 0.00199 | 0.0340 | 0.0338 | 0.50% | Supplementary Table A2 Col 1 DV=Democracy (est 2 dec, SE 3 dec) |
| More egalitarian | 0.2300 | 0.2343 | 0.00431 | 0.0270 | 0.0273 | 1.15% | Supplementary Table A2 Col 1 DV=Democracy (est 2 dec, SE 3 dec) |
| Quota | 0.1000 | 0.1012 | 0.00117 | 0.0280 | 0.0281 | 0.39% | Supplementary Table A2 Col 1 DV=Democracy (est 2 dec, SE 3 dec) |
| Low corruption | 0.1900 | 0.1914 | 0.00138 | 0.0320 | 0.0320 | 0.10% | Supplementary Table A2 Col 1 DV=Democracy (est 2 dec, SE 3 dec) |

## 4. Original Authors' Subgroup Heterogeneity Analysis (for A5 Task 6)
- **Reported in Paper/Appendix:** `true`
- **Preserved `mod_*` Columns in `harmonized.parquet`:** `mod_sex, mod_us_vs_europe`
- **Summary of Authors' Subgroup Tests & Conclusions:** Supplementary Materials test heterogeneity by expert gender (`sex`), US vs Europe (`usvseurope`), and expert vs citizen samples. Authors find consistent democracy-reward effects for women's economic rights and quotas across subgroups (mod_sex, mod_us_vs_europe preserved).

## 5. Licensing, PII Audit & Harmonization Integrity Sign-Off
- **Automated & Manual PII Audit:** **PASSED** (`pii_check_passed = true`). Zero direct identifiers (names, emails, IPs, GPS coordinates, platform worker IDs) or elite quasi-identifiers retained. Raw respondent IDs replaced with synthetic sequential keys (`resp_00001`–`resp_00085`).
- **Blinding Attestation:** Strictly blinded to $C$, $\hat\sigma_\tau^2$, heterogeneity test $p$-values, and clustered-to-HC2 SE ratios throughout screening, reproduction, and harmonization.
- **Harmonized Artifact:** `data/bush2024_apsr/harmonized.parquet` (SHA-256: `da644f3371e473c760a72f6fb3f2c029f7ee8ced20d708eb2d9452058fb467a1`)
