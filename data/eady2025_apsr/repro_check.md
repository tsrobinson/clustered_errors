# Independent Headline Reproduction & Harmonization Check: `eady2025_apsr`

## 1. Bibliographic & Archive Provenance
- **Citation:** Eady & Rasmussen (2025) — Gregory Eady; Anne Rasmussen (2025), *APSR*
- **Article DOI:** `10.1017/s0003055424001205`
- **Replication Archive:** https://doi.org/10.7910/DVN/B3UBXR (`doi:10.7910/DVN/B3UBXR`)
- **License:** `CC0 1.0` (`redistribution_permitted = true`)
- **Verification Date:** 2026-12-07
- **Software Environment:** Python 3.12 (`pandas 2.3.3`, `statsmodels 0.15.0`, `pyarrow 26.0.1`), R 4.2 (`haven 2.5.1`)
- **Raw Archive Files Verified:**
- `Paired_Conjoint_Data.rds` (22,180,516 bytes, SHA-256: `7c1f55ba53848f183c91a0af3ea29dad75b7f2f65284f1a4db97b8b5ca10bb8f`)
- `DK Pop Data.csv` (103,467 bytes, SHA-256: `b357ebe54bbdffd8596cd86f675715071a396b40f552abef75290e898e714eba`)
- `Appendix.pdf` (643,414 bytes, SHA-256: `6385843aa0d352fd46606e20674249d641519499246bc553ecd5dcf933e1047b`)
- `scripts/2_Paired_Conjoint_Analysis.R` (123,962 bytes, SHA-256: `0b3a0fd604897444e39117e282328935be18f744be68009680ca193fa053b5ae`)

## 2. Experimental Design & Target Population ($M$) Verification
- **Design Family / Subtype:** `conjoint` / `conjoint_forced_choice`
- **Analytic Sample:** $N = 2,153$ unique respondents, $N_{\text{obs}} = 19,012$ respondent-round observations
- **Round / Task Structure:** Nominal $T = 5$, $K = 2$, $J = 10$; empirical $J_i \in [2, 10]$ (median 10.0), 100.00% with $J_i \ge 2$
- **Randomization Restrictions:** `none` — Uniform independent randomization across 6 attributes (3 full-profile ties in 9321 pairs; zero-tie attributes: []).
- **Population Type & Frame:** `finite_elite` — Elected national and local politicians in Belgium (Flanders/Brussels, M=6,659), Chile (M=2,700), Denmark (Folketing + municipal/regional councils, M=2,833), and US (CivicPulse local policymakers, M=11,126)
- **$M$ Source Tier:** `author_exact_frame`
- **Documented $M$ & $q = N/M$:** $M = 23318.0$, $q = 0.092332$
- **$M$ Verification Evidence:** Verified directly in Appendix.pdf §C.2 (BE=6,659 invited; CL=2,700 contacted; US=11,126 invited by CivicPulse) and DK Pop Data.csv (2,833 rows matching 1,049/2,833 = 37% response rate in §C.2). Pooled M = 23,318; analytic conjoint N = 2,153 (q = 0.0923). Country-specific q: DK 740/2,833=0.2612, BE 742/6,659=0.1114, CL 199/2,700=0.0737, US 472/11,126=0.0424 (preserved in sample_stratum).

## 3. Headline Specification & Reproduction Comparison
- **Target Specification:** cregg::amce(chose_profile ~ text_pol + text_user + party_pol_copartisan + woman_user + woman_pol + gendered, id = ~id) on Pooled Politician sample (Figure 3 / Appendix Table N15).
- **Authors' Estimator / SE Type:** `OLS_AMCE` / `respondent_clustered_CR1`
- **Reproduced Sample Counts:** $N = 2,153$ respondents (published: 2153), $N_{\text{obs}} = 19,012$ observations (published: 19012)
- **Verdict:** **`PASS_EXACT`** (max $|\hat\tau_{\text{repro}} - \hat\tau_{\text{pub}}| = 0.000412$; max relative SE diff $= 4.893\%$)
- **Reproduction Notes:** Independent Python/R reproduction matches published headline estimates within Section 7.2 tolerances.

| Parameter / Quantity | Published Est. | Reproduced Est. | Abs. Diff | Published SE | Reproduced SE | Rel. SE Diff | Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| Woman politician | 0.0670 | 0.0673 | 0.00027 | 0.0070 | 0.0071 | 0.85% | Table N15 Pooled Politicians (3 dec) |
| Gendered text | 0.0770 | 0.0770 | 0.00004 | 0.0070 | 0.0071 | 1.61% | Table N15 Pooled Politicians (3 dec) |
| Man user | 0.0060 | 0.0061 | 0.00012 | 0.0070 | 0.0070 | 0.60% | Table N15 Pooled Politicians (3 dec) |
| Co-partisan | 0.0010 | 0.0010 | 0.00001 | 0.0080 | 0.0084 | 4.89% | Table N15 Pooled Politicians (3 dec) |
| Politician text 2 | -0.0070 | -0.0066 | 0.00041 | 0.0230 | 0.0227 | 1.20% | Table N15 Pooled Politicians (3 dec) |
| Politician text 3 | -0.0060 | -0.0059 | 0.00010 | 0.0230 | 0.0222 | 3.29% | Table N15 Pooled Politicians (3 dec) |

## 4. Original Authors' Subgroup Heterogeneity Analysis (for A5 Task 6)
- **Reported in Paper/Appendix:** `true`
- **Preserved `mod_*` Columns in `harmonized.parquet`:** `mod_resp_gender, mod_resp_left_wing`
- **Summary of Authors' Subgroup Tests & Conclusions:** Appendix E.2, H, I, K test heterogeneity by respondent gender, ideology (left-wing vs center/right), country, and local vs national office. Authors find women politicians perceive gendered toxicity as somewhat more toxic than men politicians, while left/right and cross-country AMCEs are directionally consistent (mod_resp_gender, mod_resp_left_wing, sample_stratum preserved).

## 5. Licensing, PII Audit & Harmonization Integrity Sign-Off
- **Automated & Manual PII Audit:** **PASSED** (`pii_check_passed = true`). Zero direct identifiers (names, emails, IPs, GPS coordinates, platform worker IDs) or elite quasi-identifiers retained. Raw respondent IDs replaced with synthetic sequential keys (`resp_00001`–`resp_02153`).
- **Blinding Attestation:** Strictly blinded to $C$, $\hat\sigma_\tau^2$, heterogeneity test $p$-values, and clustered-to-HC2 SE ratios throughout screening, reproduction, and harmonization.
- **Harmonized Artifact:** `data/eady2025_apsr/harmonized.parquet` (SHA-256: `ccf0142b1f213702807d2389ba65230e4849781311c2d2dd1141c4e0ebf7eabd`)
