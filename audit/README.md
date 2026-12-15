# Empirical Audit (`audit/`) — Phase 3 Handoff & Verification

**Owner:** A5 — Empirical Audit (`05 A5 Audit`)  
**Status:** Complete & Verified (Post-Gate 2 Unblinding; Gate 3 Patch Applied; ready for Gate 3 PI sign-off & A8 Phase 4 manuscript integration)  
**Pre-Registered Plan:** `audit/analysis_plan.md` (v1.0, immutable SHA-256 `b67b23771488e635301308dd4fa050de7dc1e3661b721dd117e40e0c5725ed06`)

---

## 1. Handoff Headline Metrics

| Quantity | Value | Notes |
|---|---:|---|
| Studies / Respondents / Rows | **33 / 61,475 / 608,517** | 33/33 `harmonized.parquet` SHA-256 verified |
| Contrasts (Total / Estimable) | **426 / 419** | 7 structurally unidentifiable task-constant FC contrasts flagged |
| Median $R_{\mathrm{CR0/base}}$ (Contrast / Study) | **1.0241 / 1.0212** | Contrast IQR `1.0049–1.0654` |
| Median $\mathrm{SE}_{\mathrm{C2}}(q{=}0) / \mathrm{SE}_{\mathrm{C3}}(q{=}1)$ | **1.0323** | Rating conjoints `1.1174`; FC $K\ge 2$ `1.0306` |
| 95% Significance Flips ($q=0 \to 1$, C2 / C3) | **9/419 (2.15%) / 12/419 (2.86%)** | Across 8 / 9 studies; all 12 `gain_sig` |
| 95% Significance Flips at Documented $q$ (Tier 1) | **0/80 (0.00%)** | `toral2024_ajps` ($q=0.892$): −5.1% med / −10.2% max SE reduction |
| C4 BH-FDR Persistent Heterogeneity ($q^{\mathrm{BH}} \le 0.05$) | **169/419 (40.33%)** | **26/33 (78.8%)** studies; Conjoint `40.33%` vs. Non-conjoint `40.35%` |
| Median $\hat\sigma_\tau / |\hat\tau|$ (All / $q=0$-Sig) | **2.06× / 1.52×** | 70.0% of $q=0$-significant contrasts have $\hat\sigma_\tau \ge |\hat\tau|$ |
| C4 vs. R `lme4` Speed & Concordance | **56.1× faster (`38.9s` vs. `2,183s`)** | 70.6% BH agreement ($\kappa=0.398$, McNemar $p=0.279$); 36.0% `lme4` singular |
| Share of C4 Heterogeneity Explained by Authors' `mod_*` | **Median 4.92%** (IQR `0.0%–18.4%`) | **154/159 finite (96.9%; 94.5% of 163)** remain $p<0.05$ after Lin conditioning |

---

## 2. Explicit Escalation-Trigger Audit (`roles/A5_audit.md` & `analysis_plan.md` §7.1)

| Escalation Trigger | Threshold | Observed Result | Triggered? |
|---|---|---|---|
| **1. Headline conclusions hinge on 1–2 studies (S1 LOSO / Top-2)** | Single-study drop shifts `flip_C3` $\ge 5$ pp or `C4_BH` $\ge 10$ pp | Max single-study shift: **0.43 pp** on `flip_C3` (`worldbank2024_apsr`), **3.76 pp** on `C4_BH` (`frederiksen2024_jop`). Dropping top-2 contrast studies: `flip_C3 = 2.87%`, `C4_BH = 44.54%`; dropping top-2 C4-count studies: `C4_BH = 34.15%` across 24 studies. | **No (`False`)** |
| **2. Forced-choice cross-task correction materially alters qualitative conclusions (S2a)** | Cross-task vs. naive shifts `C4_BH` $\ge 10$ pp, `flip_C2` $\ge 5$ pp, or reverses median sign of $C$ | `C4_BH` diff = **+1.61 pp** (`37.30%` vs. `35.69%`); `flip_C2` diff = **-0.32 pp** (`2.25%` vs. `2.57%`); same positive median sign (`5.97e-06` vs. `6.91e-06`). Illustrative bias persists on 14/311 contrasts where $\widehat{C}_{\mathrm{naive}} < 0$ while $\widehat{C}_{\mathrm{cross}} > 0$. | **No (`False`)** |
| **3. Widespread lag-1 carryover contamination (S3a)** | BH-significant lag-1 carryover in $> 25\%$ of eligible studies | **5/24 (20.8%)** eligible studies (13/335 contrasts); non-adjacent $\hat\sigma_\tau^2$ Spearman $\rho = 0.788$ vs. primary. | **No (`False`)** |
| **4. Package execution / parity failure** | Unresolved crash, `V_lin(1) <= 0` failure, or unexplained parity break | **0/33** package errors; **0/419** `V_lin(1) <= 0`; **15/15** exact-AMCE studies match `repro_check.md` within $\le 5\times 10^{-5}$. | **No (`False`)** |

---

## 3. Deliverables Inventory & SHA-256 Checksums

| File                                               | Size (bytes)   | SHA-256 (first 16 hex)   | Description                                                             |
|:---------------------------------------------------|:---------------|:-------------------------|:------------------------------------------------------------------------|
| `audit/analysis_plan.md`                           | 60,933         | `b67b23771488e635...`    | Frozen Phase 2 pre-analysis plan (immutable)                            |
| `audit/results.parquet`                            | 323,504        | `489679181aff3bb3...`    | Master contrast-level audit table (426 rows × 135 cols)                 |
| `audit/results.csv`                                | 750,552        | `f91e0913f2bd2803...`    | Companion CSV of master contrast-level table (426 rows × 135 cols)      |
| `audit/study_summary.csv`                          | 15,715         | `60ee544504982505...`    | Equal-weighted study-level summary (33 rows × 42 cols)                  |
| `audit/lme4_comparison.csv`                        | 3,173          | `0727647621cde423...`    | C4 vs. R lme4 benchmark summary (7 strata)                              |
| `audit/subgroup_comparison.csv`                    | 2,966          | `d79f472850781156...`    | Track 1 & Track 2 author subgroup heterogeneity comparison (15 rows)    |
| `audit/sensitivity_summary.csv`                    | 3,831          | `ee7e56a3a87d15e7...`    | Pre-registered S1–S7 sensitivity & escalation table (10 checks)         |
| `audit/summary.md`                                 | 67,207         | `28e79ba9a78a238f...`    | Complete Phase 3 empirical audit report                                 |
| `audit/assets/fig1_se_ratios_and_flips.png`        | 489,847        | `0adb7ff351fd1899...`    | Figure 1 raster (300 DPI PNG): SE ratios & Tier-1 curves                |
| `audit/assets/fig1_se_ratios_and_flips.svg`        | 66,537         | `4be336d0ce21984a...`    | Figure 1 vector (SVG)                                                   |
| `audit/assets/fig2_c4_heterogeneity_landscape.png` | 652,782        | `492c1b82415c7334...`    | Figure 2 raster (300 DPI PNG): 33-study C4 landscape & magnitudes       |
| `audit/assets/fig2_c4_heterogeneity_landscape.svg` | 105,437        | `6ec8acffa4e38201...`    | Figure 2 vector (SVG)                                                   |
| `audit/assets/fig3_lme4_and_moderators.png`        | 579,812        | `86f7e2e25614f528...`    | Figure 3 raster (300 DPI PNG): lme4 benchmark & unmodeled heterogeneity |
| `audit/assets/fig3_lme4_and_moderators.svg`        | 96,960         | `dc241231c05c3ef3...`    | Figure 3 vector (SVG)                                                   |
| `audit/assets/fig4_sensitivity_and_loso.png`       | 539,397        | `f9420bb8056522fc...`    | Figure 4 raster (300 DPI PNG): LOSO stability & S2–S7 robustness        |
| `audit/assets/fig4_sensitivity_and_loso.svg`       | 80,468         | `b2ad22922b9840c0...`    | Figure 4 vector (SVG)                                                   |

### Full SHA-256 Checksums (Phase 3 Audit Artifacts)

```text
b67b23771488e635301308dd4fa050de7dc1e3661b721dd117e40e0c5725ed06  audit/analysis_plan.md
489679181aff3bb367419c11a658147cecd7b90664d1503110a0fcf3f2cca63d  audit/results.parquet
f91e0913f2bd2803cf0088be3ec3cdcb54b67592099d90d54f440c66136db578  audit/results.csv
60ee544504982505e664dea63e7f8e9fff3f1eac8cc656f6b6f31401e379fb4d  audit/study_summary.csv
0727647621cde423379046b4bec0c3818e122c1fdb962b658974db5846d03e81  audit/lme4_comparison.csv
d79f4728507811569d97d875f0d724708d83980f23bd588f07d3a120db920d43  audit/subgroup_comparison.csv
ee7e56a3a87d15e776668753f009723dd3411e7e71708ba3521d5e66145d6208  audit/sensitivity_summary.csv
28e79ba9a78a238f7bd79b7db6379167a507803032d1332737779dac22e552ff  audit/summary.md
0adb7ff351fd18990c7da579c0f0d00e15982cdfb1c6f6716f37c64594d27fef  audit/assets/fig1_se_ratios_and_flips.png
4be336d0ce21984ab39afdd5ae471f473277cefacec642d10447eb4587c93a9a  audit/assets/fig1_se_ratios_and_flips.svg
492c1b82415c73344e4425bc2958aa9a8518ad5bee2a4f2125e187bd631f7dfc  audit/assets/fig2_c4_heterogeneity_landscape.png
6ec8acffa4e38201b3ec5e5f203dcd30d12194e97b18648ef513add47e688591  audit/assets/fig2_c4_heterogeneity_landscape.svg
86f7e2e25614f528be1e75f91846aa3092710edcc8628647c2d76b51d51e30e9  audit/assets/fig3_lme4_and_moderators.png
dc241231c05c3ef3a411bdf69fb9bf15ad2cdb2e554d0df2a596c6e0deed2a71  audit/assets/fig3_lme4_and_moderators.svg
f9420bb8056522fcadea68b1b5b99e8aa608e6c52f762422f7b43107f6a7a418  audit/assets/fig4_sensitivity_and_loso.png
b2ad22922b9840c01340e80831b17e863ec43deb7b1acee16161559c564bb783  audit/assets/fig4_sensitivity_and_loso.svg
```

---

## 4. Known Limits & Methodological Caveats

1. **Small-$(N, J)$ C4b Symmetric Wald CI Skewness (Gate 2 Escalation 1):** Symmetric influence-function Wald CIs (`ci_low_sigma_sq_95`, `ci_high_sigma_sq_95`) can exhibit left-tail under-coverage in small samples (e.g., `bush2024_apsr`, $N=85$; `jiang2026_apsr`, $N=159$) due to finite-sample right skewness of $\hat\sigma_\tau^2$. All headline C4 significance claims therefore use the calibrated one-sided variance-gap tests (`T` / `T_IF`).
2. **Seven Structurally Unidentifiable Task-Constant Forced-Choice Contrasts:** `attr_dimension` (3 levels, `jiang2026_apsr`) and `attr_court_type` (4 levels, `driscoll2022_jop`) do not vary within paired forced-choice tasks ($\Delta X_{it} \equiv 0$). They remain in `audit/results.parquet` flagged `est_status = "task_constant_forced_choice"` and are excluded from primary denominators ($n=419$).
3. **`frederiksen2024_jop` `lme4` Fallback 1:** On this 239,356-row 5-country dataset, correlated random-slope REML timed out on a single worker; pre-registered §5.2 Fallback 1 uncorrelated random slopes `(1|respondent) + (0 + xc|respondent)` + 50:50 ML LRT was used across 14 sharded workers, achieving 28/28 convergence.
4. **Raw vs. Scale-Normalized `lme4` Variance Regression:** Unnormalized OLS of $\hat\sigma_{\tau,\mathrm{C4}}^2$ on $\hat\sigma_{\tau,\mathrm{lme4}}^2$ (`6.845`) is dominated by a single 0–100 feeling-thermometer study (`animosity2020_ajps`, $\mathrm{SD}(Y) = 24.84$). Scale-normalized by $\mathrm{Var}(Y)$, the OLS slope is **`0.833`** (`0.966` in non-conjoint RM).
5. **Track 2 Non-Finite Lin-Residual Cells:** 6 of 410 contrasts (`4/163` C4 BH-significant) had collinear treatment×moderator design matrices under full Lin interaction (`estimate_covariate_adjusted(..., lin=True)`); both finite (`154/159 = 96.9%`) and total (`154/163 = 94.5%`) residual-significance rates are reported.
6. **Undocumented Elite Sampling Frames (Tier 3a):** Four elite studies (`bush2024_apsr`, `heinzel2026_jop`, `jiang2026_apsr`, `youthwings2026_jop`; $n=27$ contrasts) do not publish an exact population frame size $M$, so their `q_documented` is `NaN` and finite-population inference is bounded via $q=0$, $q=1$, and $q^*$ thresholds rather than an empirical $q$.
7. **Non-Pooled Author Headline Specifications:** 18 studies in `repro_check.md` reported Marginal Means, subgroup-split regressions, interaction models, or minor FE/weighting differences rather than pooled main-effect AMCEs; exact-spec parity (`|tau_hat_repro_diff| <= 1e-4`) holds across all 15 pooled-AMCE studies (`0/168` exact-matched flips vs. `se_orig`).

---

## 5. Reproduction Commands

```bash
# Re-verify all 52 frozen Gate 1/Phase 2 artifacts (must pass 52/52 OK)
make verify-integrity

# Verify Makefile DAG acyclicity and phony-prerequisite hygiene
make verify-dag

# Verify Phase 3 audit outputs, schemas, checksums, and non-empty deliverables
make verify-audit

# Full deterministic regeneration of pkg-based audit outputs, figures, and reports
# (Note: R lme4 step is compute-intensive; see audit/scripts/run_lme4_worker.R)
make audit
```
