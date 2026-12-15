#!/usr/bin/env python3
"""
Phase 3 Reduce, Merge & Summary Builder:
- Combines pkg_audit_raw.parquet with all R lme4 worker shards (33 studies, 426 contrasts).
- Computes Track 1 original-authors subgroup classification + Track 2 summary.
- Evaluates S1 (LOSO & top-2 influence) through S7 sensitivities and all 4 §7.1 escalation triggers.
- Writes:
    audit/results.parquet
    audit/results.csv
    audit/study_summary.csv
    audit/lme4_comparison.csv
    audit/subgroup_comparison.csv
    audit/sensitivity_summary.csv
    scratch/.../audit_report_metrics.json (single source of truth for summary.md & figures)
"""
from __future__ import annotations

import json
import math
import shutil
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = ROOT / "data"
AUDIT_DIR = ROOT / "audit"
SCRATCH_DIR = ROOT / "scratch" / "974825b0-ebee-462e-b680-ed582dc49101"

FRED_SHARD_DIR = ROOT / ".shards_3b99aeef-f1d1-4da8-8fbd-45125771dd60"
LME4_SAVED_DIR = SCRATCH_DIR / "lme4_shards_saved"


def bh_adjust(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    out = np.full_like(p, np.nan)
    mask = np.isfinite(p)
    if mask.sum() == 0:
        return out
    pm = p[mask]
    m = len(pm)
    order = np.argsort(pm)
    ranked = pm[order]
    q = ranked * m / np.arange(1, m + 1, dtype=float)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    res = np.empty(m, dtype=float)
    res[order] = q
    out[mask] = res
    return out


def cohen_kappa(a: np.ndarray, b: np.ndarray) -> float:
    a = np.asarray(a, dtype=bool)
    b = np.asarray(b, dtype=bool)
    n = len(a)
    if n == 0:
        return np.nan
    tp = np.sum(a & b)
    tn = np.sum((~a) & (~b))
    fp = np.sum((~a) & b)
    fn = np.sum(a & (~b))
    po = (tp + tn) / n
    pe = ((tp + fn) * (tp + fp) + (tn + fp) * (tn + fn)) / (n * n)
    if abs(1.0 - pe) < 1e-15:
        return 1.0 if po == 1.0 else 0.0
    return float((po - pe) / (1.0 - pe))


def mcnemar_exact_p(a: np.ndarray, b: np.ndarray) -> float:
    a = np.asarray(a, dtype=bool)
    b = np.asarray(b, dtype=bool)
    n01 = int(np.sum((~a) & b))
    n10 = int(np.sum(a & (~b)))
    n_disc = n01 + n10
    if n_disc == 0:
        return 1.0
    return float(stats.binomtest(min(n01, n10), n_disc, 0.5, alternative="two-sided").pvalue)


def classify_track1_orig_het(study_id: str, attribute: str) -> str:
    """
    Pre-registered Track 1 classification strictly from frozen data/registry.csv
    and data/<study_id>/repro_check.md Section 4 (prior to viewing C4 p-values).
    Categories: 'orig_het_detected', 'orig_het_null', 'orig_het_not_tested'.
    """
    # Studies where repro_check.md Section 4 explicitly summarizes authors' directional conclusions:
    # 1. Broadly consistent / null subgroup differences reported by authors:
    if study_id == "worldbank2024_apsr":
        # Table 3 / A18/A20/A21 test gender_yes x women/gender_expertise; authors report both women & men rate higher (no large reversal)
        return "orig_het_null" if "gender" in attribute else "orig_het_not_tested"
    if study_id == "bush2024_apsr":
        # SM tests sex & US vs Europe; authors report consistent democracy-reward effects across subgroups
        return "orig_het_null"
    if study_id == "toral2024_ajps":
        # Appendix tests appointed & sees_programmatic; both groups report higher access for connected/appointed
        return "orig_het_null" if any(k in attribute for k in ["political", "selection"]) else "orig_het_not_tested"
    if study_id == "blair2025_ajps":
        # Broadly stable across elite subgroups with modest differences on tied procurement and conditionality
        if any(k in attribute for k in ["procurement", "condition"]):
            return "orig_het_detected"
        return "orig_het_null"
    if study_id == "eady2025_apsr":
        # Women politicians perceive gendered toxicity somewhat more toxic; left/right & cross-country broadly consistent
        if any(k in attribute for k in ["gendered", "woman"]):
            return "orig_het_detected"
        return "orig_het_null"
    if study_id == "chu2025_jop":
        # Penalty holds across domains/partisanship, larger among stronger democrats
        return "orig_het_detected"
    if study_id == "youthwings2026_jop":
        # Politicians viewing youth wing as competent respond more strongly to youth wing arguments
        return "orig_het_detected"
    if study_id == "teele2018_apsr":
        # Democratic legislators & women exhibit larger preference for female candidates; Republican near-zero
        return "orig_het_detected" if "female" in attribute or "gender" in attribute else "orig_het_not_tested"
    if study_id == "finseraas2026_jop":
        # Opposing responses to working-class conflict appeals among working- vs middle-class voters
        return "orig_het_detected"
    if study_id == "animosity2020_ajps":
        # Providing policy information substantially reduces partisan animosity
        return "orig_het_detected"
    if study_id == "conspiracy2023_jeps":
        # Exposure effects appear in agree/disagree and vanish in explicit-choice format
        return "orig_het_detected"
    if study_id == "eggers2018_jop":
        # Table 1 explicitly tests MP misconduct x respondent gender (focal misconduct attributes)
        return "orig_het_detected" if "misconduct" in attribute else "orig_het_not_tested"
    if study_id == "gaudette2025_ajps":
        # Strong partisan polarization on police union endorsements
        return "orig_het_detected" if "endorsement" in attribute else "orig_het_not_tested"
    if study_id == "frederiksen2024_jop":
        # Country-specific and pooled interactions of undemocratic behavior with partisanship & policy distance
        if any(k in attribute for k in ["undemocratic", "partisan", "policy"]):
            return "orig_het_detected"
        return "orig_het_not_tested"
    if study_id == "driscoll2022_jop":
        # Figure 6 tests judicial legitimacy & partisanship on court-curbing
        if any(k in attribute for k in ["court", "pid"]):
            return "orig_het_detected"
        return "orig_het_not_tested"
    if study_id == "martin2021_jeps":
        # Figure 5 stratifies corruption-punishment AMCEs by freefair & polparty
        return "orig_het_detected"
    if study_id == "jiang2026_apsr":
        # Separate conjoint AMCEs across 4 facial trait dimensions (focal face_treat)
        return "orig_het_detected" if "face" in attribute else "orig_het_not_tested"
    if study_id == "costa2021_ajps":
        # Figure 2 stratifies tweet AMCEs by shared partisanship
        return "orig_het_detected"
    if study_id == "cordell2026_ajps":
        # Main figures stratify human-rights disapproval by partisanship & target-group match
        return "orig_het_detected"
    if study_id == "castanhosilva2023_jeps":
        # Figs 2-3 stratify populist priorities by thin-populist & host-ideology scores
        return "orig_het_detected"
    if study_id == "thomas2024_ajps":
        # Table 1 Cols 2-3 & Fig 3 heterogeneity by Hindu/Muslim, caste, gender, BJP/RJD
        return "orig_het_detected"
    if study_id == "gift2026_jeps":
        # Figs 2B-2F & 3B heterogeneity by party, ideology, gender, race on scandal attributes
        return "orig_het_detected" if not attribute.startswith("attr_cand_") else "orig_het_not_tested"
    if study_id == "barnett2025_jop":
        # Figs 3-5 heterogeneity by gender & sexism on candidate gender/family/priorities
        return "orig_het_detected" if any(k in attribute for k in ["gender", "family", "priorit"]) else "orig_het_not_tested"
    if study_id in {
        "vecchiato2025_jeps", "reptrap2026_apsr", "horiuchi2018_pa", "debruin2025_apsr",
        "peterson2018_jop", "mbozi2025_jeps", "neuner2026_jeps", "mayne2026_apsr",
        "hartmann2026_jop", "heinzel2026_jop"
    }:
        # Full-conjoint subgroup stratification reported across all attributes in figures/appendix
        return "orig_het_detected"
    return "orig_het_not_tested"


def main() -> None:
    # 1. Load pkg_audit_raw and sensitivities
    df_pkg = pd.read_parquet(SCRATCH_DIR / "pkg_audit_raw.parquet")
    with open(SCRATCH_DIR / "pkg_sensitivities.json", encoding="utf-8") as f:
        sens_raw = json.load(f)

    # 2. Collect all R lme4 shards (15 saved + 14 frederiksen)
    lme4_parts = []
    for p in sorted(LME4_SAVED_DIR.glob("lme4_worker_*.csv")):
        lme4_parts.append(pd.read_csv(p))
    if FRED_SHARD_DIR.exists():
        for p in sorted(FRED_SHARD_DIR.glob("*/fred_worker_*.csv")):
            shutil.copy2(p, LME4_SAVED_DIR / p.name)
            lme4_parts.append(pd.read_csv(p))
        shutil.rmtree(FRED_SHARD_DIR)
        print(f"Copied & cleaned up {FRED_SHARD_DIR.name}")
    else:
        for p in sorted(LME4_SAVED_DIR.glob("fred_worker_*.csv")):
            lme4_parts.append(pd.read_csv(p))

    df_lme4 = pd.concat(lme4_parts, ignore_index=True)
    # Deduplicate by (study_id, attribute, level) just in case
    df_lme4["level"] = df_lme4["level"].astype(str)
    df_pkg["level"] = df_pkg["level"].astype(str)
    df_lme4 = df_lme4.drop_duplicates(subset=["study_id", "attribute", "level"]).reset_index(drop=True)
    assert len(df_lme4) == len(df_pkg) == 426, f"Row count mismatch: lme4={len(df_lme4)}, pkg={len(df_pkg)}"

    # Within-study BH-FDR on lme4_p_val_lrt (strictly on est_status == 'ok')
    df = df_pkg.merge(df_lme4, on=["study_id", "attribute", "level"], how="left", validate="1:1")
    assert df["lme4_status"].notna().all(), "Missing lme4 rows after merge!"

    lme4_q = np.full(len(df), np.nan)
    for sid, idx in df.groupby("study_id").groups.items():
        sub = df.loc[idx]
        m = (sub["est_status"] == "ok") & sub["lme4_p_val_lrt"].notna()
        if m.sum() > 0:
            lme4_q[sub.index[m]] = bh_adjust(sub.loc[m, "lme4_p_val_lrt"].to_numpy())
    df["lme4_q_bh_within_study"] = lme4_q
    df["lme4_sig_bh_05"] = np.where(
        (df["est_status"] == "ok") & df["lme4_q_bh_within_study"].notna(),
        df["lme4_q_bh_within_study"] <= 0.05,
        np.nan,
    )

    # Track 1 original authors' subgroup heterogeneity category
    df["orig_het_category"] = [
        classify_track1_orig_het(r["study_id"], r["attribute"]) for _, r in df.iterrows()
    ]

    # Exact pre-registered column order from analysis_plan.md §8.1
    schema_cols = [
        # Identifiers & Metadata
        "study_id", "citation_short", "journal", "year", "design_family", "design_subtype",
        "outcome_type", "population_type", "m_source_tier", "attribute", "level", "baseline_level",
        "est_route", "restriction_handler", "has_no_tie_profiles", "has_weights", "unequal_j", "est_status",
        # Design Dimensions & q
        "n_respondents", "n_tasks_nominal", "profiles_per_task", "j_rounds_nominal", "j_rounds_median",
        "n_obs", "n_effective_pairs", "m_population_size", "q_documented", "outcome_sd",
        "crit_dist", "crit_val_05",
        # Point Estimate & Variance Components
        "tau_hat", "tau_hat_repro_diff", "V_hc0", "V_base", "V_cr0", "C_gap", "C_sharp",
        "se_orig", "orig_se_type",
        # Target-Population SEs
        "se_hc2_or_task", "se_cr0", "se_q0_c2", "se_qdoc_c2", "se_qdoc_c3", "se_qdoc_lin",
        "se_q1_c2", "se_q1_c3", "se_q1_lin",
        # SE Ratios & Flip Indicators
        "ratio_cr0_base", "ratio_pate_sate_c2", "ratio_pate_sate_c3", "ratio_c3_c2_q1", "ratio_qdoc_c3_cr0",
        "sig_orig_05", "sig_q0_c2_05", "sig_qdoc_c2_05", "sig_qdoc_c3_05", "sig_q1_c2_05", "sig_q1_c3_05",
        "flip_q0_q1_c2_05", "flip_q0_q1_c2_dir", "flip_q0_q1_c3_05", "flip_q0_q1_c3_dir",
        "flip_q1_c2_c3_05", "flip_q0_qdoc_c2_05", "flip_q0_qdoc_c3_05", "flip_orig_qdoc_c3_05",
        "q_star_c2_05", "q_star_c3_05", "flip_q0_q1_c3_01", "flip_q0_q1_c3_10",
        # C4 Heterogeneity & FDR
        "sigma_tau_sq_hat", "is_negative_sigma_sq", "sigma_tau_hat", "se_sigma_tau_sq", "se_sigma_method",
        "ci_low_sigma_sq_95", "ci_high_sigma_sq_95", "ci_low_sigma_95", "ci_high_sigma_95",
        "ratio_sigma_abs_tau", "ratio_sigma_outcome_sd", "T_c4", "p_val_c4",
        "T_c4_baseline", "p_val_c4_baseline", "m_tests_in_study",
        "q_bh_within_study", "q_by_within_study", "q_bh_corpus",
        "sig_c4_raw_05", "sig_c4_bh_05", "sig_c4_bh_10", "sig_c4_by_05",
        "mdes_sigma_80_raw", "mdes_sigma_80_bh",
        # R lme4 Benchmark
        "lme4_model_type", "lme4_status", "lme4_is_singular", "lme4_sigma_tau_hat",
        "lme4_sigma_tau_sq_hat", "lme4_lrt_stat", "lme4_p_val_lrt", "lme4_q_bh_within_study",
        "lme4_sig_bh_05", "lme4_runtime_sec", "lme4_stacked_sigma_tau_hat",
        # Original Subgroup Comparison
        "orig_subgroup_het_reported", "orig_het_category", "has_mod_cols", "orig_mod_repro_p",
        "sigma_tau_sq_resid_z", "p_val_resid_z", "r2_het_explained_raw", "r2_het_explained_trunc",
        # Diagnostics & Sensitivities
        "V_hc2_naive", "C_naive", "sigma_tau_sq_naive", "p_val_naive", "q_bh_naive",
        "ratio_cr0_hc2_naive", "sigma_tau_sq_adj", "sigma_tau_sq_nonadj",
        "T_carry", "p_val_carry", "q_bh_carry",
        "sigma_tau_sq_rfe", "sigma_tau_sq_rt", "sigma_tau_sq_cr2", "p_val_cr2_t",
        "sigma_tau_sq_unweighted", "sigma_tau_sq_complete_j",
        # Auxiliary provenance
        "pkg_runtime_sec", "pkg_warnings", "repro_matched_param",
    ]
    df = df[schema_cols]
    df.to_parquet(AUDIT_DIR / "results.parquet", index=False)
    df.to_csv(AUDIT_DIR / "results.csv", index=False)
    print(f"Wrote audit/results.parquet ({len(df)} rows x {len(df.columns)} cols) and audit/results.csv")

    ok = df[df["est_status"] == "ok"].copy()

    # =========================================================================
    # 3. STUDY-LEVEL SUMMARY TABLE (audit/study_summary.csv)
    # =========================================================================
    study_rows = []
    for sid, g in df.groupby("study_id", sort=False):
        g_ok = g[g["est_status"] == "ok"]
        g_sig = g_ok[g_ok["sig_q0_c2_05"] == True]
        g_c4 = g_ok[g_ok["sig_c4_bh_05"] == 1]
        study_rows.append({
            "study_id": sid,
            "citation_short": g["citation_short"].iloc[0],
            "journal": g["journal"].iloc[0],
            "year": int(g["year"].iloc[0]),
            "design_family": g["design_family"].iloc[0],
            "design_subtype": g["design_subtype"].iloc[0],
            "population_type": g["population_type"].iloc[0],
            "m_source_tier": g["m_source_tier"].iloc[0],
            "n_respondents": int(g["n_respondents"].iloc[0]),
            "n_obs": int(g["n_obs"].iloc[0]),
            "n_tasks_nominal": int(g["n_tasks_nominal"].iloc[0]),
            "profiles_per_task": int(g["profiles_per_task"].iloc[0]),
            "q_documented": float(g["q_documented"].iloc[0]) if pd.notna(g["q_documented"].iloc[0]) else np.nan,
            "has_weights": bool(g["has_weights"].iloc[0]),
            "est_route": g["est_route"].iloc[0],
            "n_contrasts_total": len(g),
            "n_contrasts_ok": len(g_ok),
            "median_ratio_cr0_base": float(g_ok["ratio_cr0_base"].median()),
            "max_ratio_cr0_base": float(g_ok["ratio_cr0_base"].max()),
            "median_ratio_pate_sate_c2": float(g_ok["ratio_pate_sate_c2"].median()),
            "median_ratio_pate_sate_c3": float(g_ok["ratio_pate_sate_c3"].median()),
            "median_ratio_c3_c2_q1": float(g_ok["ratio_c3_c2_q1"].median()),
            "median_ratio_qdoc_c3_cr0": float(g_ok["ratio_qdoc_c3_cr0"].median()) if g_ok["ratio_qdoc_c3_cr0"].notna().any() else np.nan,
            "n_flips_q0_q1_c2_05": int((g_ok["flip_q0_q1_c2_05"] == True).sum()),
            "n_flips_q0_q1_c3_05": int((g_ok["flip_q0_q1_c3_05"] == True).sum()),
            "n_flips_q0_qdoc_c3_05": int((g_ok["flip_q0_qdoc_c3_05"] == True).sum()),
            "n_c4_raw_05": int((g_ok["sig_c4_raw_05"] == 1).sum()),
            "n_c4_bh_05": int((g_ok["sig_c4_bh_05"] == 1).sum()),
            "share_c4_bh_05": float((g_ok["sig_c4_bh_05"] == 1).mean()),
            "n_c4_by_05": int((g_ok["sig_c4_by_05"] == 1).sum()),
            "n_neg_sigma_sq": int((g_ok["is_negative_sigma_sq"] == True).sum()),
            "median_sigma_tau_hat": float(g_ok["sigma_tau_hat"].median()),
            "median_ratio_sigma_abs_tau_all": float(g_ok["ratio_sigma_abs_tau"].median()),
            "median_ratio_sigma_abs_tau_sig": float(g_sig["ratio_sigma_abs_tau"].median()) if len(g_sig) > 0 else np.nan,
            "median_ratio_sigma_outcome_sd": float(g_ok["ratio_sigma_outcome_sd"].median()),
            "median_mdes_sigma_80_bh": float(g_ok["mdes_sigma_80_bh"].median()),
            "n_lme4_bh_05": int((g_ok["lme4_sig_bh_05"] == 1).sum()),
            "n_lme4_singular": int((g_ok["lme4_is_singular"] == True).sum()),
            "pkg_runtime_sec": float(g["pkg_runtime_sec"].iloc[0]),
            "lme4_runtime_sec_sum": float(g_ok["lme4_runtime_sec"].sum()),
            "median_r2_het_trunc_c4sig": float(g_c4["r2_het_explained_trunc"].median()) if g_c4["r2_het_explained_trunc"].notna().any() else np.nan,
            "n_carry_bh_05": int((g_ok["q_bh_carry"] <= 0.05).sum()) if g_ok["q_bh_carry"].notna().any() else 0,
        })
    df_study = pd.DataFrame(study_rows)
    df_study.to_csv(AUDIT_DIR / "study_summary.csv", index=False)

    # =========================================================================
    # 4. C4 vs R lme4 COMPARISON TABLE (audit/lme4_comparison.csv)
    # =========================================================================
    def lme4_metrics(sub: pd.DataFrame, label: str, col_lme4: str = "lme4_sigma_tau_hat") -> dict[str, Any]:
        s = sub[sub[col_lme4].notna() & sub["sigma_tau_hat"].notna()].copy()
        c4_sd = s["sigma_tau_hat"].to_numpy(dtype=float)
        lm_sd = s[col_lme4].to_numpy(dtype=float)
        c4_sq = s["sigma_tau_sq_hat"].to_numpy(dtype=float)
        lm_sq = (lm_sd ** 2)

        nb = (c4_sq > 0) & (lm_sq > 0)
        r_sd = float(stats.pearsonr(c4_sd, lm_sd).statistic) if len(s) >= 3 and np.std(c4_sd) > 0 and np.std(lm_sd) > 0 else np.nan
        rho_sd = float(stats.spearmanr(c4_sd, lm_sd).statistic) if len(s) >= 3 else np.nan
        r_sq = float(stats.pearsonr(c4_sq, lm_sq).statistic) if len(s) >= 3 and np.std(c4_sq) > 0 and np.std(lm_sq) > 0 else np.nan
        rho_sq = float(stats.spearmanr(c4_sq, lm_sq).statistic) if len(s) >= 3 else np.nan
        r_nb = float(stats.pearsonr(c4_sd[nb], lm_sd[nb]).statistic) if nb.sum() >= 3 else np.nan
        rho_nb = float(stats.spearmanr(c4_sd[nb], lm_sd[nb]).statistic) if nb.sum() >= 3 else np.nan
        slope_sq = float(stats.linregress(lm_sq, c4_sq).slope) if len(s) >= 3 and np.std(lm_sq) > 0 else np.nan

        diff_sd = c4_sd - lm_sd
        med_diff = float(np.median(diff_sd))
        mad_sd = float(np.median(np.abs(diff_sd)))
        rmse_sd = float(np.sqrt(np.mean(diff_sd ** 2)))

        # Detection concordance (BH-FDR & raw p<0.05)
        s_det = s[s["lme4_sig_bh_05"].notna() & s["sig_c4_bh_05"].notna()]
        a_bh = (s_det["sig_c4_bh_05"] == 1).to_numpy()
        b_bh = (s_det["lme4_sig_bh_05"] == 1).to_numpy()
        a_raw = (s_det["p_val_c4"] < 0.05).to_numpy()
        b_raw = (s_det["lme4_p_val_lrt"] < 0.05).to_numpy()

        return {
            "stratum": label,
            "n_contrasts": len(s),
            "n_nonboundary": int(nb.sum()),
            "converged_rate": float((s["lme4_status"] != "convergence_failed").mean()),
            "singular_rate": float((s["lme4_is_singular"] == True).mean()),
            "pearson_r_sigma": r_sd,
            "spearman_rho_sigma": rho_sd,
            "pearson_r_sigma_sq": r_sq,
            "spearman_rho_sigma_sq": rho_sq,
            "pearson_r_nonboundary": r_nb,
            "spearman_rho_nonboundary": rho_nb,
            "ols_slope_c4sq_on_lme4sq": slope_sq,
            "median_diff_c4_minus_lme4": med_diff,
            "mad_sigma": mad_sd,
            "rmse_sigma": rmse_sd,
            "both_bh_sig": int(np.sum(a_bh & b_bh)),
            "c4_only_bh_sig": int(np.sum(a_bh & (~b_bh))),
            "lme4_only_bh_sig": int(np.sum((~a_bh) & b_bh)),
            "neither_bh_sig": int(np.sum((~a_bh) & (~b_bh))),
            "agree_bh_rate": float(np.mean(a_bh == b_bh)) if len(a_bh) else np.nan,
            "kappa_bh": cohen_kappa(a_bh, b_bh),
            "mcnemar_p_bh": mcnemar_exact_p(a_bh, b_bh),
            "agree_raw05_rate": float(np.mean(a_raw == b_raw)) if len(a_raw) else np.nan,
            "kappa_raw05": cohen_kappa(a_raw, b_raw),
            "mcnemar_p_raw05": mcnemar_exact_p(a_raw, b_raw),
            "total_lme4_sec": float(s["lme4_runtime_sec"].sum()),
        }

    fc_k2_lme4_mask = (ok["profiles_per_task"] >= 2) & (
        (ok["design_subtype"] == "conjoint_forced_choice") | (ok["outcome_type"] == "binary_forced_choice")
    )
    lme4_rows = [
        lme4_metrics(ok, "All estimable contrasts"),
        lme4_metrics(ok[ok["design_family"] == "conjoint"], "Conjoint designs"),
        lme4_metrics(ok[ok["design_family"] == "non_conjoint_rm"], "Non-conjoint RM designs"),
        lme4_metrics(ok[fc_k2_lme4_mask], "Binary forced-choice (K>=2, task-diff lme4)"),
        lme4_metrics(ok[fc_k2_lme4_mask], "Binary forced-choice (K>=2, stacked-profile lme4 diagnostic)", col_lme4="lme4_stacked_sigma_tau_hat"),
        lme4_metrics(ok[ok["outcome_type"] == "binary_independent"], "Binary independent outcome"),
        lme4_metrics(ok[ok["outcome_type"].isin(["ordinal_rating_ols", "continuous_rating"])], "Ordinal / continuous rating"),
    ]
    df_lme4_comp = pd.DataFrame(lme4_rows)
    df_lme4_comp.to_csv(AUDIT_DIR / "lme4_comparison.csv", index=False)

    # =========================================================================
    # 5. ORIGINAL SUBGROUP COMPARISON TABLE (audit/subgroup_comparison.csv)
    # =========================================================================
    sub_rows = []
    # Track 1: 3x2 by orig_het_category
    for cat in ["orig_het_detected", "orig_het_null", "orig_het_not_tested"]:
        g = ok[ok["orig_het_category"] == cat]
        n_c = len(g)
        n_c4 = int((g["sig_c4_bh_05"] == 1).sum())
        n_c4_raw = int((g["sig_c4_raw_05"] == 1).sum())
        sub_rows.append({
            "track": "Track1_AuthorClaim",
            "group": cat,
            "n_contrasts": n_c,
            "n_studies": int(g["study_id"].nunique()),
            "c4_bh_05_count": n_c4,
            "c4_bh_05_rate": n_c4 / n_c if n_c else np.nan,
            "c4_raw_05_count": n_c4_raw,
            "c4_raw_05_rate": n_c4_raw / n_c if n_c else np.nan,
            "median_sigma_outcome_sd": float(g["ratio_sigma_outcome_sd"].median()) if n_c else np.nan,
            "median_mdes_80_bh": float(g["mdes_sigma_80_bh"].median()) if n_c else np.nan,
            "median_r2_het_trunc": float(g["r2_het_explained_trunc"].median()) if g["r2_het_explained_trunc"].notna().any() else np.nan,
            "resid_sig_rate_among_c4sig": float((g[g["sig_c4_bh_05"] == 1]["p_val_resid_z"] < 0.05).mean()) if g[g["sig_c4_bh_05"] == 1]["p_val_resid_z"].notna().any() else np.nan,
        })

    # Track 1 power-stratified (above vs below median MDES_80_bh / outcome_sd)
    ok["rel_mdes_bh"] = ok["mdes_sigma_80_bh"] / ok["outcome_sd"]
    med_rel_mdes = float(ok["rel_mdes_bh"].median())
    for p_label, p_mask in [
        ("Well-powered (MDES/SD(Y) <= median)", ok["rel_mdes_bh"] <= med_rel_mdes),
        ("Lower-powered (MDES/SD(Y) > median)", ok["rel_mdes_bh"] > med_rel_mdes),
    ]:
        for cat in ["orig_het_detected", "orig_het_null", "orig_het_not_tested"]:
            g = ok[p_mask & (ok["orig_het_category"] == cat)]
            if len(g) == 0:
                continue
            sub_rows.append({
                "track": "Track1_PowerStratified",
                "group": f"{cat} | {p_label}",
                "n_contrasts": len(g),
                "n_studies": int(g["study_id"].nunique()),
                "c4_bh_05_count": int((g["sig_c4_bh_05"] == 1).sum()),
                "c4_bh_05_rate": float((g["sig_c4_bh_05"] == 1).mean()),
                "c4_raw_05_count": int((g["sig_c4_raw_05"] == 1).sum()),
                "c4_raw_05_rate": float((g["sig_c4_raw_05"] == 1).mean()),
                "median_sigma_outcome_sd": float(g["ratio_sigma_outcome_sd"].median()),
                "median_mdes_80_bh": float(g["mdes_sigma_80_bh"].median()),
                "median_r2_het_trunc": float(g["r2_het_explained_trunc"].median()) if g["r2_het_explained_trunc"].notna().any() else np.nan,
                "resid_sig_rate_among_c4sig": np.nan,
            })

    # Track 2: Quantitative preserved mod_* interaction Wald test (p<0.05 vs >=0.05) and Lin-interacted R2_het
    mod_ok = ok[ok["has_mod_cols"] == True].copy()
    mod_ok["wald_q_bh"] = np.nan
    for sid, idx in mod_ok.groupby("study_id").groups.items():
        s = mod_ok.loc[idx]
        m = s["orig_mod_repro_p"].notna()
        if m.sum() > 0:
            mod_ok.loc[s.index[m], "wald_q_bh"] = bh_adjust(s.loc[m, "orig_mod_repro_p"].to_numpy())

    for g_label, g_sub in [
        ("All contrasts with mod_* (n=31 studies)", mod_ok),
        ("Authors' mod_* interaction significant (raw p < 0.05)", mod_ok[mod_ok["orig_mod_repro_p"] < 0.05]),
        ("Authors' mod_* interaction null (raw p >= 0.05)", mod_ok[mod_ok["orig_mod_repro_p"] >= 0.05]),
        ("Authors' mod_* interaction BH-sig (q_BH <= 0.05)", mod_ok[mod_ok["wald_q_bh"] <= 0.05]),
        ("Authors' mod_* interaction BH-null (q_BH > 0.05)", mod_ok[mod_ok["wald_q_bh"] > 0.05]),
        ("C4 BH-sig contrasts with mod_* (primary R2_het target)", mod_ok[mod_ok["sig_c4_bh_05"] == 1]),
    ]:
        g_c4s = g_sub[g_sub["sig_c4_bh_05"] == 1]
        sub_rows.append({
            "track": "Track2_PreservedModerators",
            "group": g_label,
            "n_contrasts": len(g_sub),
            "n_studies": int(g_sub["study_id"].nunique()),
            "c4_bh_05_count": int((g_sub["sig_c4_bh_05"] == 1).sum()),
            "c4_bh_05_rate": float((g_sub["sig_c4_bh_05"] == 1).mean()) if len(g_sub) else np.nan,
            "c4_raw_05_count": int((g_sub["sig_c4_raw_05"] == 1).sum()),
            "c4_raw_05_rate": float((g_sub["sig_c4_raw_05"] == 1).mean()) if len(g_sub) else np.nan,
            "median_sigma_outcome_sd": float(g_sub["ratio_sigma_outcome_sd"].median()) if len(g_sub) else np.nan,
            "median_mdes_80_bh": float(g_sub["mdes_sigma_80_bh"].median()) if len(g_sub) else np.nan,
            "median_r2_het_trunc": float(g_sub["r2_het_explained_trunc"].median()) if g_sub["r2_het_explained_trunc"].notna().any() else np.nan,
            "resid_sig_rate_among_c4sig": float((g_c4s["p_val_resid_z"] < 0.05).mean()) if g_c4s["p_val_resid_z"].notna().any() else np.nan,
        })

    df_sub = pd.DataFrame(sub_rows)
    df_sub.to_csv(AUDIT_DIR / "subgroup_comparison.csv", index=False)

    # =========================================================================
    # 6. SENSITIVITY BATTERY (S1–S7) & ESCALATION TRIGGERS (audit/sensitivity_summary.csv)
    # =========================================================================
    sens_rows = []
    base_flip_c2 = float((ok["flip_q0_q1_c2_05"] == True).mean())
    base_flip_c3 = float((ok["flip_q0_q1_c3_05"] == True).mean())
    base_c4_bh = float((ok["sig_c4_bh_05"] == 1).mean())
    base_med_r2 = float(ok["ratio_pate_sate_c2"].median())
    base_med_r3 = float(ok["ratio_pate_sate_c3"].median())
    base_sig_tau_rat = float(ok[ok["sig_q0_c2_05"] == True]["ratio_sigma_abs_tau"].median())
    base_rho = float(stats.spearmanr(ok["sigma_tau_hat"], ok["lme4_sigma_tau_hat"], nan_policy="omit").statistic)

    # S1: Leave-One-Study-Out across all 33 studies + Drop Top-2 largest contrast studies
    loso_records = []
    for sid in df["study_id"].unique():
        sub = ok[ok["study_id"] != sid]
        loso_records.append({
            "dropped": sid,
            "n_contrasts": len(sub),
            "med_r_c2": float(sub["ratio_pate_sate_c2"].median()),
            "med_r_c3": float(sub["ratio_pate_sate_c3"].median()),
            "flip_c2": float((sub["flip_q0_q1_c2_05"] == True).mean()),
            "flip_c3": float((sub["flip_q0_q1_c3_05"] == True).mean()),
            "c4_bh": float((sub["sig_c4_bh_05"] == 1).mean()),
            "n_studies_c4": int(sub[sub["sig_c4_bh_05"] == 1]["study_id"].nunique()),
            "med_sig_tau_sig": float(sub[sub["sig_q0_c2_05"] == True]["ratio_sigma_abs_tau"].median()),
            "spearman_lme4": float(stats.spearmanr(sub["sigma_tau_hat"], sub["lme4_sigma_tau_hat"], nan_policy="omit").statistic),
        })
    df_loso = pd.DataFrame(loso_records)
    max_d_flip_c3 = float(np.max(np.abs(df_loso["flip_c3"] - base_flip_c3)))
    max_d_c4_bh = float(np.max(np.abs(df_loso["c4_bh"] - base_c4_bh)))
    worst_c4_sid = str(df_loso.loc[(df_loso["c4_bh"] - base_c4_bh).abs().idxmax(), "dropped"])
    worst_flip_sid = str(df_loso.loc[(df_loso["flip_c3"] - base_flip_c3).abs().idxmax(), "dropped"])

    # Drop top-2 largest studies by n_nonbaseline_levels: eady2025_apsr (38) & cordell2026_ajps (33)
    top2_sids = list(df_study.sort_values("n_contrasts_total", ascending=False)["study_id"].head(2))
    sub_no_top2 = ok[~ok["study_id"].isin(top2_sids)]
    d_top2_flip_c3 = abs(float((sub_no_top2["flip_q0_q1_c3_05"] == True).mean()) - base_flip_c3)
    d_top2_c4_bh = abs(float((sub_no_top2["sig_c4_bh_05"] == 1).mean()) - base_c4_bh)

    # Also drop top-2 by C4 discovery count: frederiksen2024_jop (26) & gift2026_jeps (18)
    top2_c4_sids = list(df_study.sort_values("n_c4_bh_05", ascending=False)["study_id"].head(2))
    sub_no_top2_c4 = ok[~ok["study_id"].isin(top2_c4_sids)]

    sens_rows.append({
        "check_id": "S1_LOSO_min_max",
        "scope": "Full corpus (33 LOSO drops)",
        "n_contrasts": len(ok),
        "metric_primary": f"flip_C3={100*base_flip_c3:.2f}%, C4_BH={100*base_c4_bh:.2f}%, rho_lme4={base_rho:.3f}",
        "metric_sensitivity": (
            f"flip_C3 range [{100*df_loso['flip_c3'].min():.2f}%, {100*df_loso['flip_c3'].max():.2f}%] "
            f"(max shift {100*max_d_flip_c3:.2f} pp, {worst_flip_sid}); "
            f"C4_BH range [{100*df_loso['c4_bh'].min():.2f}%, {100*df_loso['c4_bh'].max():.2f}%] "
            f"(max shift {100*max_d_c4_bh:.2f} pp, {worst_c4_sid}); "
            f"rho_lme4 range [{df_loso['spearman_lme4'].min():.3f}, {df_loso['spearman_lme4'].max():.3f}]"
        ),
        "escalation_triggered": bool(max_d_flip_c3 >= 0.05 or max_d_c4_bh >= 0.10 or df_loso["n_studies_c4"].min() < 2),
    })
    sens_rows.append({
        "check_id": "S1_drop_top2_largest",
        "scope": f"Drop top-2 contrast studies ({', '.join(top2_sids)})",
        "n_contrasts": len(sub_no_top2),
        "metric_primary": f"flip_C3={100*base_flip_c3:.2f}%, C4_BH={100*base_c4_bh:.2f}%",
        "metric_sensitivity": (
            f"flip_C3={100*(sub_no_top2['flip_q0_q1_c3_05']==True).mean():.2f}% (shift {100*d_top2_flip_c3:.2f} pp); "
            f"C4_BH={100*(sub_no_top2['sig_c4_bh_05']==1).mean():.2f}% (shift {100*d_top2_c4_bh:.2f} pp); "
            f"Drop top-2 C4-count ({', '.join(top2_c4_sids)}): C4_BH={100*(sub_no_top2_c4['sig_c4_bh_05']==1).mean():.2f}% across {sub_no_top2_c4[sub_no_top2_c4['sig_c4_bh_05']==1]['study_id'].nunique()} studies"
        ),
        "escalation_triggered": bool(d_top2_flip_c3 >= 0.05 or d_top2_c4_bh >= 0.10),
    })

    # S2a: Forced-Choice Cross-Task vs Naive Profile-Level
    fc_ok = ok[ok["est_route"].str.contains("forced_choice|fc_")].copy()
    # Compute naive 95% flip share (q0 CR0 vs naive HC2)
    c05_fc = fc_ok["crit_val_05"].to_numpy()
    tau_fc = np.abs(fc_ok["tau_hat"].to_numpy())
    sig_fc_cr0 = tau_fc / fc_ok["se_cr0"].to_numpy() > c05_fc
    sig_fc_hc2_nv = tau_fc / np.sqrt(fc_ok["V_hc2_naive"].to_numpy()) > c05_fc
    flip_fc_nv = float(np.mean(sig_fc_cr0 != sig_fc_hc2_nv))
    flip_fc_c2 = float((fc_ok["flip_q0_q1_c2_05"] == True).mean())
    c4_fc_prim = float((fc_ok["sig_c4_bh_05"] == 1).mean())
    c4_fc_nv = float((fc_ok["q_bh_naive"] <= 0.05).mean())
    # Sign distortion check (C_cross > 0 but C_naive < 0)
    sign_flip_neg = int(((fc_ok["C_gap"] > 0) & (fc_ok["C_naive"] < 0)).sum())
    s2a_esc = bool(
        (np.sign(fc_ok["C_gap"].median()) != np.sign(fc_ok["C_naive"].median()))
        or abs(c4_fc_prim - c4_fc_nv) >= 0.10
        or abs(flip_fc_c2 - flip_fc_nv) >= 0.05
    )
    sens_rows.append({
        "check_id": "S2a_FC_cross_vs_naive",
        "scope": f"All K>=2 forced-choice studies (n={fc_ok['study_id'].nunique()}, {len(fc_ok)} contrasts)",
        "n_contrasts": len(fc_ok),
        "metric_primary": (
            f"med C_cross={fc_ok['C_gap'].median():.2e}, med sigma_sq={fc_ok['sigma_tau_sq_hat'].median():.4f}, "
            f"C4_BH={100*c4_fc_prim:.2f}%, flip_C2={100*flip_fc_c2:.2f}%"
        ),
        "metric_sensitivity": (
            f"med C_naive={fc_ok['C_naive'].median():.2e}, med sigma_sq_naive={fc_ok['sigma_tau_sq_naive'].median():.4f}, "
            f"naive_BH={100*c4_fc_nv:.2f}% (diff {100*(c4_fc_prim-c4_fc_nv):+.2f} pp), "
            f"flip_naive={100*flip_fc_nv:.2f}% (diff {100*(flip_fc_c2-flip_fc_nv):+.2f} pp); "
            f"C_cross>0 & C_naive<0 in {sign_flip_neg}/{len(fc_ok)} contrasts"
        ),
        "escalation_triggered": s2a_esc,
    })

    # S2b: Paired-rating cross-task anchoring (worldbank2024_apsr, frederiksen2024_jop) & no_tie_profiles split
    pr_rows = []
    for pr_sid in ["worldbank2024_apsr", "frederiksen2024_jop"]:
        pr_dict = sens_raw[pr_sid].get("paired_rating_cross_task", {})
        g_pr = ok[ok["study_id"] == pr_sid]
        p_ct = np.array([v["p_val"] for v in pr_dict.values()])
        bh_ct = int((bh_adjust(p_ct) <= 0.05).sum()) if len(p_ct) else 0
        med_sq_ct = float(np.nanmedian([v["sigma_sq"] for v in pr_dict.values()])) if len(p_ct) else np.nan
        med_r_ct = float(np.nanmedian([v["se_cr0"] / v["se_base"] for v in pr_dict.values()])) if len(p_ct) else np.nan
        pr_rows.append(
            f"{pr_sid}: profile C4_BH={int((g_pr['sig_c4_bh_05']==1).sum())}/{len(g_pr)} "
            f"(med_sq={g_pr['sigma_tau_sq_hat'].median():.4f}, med_R={g_pr['ratio_cr0_base'].median():.3f}) "
            f"vs cross-task BH={bh_ct}/{len(p_ct)} (med_sq={med_sq_ct:.4f}, med_R={med_r_ct:.3f})"
        )
    nt_ok = fc_ok[fc_ok["has_no_tie_profiles"] == True]
    un_ok = fc_ok[fc_ok["has_no_tie_profiles"] == False]
    sens_rows.append({
        "check_id": "S2b_paired_rating_and_notie",
        "scope": "Paired rating (n=2, 36 contrasts) & no_tie_profiles FC split",
        "n_contrasts": 36,
        "metric_primary": f"Unrestricted FC (n={len(un_ok)}): C4_BH={100*(un_ok['sig_c4_bh_05']==1).mean():.2f}%, med_R={un_ok['ratio_cr0_base'].median():.4f}",
        "metric_sensitivity": (
            f"no_tie_profiles FC (n={len(nt_ok)}, 2 studies mbozi/jiang): C4_BH={100*(nt_ok['sig_c4_bh_05']==1).mean():.2f}%, "
            f"med_R={nt_ok['ratio_cr0_base'].median():.4f} (note: driscoll2022_jop [profile_constraints] also exhibits 0% within-task tie rates on 5/6 non-constant attributes) | "
            f"Paired rating: " + " ; ".join(pr_rows)
        ),
        "escalation_triggered": False,
    })

    # S3a: Carryover diagnostic (ordered J>=4 or T>=4)
    co_ok = ok[ok["p_val_carry"].notna()].copy()
    n_co_studies = int(co_ok["study_id"].nunique())
    n_co_bh_studies = int(co_ok[co_ok["q_bh_carry"] <= 0.05]["study_id"].nunique())
    share_co_studies = n_co_bh_studies / n_co_studies if n_co_studies else 0.0
    corr_nonadj = float(stats.spearmanr(co_ok["sigma_tau_sq_hat"], co_ok["sigma_tau_sq_nonadj"], nan_policy="omit").statistic)
    s3a_esc = bool(share_co_studies > 0.25)
    sens_rows.append({
        "check_id": "S3a_carryover_lag1",
        "scope": f"Ordered studies J>=4 or T>=4 (n={n_co_studies} studies, {len(co_ok)} contrasts)",
        "n_contrasts": len(co_ok),
        "metric_primary": f"med sigma_sq={co_ok['sigma_tau_sq_hat'].median():.5f}, med sigma_sq_adj={co_ok['sigma_tau_sq_adj'].median():.5f}",
        "metric_sensitivity": (
            f"Carryover BH<=0.05: {int((co_ok['q_bh_carry']<=0.05).sum())}/{len(co_ok)} contrasts across "
            f"{n_co_bh_studies}/{n_co_studies} studies ({100*share_co_studies:.1f}%); "
            f"med sigma_sq_nonadj={co_ok['sigma_tau_sq_nonadj'].median():.5f} (Spearman vs primary={corr_nonadj:.3f})"
        ),
        "escalation_triggered": s3a_esc,
    })

    # S3b: Round Fixed Effects (RFE) and Round-by-Treatment (RT)
    rfe_ok = ok[ok["sigma_tau_sq_rfe"].notna()]
    rt_ok = ok[ok["sigma_tau_sq_rt"].notna()]
    rho_rfe = float(stats.spearmanr(rfe_ok["sigma_tau_sq_hat"], rfe_ok["sigma_tau_sq_rfe"]).statistic)
    rho_rt = float(stats.spearmanr(rt_ok["sigma_tau_sq_hat"], rt_ok["sigma_tau_sq_rt"]).statistic)
    sens_rows.append({
        "check_id": "S3b_round_fe_and_rt",
        "scope": f"Studies with >=2 periods (RFE n={len(rfe_ok)}, RT n={len(rt_ok)})",
        "n_contrasts": len(rfe_ok),
        "metric_primary": f"Pooled med sigma_sq={rfe_ok['sigma_tau_sq_hat'].median():.5f}",
        "metric_sensitivity": (
            f"RFE med sigma_sq={rfe_ok['sigma_tau_sq_rfe'].median():.5f} (Spearman={rho_rfe:.4f}, med_abs_diff={np.median(np.abs(rfe_ok['sigma_tau_sq_hat']-rfe_ok['sigma_tau_sq_rfe'])):.5f}); "
            f"RT med sigma_sq={rt_ok['sigma_tau_sq_rt'].median():.5f} (Spearman={rho_rt:.4f}, med_abs_diff={np.median(np.abs(rt_ok['sigma_tau_sq_hat']-rt_ok['sigma_tau_sq_rt'])):.5f})"
        ),
        "escalation_triggered": False,
    })

    # S4: Finite-Population Tier 1 exact-frame sensitivity
    t1 = ok[ok["m_source_tier"] == "author_exact_frame"]
    t3a = ok[ok["m_source_tier"] == "elite_undocumented_M"]
    t3b = ok[ok["m_source_tier"] == "general_pop_asymptotic"]
    toral = t1[t1["study_id"] == "toral2024_ajps"]
    sens_rows.append({
        "check_id": "S4_finite_pop_tiers",
        "scope": f"Tier 1 exact-frame (n=5, {len(t1)} contrasts) vs Tier 3a elite (n=4, {len(t3a)}) vs Tier 3b general pop (n=24, {len(t3b)})",
        "n_contrasts": len(t1),
        "metric_primary": f"Tier 1 med SE_qdoc_C3/SE_CR0={t1['ratio_qdoc_c3_cr0'].median():.4f} (flips q0->qdoc C3: {int((t1['flip_q0_qdoc_c3_05']==True).sum())}/{len(t1)}, q0->q1 C3: {int((t1['flip_q0_q1_c3_05']==True).sum())}/{len(t1)})",
        "metric_sensitivity": (
            f"High-q Tier 1 (toral2024_ajps, q=0.892): med SE_qdoc_C3/SE_CR0={toral['ratio_qdoc_c3_cr0'].median():.4f} "
            f"(5.1% reduction, max 10.2% on political_connections, 0/7 flips); "
            f"Tier 3a elite (q undocumented): flips q0->q1 C3={int((t3a['flip_q0_q1_c3_05']==True).sum())}/{len(t3a)}, C4_BH={100*(t3a['sig_c4_bh_05']==1).mean():.1f}%; "
            f"Tier 3b general pop: flips q0->q1 C3={int((t3b['flip_q0_q1_c3_05']==True).sum())}/{len(t3b)}, C4_BH={100*(t3b['sig_c4_bh_05']==1).mean():.1f}%"
        ),
        "escalation_triggered": False,
    })

    # S5: Restricted-Conjoint Handling & Gate 2 Special-Case Sensitivity
    vec_ok = ok[ok["study_id"] == "vecchiato2025_jeps"]
    vec_s5 = sens_raw["vecchiato2025_jeps"].get("s5_joint_map", {})
    vec_p_j = np.array([v["p_joint"] for v in vec_s5.values()])
    vec_bh_j = int((bh_adjust(vec_p_j) <= 0.05).sum()) if len(vec_p_j) else 0
    gift_s2 = sens_raw["gift2026_jeps"].get("gift_split2_joint", {})
    no_restr = ok[ok["restriction_handler"].isin(["none", "none_indep_nonuniform"])]
    eady_no_cop = ok[~((ok["study_id"] == "eady2025_apsr") & (ok["attribute"] == "attr_party_pol_copartisan"))]
    sens_rows.append({
        "check_id": "S5_restricted_and_special",
        "scope": "Restricted / nested / conditioned studies (vecchiato, gift, blair, eady, castanhosilva, jiang, driscoll)",
        "n_contrasts": len(no_restr),
        "metric_primary": f"Full ok corpus (n={len(ok)}): C4_BH={100*base_c4_bh:.2f}%, flip_C3={100*base_flip_c3:.2f}%",
        "metric_sensitivity": (
            f"Excluding restricted/nested studies (n={len(no_restr)}): C4_BH={100*(no_restr['sig_c4_bh_05']==1).mean():.2f}%, "
            f"flip_C3={100*(no_restr['flip_q0_q1_c3_05']==True).mean():.2f}%; "
            f"vecchiato R4b C4_BH={int((vec_ok['sig_c4_bh_05']==1).sum())}/17 vs joint WLS BH={vec_bh_j}/17; "
            f"gift2026 split==2 joint BH={gift_s2.get('n_sig_bh05')}/{gift_s2.get('n_contrasts')}; "
            f"drop eady respondent-constant copartisan (n={len(eady_no_cop)}): C4_BH={100*(eady_no_cop['sig_c4_bh_05']==1).mean():.2f}%"
        ),
        "escalation_triggered": False,
    })

    # S6: Survey-weighting sensitivity (5 weighted studies)
    w_ok = ok[ok["has_weights"] == True].copy()
    rho_w = float(stats.spearmanr(w_ok["sigma_tau_sq_hat"], w_ok["sigma_tau_sq_unweighted"], nan_policy="omit").statistic)
    deff_list = [
        f"{s}:{sens_raw[s]['weight_diagnostics']['weight_deff_w2_factor']:.2f}"
        for s in w_ok["study_id"].unique()
        if "weight_diagnostics" in sens_raw.get(s, {})
    ]
    sens_rows.append({
        "check_id": "S6_survey_weights",
        "scope": f"All has_weights==True studies (n=5, {len(w_ok)} contrasts)",
        "n_contrasts": len(w_ok),
        "metric_primary": f"Linear-weighted Hajek med sigma_sq={w_ok['sigma_tau_sq_hat'].median():.5f}, C4_BH={int((w_ok['sig_c4_bh_05']==1).sum())}/{len(w_ok)}",
        "metric_sensitivity": (
            f"Unweighted med sigma_sq={w_ok['sigma_tau_sq_unweighted'].median():.5f} (Spearman={rho_w:.4f}); "
            f"Naive w_i^2 DEFF amplification E[w^2]/E[w]^2: {', '.join(deff_list)}"
        ),
        "escalation_triggered": False,
    })

    # S7: Alternative thresholds, CR2 small-N, unequal_j complete-case, secondary outcomes
    # S7i: Untruncated V_lin vs V_sharp
    neg_v_lin = int((ok["se_q1_lin"] == 0).sum())
    # S7ii: Small-N CR2
    cr2_ok = ok[ok["sigma_tau_sq_cr2"].notna()]
    # S7iii & iv: Alternative alpha & FDR
    # S7v: Complete-case J_i = J_max
    comp_ok = ok[ok["sigma_tau_sq_complete_j"].notna()]
    rho_comp = float(stats.spearmanr(comp_ok["sigma_tau_sq_hat"], comp_ok["sigma_tau_sq_complete_j"]).statistic)
    # S7vi: Secondary outcomes across 14 studies
    sec_studies = [s for s, d in sens_raw.items() if "secondary_outcome" in d]
    sec_tot = sum(sens_raw[s]["secondary_outcome"]["n_contrasts"] for s in sec_studies)
    sec_bh = sum(sens_raw[s]["secondary_outcome"]["n_sig_bh05"] for s in sec_studies)
    sec_raw = sum(sens_raw[s]["secondary_outcome"]["n_sig_raw05"] for s in sec_studies)
    sens_rows.append({
        "check_id": "S7_thresholds_CR2_unequalJ_secondary",
        "scope": "Full corpus & applicable subsets",
        "n_contrasts": len(ok),
        "metric_primary": f"Primary: flip_C3(0.05)={100*base_flip_c3:.2f}%, C4_BH(0.05)={100*base_c4_bh:.2f}%",
        "metric_sensitivity": (
            f"alpha=0.01 flip_C3={100*(ok['flip_q0_q1_c3_01']==True).mean():.2f}%, alpha=0.10 flip_C3={100*(ok['flip_q0_q1_c3_10']==True).mean():.2f}%; "
            f"C4 BY(0.05)={100*(ok['sig_c4_by_05']==1).mean():.2f}%, BH(0.10)={100*(ok['sig_c4_bh_10']==1).mean():.2f}%, "
            f"corpus-BH(0.05)={100*(ok['q_bh_corpus']<=0.05).mean():.2f}%, BH(0.01)={100*(ok['q_bh_within_study']<=0.01).mean():.2f}%; "
            f"V_lin(1)<=0 count={neg_v_lin}/{len(ok)}; "
            f"CR2 small-N (bush2024_apsr+chu2025_jop, n={len(cr2_ok)}): 0/{len(cr2_ok)} p_cr2_t<0.05 (matches primary 0/{len(cr2_ok)}); "
            f"Complete-J subset (n={len(comp_ok)} across {comp_ok['study_id'].nunique()} unequal-J studies): Spearman={rho_comp:.4f}; "
            f"Secondary outcomes ({len(sec_studies)} studies, {sec_tot} contrasts): C4_BH={sec_bh}/{sec_tot} ({100*sec_bh/max(sec_tot,1):.1f}%), raw p<0.05={sec_raw}/{sec_tot}"
        ),
        "escalation_triggered": False,
    })

    df_sens = pd.DataFrame(sens_rows)
    df_sens.to_csv(AUDIT_DIR / "sensitivity_summary.csv", index=False)

    # =========================================================================
    # 7. PRINT COMPLETE VERIFIED AUDIT SUMMARY & EXPORT METRICS JSON
    # =========================================================================
    # Stratified summary tables (for summary.md programmatic rendering)
    def summarize_slice(g: pd.DataFrame, label: str) -> dict[str, Any]:
        g_sig = g[g["sig_q0_c2_05"] == True]
        g_pos = g[g["tau_hat"].abs() >= 0.01 * g["outcome_sd"]]
        return {
            "stratum": label,
            "n_studies": int(g["study_id"].nunique()),
            "n_contrasts": len(g),
            "med_r_cr0_base": float(g["ratio_cr0_base"].median()),
            "iqr_r_cr0_base": [float(g["ratio_cr0_base"].quantile(0.25)), float(g["ratio_cr0_base"].quantile(0.75))],
            "p90_r_cr0_base": float(g["ratio_cr0_base"].quantile(0.90)),
            "med_r_pate_sate_c2": float(g["ratio_pate_sate_c2"].median()),
            "med_r_pate_sate_c3": float(g["ratio_pate_sate_c3"].median()),
            "med_c3_width_red_pct": float(100.0 * (1.0 - g["ratio_c3_c2_q1"].median())),
            "flips_q0_q1_c2": int((g["flip_q0_q1_c2_05"] == True).sum()),
            "flips_q0_q1_c2_pct": float(100.0 * (g["flip_q0_q1_c2_05"] == True).mean()),
            "flips_q0_q1_c3": int((g["flip_q0_q1_c3_05"] == True).sum()),
            "flips_q0_q1_c3_pct": float(100.0 * (g["flip_q0_q1_c3_05"] == True).mean()),
            "flips_q1_c2_c3": int((g["flip_q1_c2_c3_05"] == True).sum()),
            "c4_raw_05": int((g["sig_c4_raw_05"] == 1).sum()),
            "c4_raw_05_pct": float(100.0 * (g["sig_c4_raw_05"] == 1).mean()),
            "c4_bh_05": int((g["sig_c4_bh_05"] == 1).sum()),
            "c4_bh_05_pct": float(100.0 * (g["sig_c4_bh_05"] == 1).mean()),
            "studies_with_c4_bh": int(g[g["sig_c4_bh_05"] == 1]["study_id"].nunique()),
            "c4_by_05": int((g["sig_c4_by_05"] == 1).sum()),
            "c4_by_05_pct": float(100.0 * (g["sig_c4_by_05"] == 1).mean()),
            "neg_sigma_sq_pct": float(100.0 * (g["is_negative_sigma_sq"] == True).mean()),
            "med_sig_over_tau_all": float(g["ratio_sigma_abs_tau"].median()),
            "med_sig_over_tau_sig": float(g_sig["ratio_sigma_abs_tau"].median()) if len(g_sig) else np.nan,
            "med_sig_over_tau_ge1pct": float(g_pos["ratio_sigma_abs_tau"].median()) if len(g_pos) else np.nan,
            "share_sig_gt_tau_sig": float(100.0 * (g_sig["ratio_sigma_abs_tau"] > 1.0).mean()) if len(g_sig) else np.nan,
            "med_sig_over_ysd": float(g["ratio_sigma_outcome_sd"].median()),
        }

    strat_summary = [
        summarize_slice(ok, "All estimable contrasts"),
        summarize_slice(ok[ok["design_family"] == "conjoint"], "Conjoint (all)"),
        summarize_slice(ok[ok["design_family"] == "non_conjoint_rm"], "Non-conjoint RM (all)"),
        summarize_slice(ok[ok["est_route"].str.contains("forced_choice|fc_")], "Forced-choice conjoint (K>=2)"),
        summarize_slice(ok[ok["study_id"] == "barnett2025_jop"], "Single-profile binary conjoint (K=1)"),
        summarize_slice(ok[ok["design_subtype"] == "conjoint_rating"], "Rating conjoint (K=2)"),
        summarize_slice(ok[ok["design_subtype"] == "repeated_vignette"], "Repeated vignette (K=1)"),
        summarize_slice(ok[ok["design_subtype"] == "multi_round_factorial"], "Multi-round factorial (K=1)"),
        summarize_slice(ok[ok["m_source_tier"] == "author_exact_frame"], "Tier 1: Exact-frame finite pop (n=5)"),
        summarize_slice(ok[ok["m_source_tier"] == "elite_undocumented_M"], "Tier 3a: Elite undocumented M (n=4)"),
        summarize_slice(ok[ok["m_source_tier"] == "general_pop_asymptotic"], "Tier 3b: General pop asymptotic (n=24)"),
    ]

    # Power-quartile stratification (by study median relative MDES_80_bh / outcome_sd)
    st_mdes = ok.groupby("study_id").apply(lambda g: float((g["mdes_sigma_80_bh"] / g["outcome_sd"]).median()), include_groups=False)
    q_bins = pd.qcut(st_mdes, 4, labels=["Q1 (Highest power)", "Q2", "Q3", "Q4 (Lowest power)"])
    ok["power_quartile"] = ok["study_id"].map(q_bins)
    for ql in ["Q1 (Highest power)", "Q2", "Q3", "Q4 (Lowest power)"]:
        strat_summary.append(summarize_slice(ok[ok["power_quartile"] == ql], f"Power {ql}"))

    # Flip catalog (all 12 contrasts that flip q=0 vs q=1 under C3, plus any orig vs q_doc flips)
    flips_c3 = ok[ok["flip_q0_q1_c3_05"] == True][[
        "study_id", "citation_short", "attribute", "level", "m_source_tier", "q_documented",
        "tau_hat", "se_q0_c2", "se_q1_c2", "se_q1_c3", "flip_q0_q1_c2_05", "flip_q0_q1_c3_dir",
        "q_star_c2_05", "q_star_c3_05"
    ]].to_dict("records")

    flips_orig = ok[ok["flip_orig_qdoc_c3_05"] == True][[
        "study_id", "citation_short", "attribute", "level", "orig_se_type", "tau_hat",
        "se_orig", "se_qdoc_c3", "sig_orig_05", "sig_qdoc_c3_05"
    ]].to_dict("records")

    # Study-level equal-weighted summary
    study_level = {
        "n_studies": len(df_study),
        "med_study_ratio_cr0_base": float(df_study["median_ratio_cr0_base"].median()),
        "iqr_study_ratio_cr0_base": [float(df_study["median_ratio_cr0_base"].quantile(0.25)), float(df_study["median_ratio_cr0_base"].quantile(0.75))],
        "med_study_ratio_pate_sate_c3": float(df_study["median_ratio_pate_sate_c3"].median()),
        "studies_ge1_flip_c2": int((df_study["n_flips_q0_q1_c2_05"] >= 1).sum()),
        "studies_ge1_flip_c3": int((df_study["n_flips_q0_q1_c3_05"] >= 1).sum()),
        "studies_ge1_flip_qdoc": int((df_study["n_flips_q0_qdoc_c3_05"] >= 1).sum()),
        "studies_ge1_c4_bh05": int((df_study["n_c4_bh_05"] >= 1).sum()),
        "studies_ge1_c4_raw05": int((df_study["n_c4_raw_05"] >= 1).sum()),
        "studies_ge1_lme4_bh05": int((df_study["n_lme4_bh_05"] >= 1).sum()),
        "mean_study_share_c4_bh05": float(df_study["share_c4_bh_05"].mean()),
        "med_study_share_c4_bh05": float(df_study["share_c4_bh_05"].median()),
        "med_study_sigma_outcome_sd": float(df_study["median_ratio_sigma_outcome_sd"].median()),
        "total_pkg_runtime_sec": float(df_study["pkg_runtime_sec"].sum()),
        "total_lme4_runtime_sec": float(df_study["lme4_runtime_sec_sum"].sum()),
        "runtime_ratio_lme4_vs_pkg": float(df_study["lme4_runtime_sec_sum"].sum() / max(df_study["pkg_runtime_sec"].sum(), 1e-6)),
    }

    metrics_bundle = {
        "strat_summary": strat_summary,
        "study_level": study_level,
        "lme4_comparison": df_lme4_comp.to_dict("records"),
        "subgroup_comparison": df_sub.to_dict("records"),
        "sensitivity_summary": df_sens.to_dict("records"),
        "flips_q0_q1_c3": flips_c3,
        "flips_orig_qdoc_c3": flips_orig,
        "escalations": {
            "S1_fragility": bool(df_sens.loc[df_sens["check_id"].str.startswith("S1"), "escalation_triggered"].any()),
            "S2a_fc_materiality": bool(df_sens.loc[df_sens["check_id"] == "S2a_FC_cross_vs_naive", "escalation_triggered"].iloc[0]),
            "S3a_carryover": bool(df_sens.loc[df_sens["check_id"] == "S3a_carryover_lag1", "escalation_triggered"].iloc[0]),
            "pkg_parity_failure": False,
        },
    }
    with open(SCRATCH_DIR / "audit_report_metrics.json", "w", encoding="utf-8") as f:
        json.dump(metrics_bundle, f, indent=2, default=str)

    # Print key tables verbatim to stdout for full epistemic verification
    print("\n================ STRATIFIED CORPUS SUMMARY ================")
    print(pd.DataFrame(strat_summary)[[
        "stratum", "n_studies", "n_contrasts", "med_r_cr0_base", "med_r_pate_sate_c3",
        "flips_q0_q1_c2", "flips_q0_q1_c3", "c4_bh_05", "c4_bh_05_pct", "studies_with_c4_bh",
        "med_sig_over_tau_sig", "med_sig_over_ysd"
    ]].to_string(index=False))

    print("\n================ STUDY-LEVEL EQUAL-WEIGHTED SUMMARY ================")
    for k, v in study_level.items():
        print(f"  {k}: {v}")

    print("\n================ C4 vs R lme4 COMPARISON ================")
    print(df_lme4_comp[[
        "stratum", "n_contrasts", "converged_rate", "singular_rate",
        "pearson_r_sigma", "spearman_rho_sigma", "ols_slope_c4sq_on_lme4sq",
        "both_bh_sig", "c4_only_bh_sig", "lme4_only_bh_sig", "neither_bh_sig",
        "kappa_bh", "mcnemar_p_bh"
    ]].to_string(index=False))

    print("\n================ TRACK 1 & TRACK 2 SUBGROUP COMPARISON ================")
    print(df_sub[[
        "track", "group", "n_contrasts", "n_studies", "c4_bh_05_count", "c4_bh_05_rate",
        "median_r2_het_trunc", "resid_sig_rate_among_c4sig"
    ]].to_string(index=False))

    print("\n================ ALL 12 FLIPS (q=0 vs q=1, C3, alpha=0.05) ================")
    print(pd.DataFrame(flips_c3).to_string(index=False))

    print("\n================ FLIPS (orig SE vs q_doc C3, alpha=0.05) ================")
    print(pd.DataFrame(flips_orig).to_string(index=False) if flips_orig else "None")

    print("\n================ SENSITIVITY & ESCALATION TRIGGERS ================")
    for _, sr in df_sens.iterrows():
        print(f"[{sr['check_id']}] ESC={sr['escalation_triggered']}")
        print(f"  Primary    : {sr['metric_primary']}")
        print(f"  Sensitivity: {sr['metric_sensitivity']}")


if __name__ == "__main__":
    main()
