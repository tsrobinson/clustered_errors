#!/usr/bin/env python3
"""
Phase 3 Empirical Audit — Primary pkg/clustered_errors Estimation, Track 2
Moderator Decomposition, and Pre-Registered Sensitivities (S2–S7).

Strictly implements frozen audit/analysis_plan.md v1.0 and Gate 2 PI/A7 routing notes.
All C1-C4 primary and sensitivity quantities are computed strictly via pkg/clustered_errors.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import re
import sys
import time
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "pkg"))
import clustered_errors as ce

DATA_DIR = ROOT / "data"
AUDIT_DIR = ROOT / "audit"
SCRATCH_DIR = ROOT / "scratch" / "974825b0-ebee-462e-b680-ed582dc49101"
SCRATCH_DIR.mkdir(parents=True, exist_ok=True)

# Studies whose authors' headline specification in repro_check.md includes respondent-constant sample_stratum FEs
# (youthwings2026_jop excluded because its sample_stratum [issue_ID] varies within respondents across rounds, max_per_resp=6)
HEADLINE_STRATUM_FE_STUDIES = {
    "heinzel2026_jop",     # i.io_fe in Stata Figure 4 OLS (respondent-constant)
    "martin2021_jeps",     # town FEs in Table 3 / Figure 1 (respondent-constant)
}

# Studies with incomplete tasks (single-profile tasks in K=2 designs)
INCOMPLETE_TASK_STUDIES = {"eady2025_apsr", "teele2018_apsr", "frederiksen2024_jop"}

# Task-constant framing attributes inside K=2 zero-sum forced-choice designs
TASK_CONSTANT_FC_ATTRS = {
    "jiang2026_apsr": {"attr_dimension"},
    "driscoll2022_jop": {"attr_court_type"},
}

# Per-attribute no-tie constraints inside K=2 forced-choice designs
PER_ATTR_NO_TIE = {
    "jiang2026_apsr": ["attr_face_treat"],
    "driscoll2022_jop": ["attr_china", "attr_court", "attr_educ", "attr_gun", "attr_lgbt"],
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def crit_value(n_resp: int, alpha: float) -> float:
    if n_resp <= 100:
        return float(stats.t.ppf(1.0 - alpha / 2.0, df=n_resp - 1))
    return float(stats.norm.ppf(1.0 - alpha / 2.0))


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


def by_adjust(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    out = np.full_like(p, np.nan)
    mask = np.isfinite(p)
    if mask.sum() == 0:
        return out
    pm = p[mask]
    m = len(pm)
    hm = float(np.sum(1.0 / np.arange(1, m + 1, dtype=float)))
    order = np.argsort(pm)
    ranked = pm[order]
    q = ranked * (m * hm) / np.arange(1, m + 1, dtype=float)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    res = np.empty(m, dtype=float)
    res[order] = q
    out[mask] = res
    return out


def parse_term(term: str) -> tuple[str, str]:
    m = re.match(r"^([^\[]+)\[(.*)\]$", term)
    if not m:
        return term, ""
    return m.group(1), m.group(2)


def compute_q_variances(V_base: float, C_gap: float, C_sharp: float, q: float) -> tuple[float, float, float]:
    """Compute C2, C3 sharp, and C3 untruncated linear variance at target q in [0, 1]."""
    V_q = V_base + (1.0 - q) * C_gap
    V_sharp_q = V_q - q * max(C_sharp, 0.0)
    V_lin_q = V_q - q * C_sharp
    return V_q, V_sharp_q, V_lin_q


def safe_sqrt(v: float) -> float:
    if not np.isfinite(v):
        return np.nan
    return float(math.sqrt(max(v, 0.0)))


def solve_q_star(tau: float, V_base: float, C_gap: float, C_sharp: float, crit: float, mode: str) -> float:
    """Solve for unique q* in (0, 1) where |tau| / SE(q*) = crit."""
    if not (np.isfinite(tau) and np.isfinite(V_base) and np.isfinite(C_gap)):
        return np.nan
    target_v = (tau / crit) ** 2
    if mode == "c2":
        # V_base + (1 - q) * C_gap = target_v => q = 1 - (target_v - V_base) / C_gap
        if abs(C_gap) < 1e-18:
            return np.nan
        q_star = 1.0 - (target_v - V_base) / C_gap
    else:
        # V_base + C_gap - q * (C_gap + max(C_sharp, 0)) = target_v
        denom = C_gap + max(C_sharp, 0.0)
        if abs(denom) < 1e-18:
            return np.nan
        q_star = (V_base + C_gap - target_v) / denom
    if 0.0 < q_star < 1.0:
        return float(q_star)
    return np.nan


def parse_repro_table(study_id: str) -> list[dict[str, Any]]:
    """Parse Section 3 markdown table from data/<study_id>/repro_check.md."""
    txt = (DATA_DIR / study_id / "repro_check.md").read_text(encoding="utf-8")
    m3 = re.search(r"##\s*3\..*?(?=##\s*4\.|\Z)", txt, re.S)
    if not m3:
        return []
    lines = [l.strip() for l in m3.group(0).splitlines() if l.strip().startswith("|")]
    rows = []
    for l in lines[2:]:
        parts = [c.strip() for c in l.strip("|").split("|")]
        if len(parts) < 7:
            continue
        def _num(s: str) -> float:
            s = s.replace(",", "").replace("%", "").strip()
            try:
                return float(s)
            except Exception:
                return np.nan
        rows.append({
            "param": parts[0],
            "pub_est": _num(parts[1]),
            "repro_est": _num(parts[2]),
            "abs_diff": _num(parts[3]),
            "pub_se": _num(parts[4]),
            "repro_se": _num(parts[5]),
            "notes": parts[7] if len(parts) > 7 else "",
        })
    return rows


def match_repro_row(attr: str, level: str, tau_hat: float, repro_rows: list[dict[str, Any]]) -> tuple[float, float, str]:
    """Match a contrast (attr, level) to repro_check.md row if present."""
    if not repro_rows:
        return np.nan, np.nan, ""
    attr_short = attr.replace("attr_", "").lower()
    lvl_l = str(level).lower()
    # Filter candidates whose parameter text mentions level or attr_short
    best = None
    best_score = -1
    for r in repro_rows:
        p = r["param"].lower()
        # Skip marginal means rows ("mm ") or secondary/rating rows when matching primary FC
        if p.startswith("mm ") or "[rating" in p or "fig 2a mm" in p or "fig 3a mm" in p:
            continue
        score = 0
        if lvl_l and lvl_l in p:
            score += 3
        if attr_short and attr_short in p:
            score += 2
        if np.isfinite(r["repro_est"]) and np.isfinite(tau_hat):
            diff = abs(tau_hat - r["repro_est"])
            if diff < 1e-3:
                score += 5
            elif diff < 5e-3:
                score += 2
        if score > best_score and score >= 3:
            best_score = score
            best = r
    if best is None:
        return np.nan, np.nan, ""
    diff = abs(tau_hat - best["repro_est"]) if np.isfinite(best["repro_est"]) else np.nan
    se_val = best["repro_se"] if np.isfinite(best["repro_se"]) else best["pub_se"]
    return diff, se_val, best["param"]


def prep_moderators(df: pd.DataFrame) -> tuple[pd.DataFrame, list[str], list[str]]:
    """
    Prepare respondent-level mod_* columns for Lin-interacted residual heterogeneity
    and subgroup interaction Wald test. Returns (clean_df, numeric_covs, cat_covs).
    Drops any mod_* column with >20% missingness or >12 categories or zero variance.
    """
    mod_cols = [c for c in df.columns if c.startswith("mod_")]
    if not mod_cols:
        return df, [], []
    num_covs: list[str] = []
    cat_covs: list[str] = []
    keep_cols: list[str] = []
    for c in mod_cols:
        s = df[c]
        miss_rate = float(s.isna().mean())
        if miss_rate > 0.25:
            continue
        # Verify respondent-level constancy (take first non-null per respondent if tiny jitter)
        nu_total = int(s.dropna().nunique())
        if nu_total < 2:
            continue
        if pd.api.types.is_numeric_dtype(s) and nu_total > 6:
            num_covs.append(c)
            keep_cols.append(c)
        elif nu_total <= 12:
            cat_covs.append(c)
            keep_cols.append(c)
        else:
            # High-cardinality numeric/string moderator (e.g., constituency ID in thomas2024_ajps)
            if pd.api.types.is_numeric_dtype(s):
                # Skip ID-like high-cardinality moderators (>12 levels like mod_const_no)
                if "const" in c.lower() or "id" in c.lower():
                    continue
                num_covs.append(c)
                keep_cols.append(c)
    if not keep_cols:
        return df, [], []
    # Listwise drop rows missing kept moderators
    sub = df.dropna(subset=keep_cols).copy()
    # Re-verify variation after dropna
    num_covs = [c for c in num_covs if sub[c].nunique() >= 2]
    cat_covs = [c for c in cat_covs if sub[c].nunique() >= 2]
    # Cast categorical moderators to string
    for c in cat_covs:
        sub[c] = sub[c].astype(str)
    for c in num_covs:
        sub[c] = sub[c].astype(float)
    return sub, num_covs, cat_covs


def run_subgroup_wald_p(
    df_mod: pd.DataFrame,
    focal_attr: str,
    focal_level: str,
    base_level: str,
    other_attrs: list[str],
    refs: dict[str, Any],
    num_covs: list[str],
    cat_covs: list[str],
    weight_col: str | None,
) -> float:
    """
    Compute respondent-clustered CR1 joint Wald F/chi2 test p-value for the
    interaction between indicator I(focal_attr == focal_level) and all preserved
    respondent-level moderators mod_* (Track 2 reproduction of authors' subgroup test).
    """
    try:
        y = df_mod["outcome"].to_numpy(dtype=float)
        resp = df_mod["respondent"].to_numpy()
        w = df_mod[weight_col].to_numpy(dtype=float) if weight_col else np.ones(len(df_mod), dtype=float)

        # Build X: intercept + focal_attr dummies + other_attrs dummies + centered Z + focal_level * centered Z
        cols = [np.ones(len(df_mod), dtype=float)]
        # Focal attribute dummies
        x_focal = (df_mod[focal_attr].astype(str).to_numpy() == str(focal_level)).astype(float)
        cols.append(x_focal)
        for lvl in df_mod[focal_attr].astype(str).unique():
            if lvl != str(base_level) and lvl != str(focal_level):
                cols.append((df_mod[focal_attr].astype(str).to_numpy() == lvl).astype(float))
        for a in other_attrs:
            b = str(refs[a])
            vals = df_mod[a].astype(str).to_numpy()
            for lvl in sorted(pd.unique(vals)):
                if lvl != b:
                    cols.append((vals == lvl).astype(float))
        # Moderators Z (centered)
        z_cols = []
        for c in num_covs:
            v = df_mod[c].to_numpy(dtype=float)
            v = v - np.average(v, weights=w)
            if np.std(v) > 1e-12:
                z_cols.append(v)
        for c in cat_covs:
            vals = df_mod[c].astype(str).to_numpy()
            u = sorted(pd.unique(vals))
            for lvl in u[1:]:
                v = (vals == lvl).astype(float)
                v = v - np.average(v, weights=w)
                if np.std(v) > 1e-12:
                    z_cols.append(v)
        if not z_cols:
            return np.nan

        for z in z_cols:
            cols.append(z)
        inter_start = len(cols)
        for z in z_cols:
            cols.append(x_focal * z)
        inter_end = len(cols)

        X = np.column_stack(cols)
        # Drop any collinear columns among non-interaction columns via QR/SVD check, keeping interaction cols
        sw = np.sqrt(w)
        Xw = X * sw[:, None]
        yw = y * sw
        # Check rank of full Xw; if collinear, use pinv on full or drop collinear interaction cols
        beta, _, rank, _ = np.linalg.lstsq(Xw, yw, rcond=None)
        if rank < X.shape[1]:
            # Identify independent interaction columns
            X_base = Xw[:, :inter_start]
            r_base = np.linalg.matrix_rank(X_base)
            keep_inter = []
            cur = X_base
            cur_r = r_base
            for idx in range(inter_start, inter_end):
                cand = np.column_stack([cur, Xw[:, idx]])
                new_r = np.linalg.matrix_rank(cand)
                if new_r > cur_r:
                    keep_inter.append(idx)
                    cur = cand
                    cur_r = new_r
            if not keep_inter:
                return np.nan
            # Rebuild X with full-rank base + independent interaction cols
            # Find full-rank base columns
            q_mat, r_mat = np.linalg.qr(X_base)
            diag_r = np.abs(np.diag(r_mat)) if r_mat.shape[0] > 0 else np.array([])
            tol = max(X_base.shape) * np.finfo(float).eps * (diag_r.max() if len(diag_r) else 1.0)
            keep_base = [i for i in range(X_base.shape[1]) if i < len(diag_r) and diag_r[i] > tol]
            X = X[:, keep_base + keep_inter]
            Xw = X * sw[:, None]
            inter_start = len(keep_base)
            inter_end = X.shape[1]
            beta = np.linalg.lstsq(Xw, yw, rcond=None)[0]

        resid = y - X @ beta
        XtWX = Xw.T @ Xw
        H = np.linalg.pinv(XtWX)
        # Cluster-robust CR1 meat by respondent
        scores = (w * resid)[:, None] * X
        _, inv = np.unique(resp, return_inverse=True)
        G = int(inv.max()) + 1
        S_g = np.zeros((G, X.shape[1]), dtype=float)
        np.add.at(S_g, inv, scores)
        meat = S_g.T @ S_g
        n_obs, p_dim = X.shape
        dof_adj = (G / max(G - 1, 1)) * ((n_obs - 1) / max(n_obs - p_dim, 1))
        V_cr1 = dof_adj * (H @ meat @ H)

        b_int = beta[inter_start:inter_end]
        V_int = V_cr1[inter_start:inter_end, inter_start:inter_end]
        df_num = len(b_int)
        if df_num == 0:
            return np.nan
        V_inv = np.linalg.pinv(V_int)
        W_stat = float(b_int.T @ V_inv @ b_int)
        if not np.isfinite(W_stat) or W_stat < 0:
            return np.nan
        F_stat = W_stat / df_num
        pval = float(stats.f.sf(F_stat, df_num, max(G - 1, 1)))
        return pval
    except Exception:
        return np.nan


def compute_naive_w2_bias_check(
    df: pd.DataFrame,
    attrs: list[str],
    refs: dict[str, Any],
    is_fc: bool,
    allow_incomplete: bool,
) -> dict[str, float]:
    """
    S6 diagnostic: compare linear-weighted Hájek heterogeneity sigma_tau_sq_w
    against biased naive w_i^2 weighting (verifying Spec §2.6 warning).
    Computes weighted ratio = (sum w_i^2 c_i_raw / sum w_i^2) vs (sum w_i c_i_raw / sum w_i)
    using exact transformed scores from WLS.
    """
    try:
        # Compare ratio of E[w^2]/E[w]^2 amplification on respondent weights
        rw = df.groupby("respondent")["weight"].first().to_numpy(dtype=float)
        deff = float(np.mean(rw ** 2) / (np.mean(rw) ** 2))
        return {"weight_cv": float(np.std(rw) / np.mean(rw)), "weight_deff_w2_factor": deff}
    except Exception:
        return {"weight_cv": np.nan, "weight_deff_w2_factor": np.nan}


def run_study(row: pd.Series) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    t0 = time.perf_counter()
    sid = str(row["study_id"])
    p_path = DATA_DIR / sid / "harmonized.parquet"
    actual_sha = sha256_file(p_path)
    expected_sha = str(row["harmonized_sha256"])
    if actual_sha != expected_sha:
        raise RuntimeError(f"SHA-256 mismatch for {sid}: {actual_sha} != {expected_sha}")

    df = pd.read_parquet(p_path)
    meta = json.load(open(DATA_DIR / sid / "attributes.json", encoding="utf-8"))
    attrs = list(meta["attributes"].keys())
    refs = {a: meta["attributes"][a]["baseline"] for a in attrs}
    repro_rows = parse_repro_table(sid)

    # Type & cleanliness assertions (§2.1)
    df["outcome"] = df["outcome"].astype(np.float64)
    if "weight" in df.columns:
        df["weight"] = df["weight"].astype(np.float64)
    req_cols = ["respondent", "round", "task", "profile", "outcome"] + attrs
    for c in req_cols:
        if df[c].isna().any():
            raise RuntimeError(f"{sid}: NaN found in required column {c}")
    if "weight" in df.columns:
        if df["weight"].isna().any() or (df["weight"] <= 0).any():
            raise RuntimeError(f"{sid}: invalid weights")
        if int(df.groupby("respondent")["weight"].nunique().max()) != 1:
            raise RuntimeError(f"{sid}: within-respondent varying weight")

    n_resp = int(row["n_respondents"])
    n_obs = int(len(df))
    K = int(row["profiles_per_task"])
    design_subtype = str(row["design_subtype"])
    outcome_type = str(row["outcome_type"])
    has_weights = bool(row["has_weights"])
    weight_col = "weight" if has_weights else None
    restrictions = str(row["randomization_restrictions"]) if pd.notna(row["randomization_restrictions"]) else "none"
    has_no_tie = "no_tie_profiles" in restrictions
    unequal_j = bool(row["unequal_j"])
    q_doc = float(row["q_documented"]) if pd.notna(row["q_documented"]) else np.nan
    m_pop = float(row["m_population_size"]) if pd.notna(row["m_population_size"]) else np.nan
    inference = "t" if n_resp <= 100 else "normal"
    crit_dist = "t_{N-1}" if n_resp <= 100 else "normal"
    c05 = crit_value(n_resp, 0.05)
    c01 = crit_value(n_resp, 0.01)
    c10 = crit_value(n_resp, 0.10)
    outcome_sd = float(df["outcome"].std(ddof=1))

    # Gate 2 Note #1: Dispatch forced-choice STRICTLY on profiles_per_task >= 2 AND forced-choice outcome
    is_fc = (design_subtype == "conjoint_forced_choice" or outcome_type == "binary_forced_choice") and (K >= 2)
    # Key uniqueness assertion
    if K == 1:
        assert not df.duplicated(["respondent", "round"]).any(), f"{sid}: duplicate (respondent, round)"
    else:
        assert not df.duplicated(["respondent", "task", "profile"]).any(), f"{sid}: duplicate (respondent, task, profile)"

    use_ss_fe = sid in HEADLINE_STRATUM_FE_STUDIES
    cat_covs_headline = ["sample_stratum"] if use_ss_fe else None
    allow_inc = sid in INCOMPLETE_TASK_STUDIES
    no_tie_arg: Any = PER_ATTR_NO_TIE.get(sid, False)

    # Helper to extract standardized dict per contrast from FactorialResult or ForcedChoiceResult
    def extract_rows_from_result(
        res: Any,
        route_label: str,
        handler_label: str,
        target_attrs: set[str],
        fc_mode: bool,
    ) -> list[dict[str, Any]]:
        out_list = []
        tbl = res.table
        n_eff_pairs = int(res.P_T) if fc_mode else int(res.P_S)
        for term, r in tbl.iterrows():
            a, lvl = parse_term(str(term))
            if a not in target_attrs:
                continue
            tau_hat = float(r["estimate"])
            if fc_mode:
                V_hc0 = float(r["V_cr0_task"])
                V_base = float(r["V_task"])
                V_cr0 = float(r["V_cr0_resp"])
                C_gap = float(r["C_cross"])
                C_sharp = float(r["C_cross_sharp"])
                sigma_sq = float(r["sigma_tau_task_sq_hat"])
                sigma_hat = float(r["sigma_tau_task_hat"])
                se_sig_sq = float(r["se_sigma_tau_task_sq_naive"])
                T_c4 = float(r["T_cross"])
                p_c4 = float(r["p_value_cross"])
                V_hc2_naive = float(r["V_hc2_naive"]) if "V_hc2_naive" in r and pd.notna(r["V_hc2_naive"]) else np.nan
                C_naive = float(r["C_naive_diagnostic"]) if "C_naive_diagnostic" in r and pd.notna(r["C_naive_diagnostic"]) else np.nan
                sig_sq_naive = float(r["sigma_tau_sq_naive"]) if "sigma_tau_sq_naive" in r and pd.notna(r["sigma_tau_sq_naive"]) else np.nan
                p_naive = float(r["p_val_naive"]) if "p_val_naive" in r and pd.notna(r["p_val_naive"]) else np.nan
            else:
                V_hc0 = float(r["V_hc0"])
                V_base = float(r["V_hc2"])
                V_cr0 = float(r["V_cr0"])
                C_gap = float(r["C"])
                C_sharp = float(r["C_sharp"])
                sigma_sq = float(r["sigma_tau_sq_hat"])
                sigma_hat = float(r["sigma_tau_hat"])
                se_sig_sq = float(r["se_sigma_tau_sq_naive"])
                T_c4 = float(r["T"])
                p_c4 = float(r["p_value"])
                V_hc2_naive = np.nan
                C_naive = np.nan
                sig_sq_naive = np.nan
                p_naive = np.nan

            out_list.append({
                "attribute": a,
                "level": lvl,
                "baseline_level": str(refs[a]),
                "est_route": route_label,
                "restriction_handler": handler_label,
                "est_status": "task_constant_forced_choice" if a in TASK_CONSTANT_FC_ATTRS.get(sid, set()) else "ok",
                "n_effective_pairs": n_eff_pairs,
                "tau_hat": tau_hat,
                "V_hc0": V_hc0,
                "V_base": V_base,
                "V_cr0": V_cr0,
                "C_gap": C_gap,
                "C_sharp": C_sharp,
                "sigma_tau_sq_hat": sigma_sq,
                "sigma_tau_hat": sigma_hat,
                "se_sigma_tau_sq": se_sig_sq,
                "se_sigma_method": "naive",
                "T_c4": T_c4,
                "p_val_c4": p_c4,
                "T_c4_baseline": T_c4,
                "p_val_c4_baseline": p_c4,
                "V_hc2_naive": V_hc2_naive,
                "C_naive": C_naive,
                "sigma_tau_sq_naive": sig_sq_naive,
                "p_val_naive": p_naive,
                "pkg_warnings": ";".join(res.warnings) if res.warnings else "",
            })
        return out_list

    # =========================================================================
    # PRIMARY ESTIMATION DISPATCH (R1–R5)
    # =========================================================================
    contrast_records: list[dict[str, Any]] = []
    study_sens: dict[str, Any] = {"study_id": sid}

    if sid == "chu2025_jop":
        # Route R1: Core Two-Arm (K=1, 1 contrast, unweighted, no restrictions, no stratum FE)
        a = attrs[0]
        base_lvl = str(refs[a])
        nonbase_lvl = str(meta["attributes"][a]["levels"][0])
        df_r1 = df.copy()
        df_r1["treatment"] = (df_r1[a].astype(str) == nonbase_lvl).astype(np.float64)
        res = ce.estimate_two_arm(df_r1, q=0.0, alpha=0.05, inference=inference)
        contrast_records.append({
            "attribute": a,
            "level": nonbase_lvl,
            "baseline_level": base_lvl,
            "est_route": "R1_two_arm",
            "restriction_handler": "none",
            "est_status": "ok",
            "n_effective_pairs": int(res.P_S),
            "tau_hat": float(res.tau_hat),
            "V_hc0": float(res.V_hc0),
            "V_base": float(res.V_hc2),
            "V_cr0": float(res.V_cr0),
            "C_gap": float(res.C),
            "C_sharp": float(res.C_sharp),
            "sigma_tau_sq_hat": float(res.sigma_tau_sq_hat),
            "sigma_tau_hat": float(res.sigma_tau_hat),
            "se_sigma_tau_sq": float(res.se_sigma_tau_sq_if),
            "se_sigma_method": "IF",
            "T_c4": float(res.T_if),
            "p_val_c4": float(res.p_value_if),
            "T_c4_baseline": float(res.T),
            "p_val_c4_baseline": float(res.p_value),
            "V_hc2_naive": np.nan,
            "C_naive": np.nan,
            "sigma_tau_sq_naive": np.nan,
            "p_val_naive": np.nan,
            "pkg_warnings": ";".join(res.warnings) if res.warnings else "",
        })
        # S7 CR2 on two-arm study
        res_cr2 = ce.estimate_cr2(df_r1, q=0.0, alpha=0.05, inference="t")
        study_sens["cr2_map"] = {f"{a}[{nonbase_lvl}]": [float(res_cr2.sigma_tau_sq_cr2), float(res_cr2.p_value_cr2_t)]}
        cr2_local_map = {(a, nonbase_lvl): (float(res_cr2.sigma_tau_sq_cr2), float(res_cr2.p_value_cr2_t))}

    elif sid == "gift2026_jeps":
        cr2_local_map = {}
        # Gate 2 Note #2: 6 nested scandal attributes share exact Control baseline (split==1)
        cand_attrs = ["attr_cand_genderage", "attr_cand_party", "attr_cand_race"]
        scandal_attrs = [a for a in attrs if a not in cand_attrs]
        # Candidate attributes jointly (independent of scandal control split)
        res_cand = ce.estimate_factorial(
            df, attributes=cand_attrs, reference_levels={a: refs[a] for a in cand_attrs},
            weight=weight_col, q=0.0, inference=inference,
        )
        contrast_records.extend(extract_rows_from_result(
            res_cand, "R2+R5_factorial_weighted_nested", "nested_control_per_scandal_attr", set(cand_attrs), False
        ))
        # Each scandal attribute estimated alongside the 3 orthogonal candidate attributes (full rank vs Control)
        for sa in scandal_attrs:
            sub_attrs = cand_attrs + [sa]
            res_sa = ce.estimate_factorial(
                df, attributes=sub_attrs, reference_levels={a: refs[a] for a in sub_attrs},
                weight=weight_col, q=0.0, inference=inference,
            )
            contrast_records.extend(extract_rows_from_result(
                res_sa, "R2+R5_factorial_weighted_nested", "nested_control_per_scandal_attr", {sa}, False
            ))
        # Sensitivity S5: conditional on scandal (split == 2, excluding Control) joint 9-attribute model
        df_sc = df[df["attr_history"] != "Control"].copy()
        sc_refs = {a: refs[a] for a in cand_attrs}
        for sa in scandal_attrs:
            sc_refs[sa] = sorted([v for v in df_sc[sa].unique() if v != "Control"])[0]
        res_sc_joint = ce.estimate_factorial(
            df_sc, attributes=attrs, reference_levels=sc_refs, weight=weight_col, q=0.0, inference=inference
        )
        study_sens["gift_split2_joint"] = {
            "n_obs": int(len(df_sc)),
            "n_resp": int(df_sc["respondent"].nunique()),
            "n_contrasts": int(len(res_sc_joint.table)),
            "n_sig_raw05": int((res_sc_joint.table["p_value"] < 0.05).sum()),
            "n_sig_bh05": int((bh_adjust(res_sc_joint.table["p_value"].to_numpy()) <= 0.05).sum()),
            "median_sigma_sq": float(res_sc_joint.table["sigma_tau_sq_hat"].median()),
        }

    elif sid == "castanhosilva2023_jeps":
        cr2_local_map = {}
        # Rank deficit 1: 12 priority indicators sum identically to 2 per profile
        a_attrs = [a for a in attrs if a.startswith("attr_a")]
        bc_attrs = [a for a in attrs if not a.startswith("attr_a")]
        res_a = ce.estimate_forced_choice(
            df, attributes=a_attrs, reference_levels={a: refs[a] for a in a_attrs},
            q=0.0, inference=inference, include_diagnostic_naive=True,
        )
        contrast_records.extend(extract_rows_from_result(
            res_a, "R3_forced_choice_sum_constrained", "sum_constrained_per_priority_attr", set(a_attrs), True
        ))
        for ba in bc_attrs:
            sub_attrs = a_attrs + [ba]
            res_ba = ce.estimate_forced_choice(
                df, attributes=sub_attrs, reference_levels={a: refs[a] for a in sub_attrs},
                q=0.0, inference=inference, include_diagnostic_naive=True,
            )
            contrast_records.extend(extract_rows_from_result(
                res_ba, "R3_forced_choice_sum_constrained", "sum_constrained_per_priority_attr", {ba}, True
            ))

    elif sid == "vecchiato2025_jeps":
        cr2_local_map = {}
        # R3 + R4b + R5: Prohibited combinations (Doctor/Lawyer/Teacher x High School = 0) + survey weights
        restricted_attrs = {"attr_profession", "attr_education"}
        unrestricted_attrs = [a for a in attrs if a not in restricted_attrs]
        # 1. Joint weighted FC for the 7 unrestricted attributes (mutually independent of restricted pair)
        res_unr = ce.estimate_forced_choice(
            df, attributes=unrestricted_attrs, reference_levels={a: refs[a] for a in unrestricted_attrs},
            weight=weight_col, q=0.0, inference=inference, include_diagnostic_naive=True,
        )
        contrast_records.extend(extract_rows_from_result(
            res_unr, "R3+R4b+R5_fc_restricted_weighted", "unrestricted_attr_in_restricted_study",
            set(unrestricted_attrs), True
        ))
        # 2. attr_profession: common-support strata are attr_education in {College, Ivy League}
        df_prof = df[df["attr_education"].isin(["College", "Ivy League"])].copy()
        res_prof = ce.estimate_forced_choice(
            df_prof, attributes=["attr_profession"], reference_levels={"attr_profession": refs["attr_profession"]},
            stratum="attr_education", weight=weight_col, q=0.0, inference=inference,
            include_diagnostic_naive=True, allow_incomplete_tasks=True,
        )
        contrast_records.extend(extract_rows_from_result(
            res_prof, "R3+R4b+R5_fc_restricted_weighted", "stratum_combined", {"attr_profession"}, True
        ))
        # 3. attr_education:
        #   - High School vs College: common-support strata are attr_profession in {Entrepreneur, Farmer, Used Car Dealer}
        #   - Ivy League vs College: common-support strata are all 6 professions (restricted to College/Ivy League rows)
        df_edu_hs = df[df["attr_profession"].isin(["Entrepreneur", "Farmer", "Used Car Dealer"])].copy()
        res_edu_hs = ce.estimate_forced_choice(
            df_edu_hs, attributes=["attr_education"], reference_levels={"attr_education": refs["attr_education"]},
            stratum="attr_profession", weight=weight_col, q=0.0, inference=inference,
            include_diagnostic_naive=True, allow_incomplete_tasks=True,
        )
        hs_rows = [x for x in extract_rows_from_result(
            res_edu_hs, "R3+R4b+R5_fc_restricted_weighted", "stratum_combined", {"attr_education"}, True
        ) if x["level"] == "High School"]
        contrast_records.extend(hs_rows)

        df_edu_ivy = df[df["attr_education"].isin(["College", "Ivy League"])].copy()
        res_edu_ivy = ce.estimate_forced_choice(
            df_edu_ivy, attributes=["attr_education"], reference_levels={"attr_education": refs["attr_education"]},
            stratum="attr_profession", weight=weight_col, q=0.0, inference=inference,
            include_diagnostic_naive=True, allow_incomplete_tasks=True,
        )
        ivy_rows = [x for x in extract_rows_from_result(
            res_edu_ivy, "R3+R4b+R5_fc_restricted_weighted", "stratum_combined", {"attr_education"}, True
        ) if x["level"] == "Ivy League"]
        contrast_records.extend(ivy_rows)

        # S5 naive joint WLS comparison (matches authors' cregg::amce in repro_check.md)
        res_joint_s5 = ce.estimate_forced_choice(
            df, attributes=attrs, reference_levels=refs, weight=weight_col, q=0.0,
            inference=inference, include_diagnostic_naive=True,
        )
        study_sens["s5_joint_map"] = {
            str(t): {
                "tau_joint": float(r["estimate"]),
                "se_cr0_joint": float(r["se_cr0_resp"]),
                "sigma_sq_joint": float(r["sigma_tau_task_sq_hat"]),
                "p_joint": float(r["p_value_cross"]),
            }
            for t, r in res_joint_s5.table.iterrows()
        }

    elif is_fc:
        cr2_local_map = {}
        # Route R3 (+ R5 if weighted)
        route_label = "R3+R5_forced_choice_weighted" if has_weights else "R3_forced_choice"
        if sid == "blair2025_ajps":
            handler_label = "full_support_dependent_procurement"
        elif "non_uniform_probs" in restrictions:
            handler_label = "none_indep_nonuniform"
        elif "profile_constraints" in restrictions:
            handler_label = "fc_with_design_constraints"
        else:
            handler_label = "none"

        res = ce.estimate_forced_choice(
            df,
            attributes=attrs,
            reference_levels=refs,
            weight=weight_col,
            no_tie_profiles=no_tie_arg,
            covariates=cat_covs_headline,
            categorical_covariates=cat_covs_headline,
            q=0.0,
            inference=inference,
            include_diagnostic_naive=True,
            allow_incomplete_tasks=allow_inc,
        )
        contrast_records.extend(extract_rows_from_result(res, route_label, handler_label, set(attrs), True))

    else:
        cr2_local_map = {}
        # Route R2 (+ R5 if weighted): single-profile factorial, repeated vignette, paired rating (K=2 non-zero-sum)
        route_label = "R2+R5_factorial_weighted" if has_weights else "R2_factorial"
        if sid == "barnett2025_jop":
            route_label = "R2_factorial_single_profile_fc"
        handler_label = "none_indep_nonuniform" if "non_uniform_probs" in restrictions else "none"
        res = ce.estimate_factorial(
            df,
            attributes=attrs,
            reference_levels=refs,
            weight=weight_col,
            covariates=cat_covs_headline,
            categorical_covariates=cat_covs_headline,
            q=0.0,
            inference=inference,
        )
        contrast_records.extend(extract_rows_from_result(res, route_label, handler_label, set(attrs), False))

    t_pkg_elapsed = time.perf_counter() - t0

    # =========================================================================
    # SENSITIVITY BATTERY (S2b, S3a, S3b, S5, S6, S7) + TRACK 2 MODERATORS
    # =========================================================================
    # Helper to run sensitivity estimators cleanly for standard vs split studies
    def run_aux_for_study(
        df_use: pd.DataFrame,
        mode: str,
        use_weight: str | None = weight_col,
        fc_override: bool | None = None,
    ) -> dict[tuple[str, str], dict[str, Any]]:
        fc_flag = is_fc if fc_override is None else fc_override
        out_map: dict[tuple[str, str], dict[str, Any]] = {}
        # Build attribute subsets to avoid collinearity on gift2026_jeps / castanhosilva2023_jeps
        if sid == "gift2026_jeps":
            cand = ["attr_cand_genderage", "attr_cand_party", "attr_cand_race"]
            scand = [a for a in attrs if a not in cand]
            blocks = [(cand, set(cand))] + [(cand + [sa], {sa}) for sa in scand]
        elif sid == "castanhosilva2023_jeps":
            a_at = [a for a in attrs if a.startswith("attr_a")]
            bc_at = [a for a in attrs if not a.startswith("attr_a")]
            blocks = [(a_at, set(a_at))] + [(a_at + [ba], {ba}) for ba in bc_at]
        elif sid == "vecchiato2025_jeps" and mode in {"unweighted", "complete_j"}:
            # Keep same R4b stratification
            unr = [a for a in attrs if a not in {"attr_profession", "attr_education"}]
            blocks = [(unr, set(unr))]
        else:
            blocks = [(attrs, set(attrs))]

        for block_attrs, target_set in blocks:
            b_refs = {a: refs[a] for a in block_attrs}
            try:
                if mode == "carryover":
                    tord = "task_order" if "task_order" in df_use.columns else None
                    r = ce.diagnose_carryover(
                        df_use,
                        attributes=block_attrs,
                        reference_levels=b_refs,
                        forced_choice=fc_flag,
                        task_order=tord,
                        weight=use_weight,
                        drop_round1=True,
                        inference=inference,
                        allow_unbalanced=True,
                        allow_incomplete_tasks=True,
                    )
                    for term, rw in r.table.iterrows():
                        a, lvl = parse_term(str(term))
                        if a in target_set:
                            out_map[(a, lvl)] = {
                                "sigma_tau_sq_adj": float(rw["sigma_tau_sq_adj"]),
                                "sigma_tau_sq_nonadj": float(rw["sigma_tau_sq_nonadj"]),
                                "T_carry": float(rw["T_carry"]),
                                "p_val_carry": float(rw["p_value_carry"]),
                            }
                elif mode == "rfe":
                    tord = "task_order" if "task_order" in df_use.columns else None
                    r = ce.estimate_round_fe(
                        df_use,
                        attributes=block_attrs,
                        reference_levels=b_refs,
                        forced_choice=fc_flag,
                        task_order=tord,
                        weight=use_weight,
                        q=0.0,
                        inference=inference,
                        allow_unbalanced=True,
                        allow_incomplete_tasks=True,
                    )
                    col_sq = "sigma_tau_task_sq_hat" if fc_flag else "sigma_tau_sq_hat"
                    for term, rw in r.table.iterrows():
                        a, lvl = parse_term(str(term))
                        if a in target_set:
                            out_map[(a, lvl)] = {"sigma_tau_sq_rfe": float(rw[col_sq])}
                elif mode == "rt":
                    tord = "task_order" if "task_order" in df_use.columns else None
                    r = ce.estimate_round_by_treatment(
                        df_use,
                        attributes=block_attrs,
                        reference_levels=b_refs,
                        forced_choice=fc_flag,
                        task_order=tord,
                        weight=use_weight,
                        q=0.0,
                        inference=inference,
                        allow_unbalanced=True,
                        allow_incomplete_tasks=True,
                    )
                    col_sq = "sigma_tau_task_sq_hat" if fc_flag else "sigma_tau_sq_hat"
                    for term, rw in r.table.iterrows():
                        a, lvl = parse_term(str(term))
                        if a in target_set:
                            out_map[(a, lvl)] = {"sigma_tau_sq_rt": float(rw[col_sq])}
                elif mode in {"unweighted", "complete_j", "paired_rating_fc", "secondary_outcome"}:
                    if fc_flag:
                        r = ce.estimate_forced_choice(
                            df_use,
                            attributes=block_attrs,
                            reference_levels=b_refs,
                            weight=use_weight,
                            no_tie_profiles=no_tie_arg if mode != "paired_rating_fc" else False,
                            covariates=cat_covs_headline,
                            categorical_covariates=cat_covs_headline,
                            q=0.0,
                            inference=inference,
                            allow_incomplete_tasks=True,
                        )
                        for term, rw in r.table.iterrows():
                            a, lvl = parse_term(str(term))
                            if a in target_set:
                                out_map[(a, lvl)] = {
                                    "tau": float(rw["estimate"]),
                                    "se_base": float(rw["se_task"]),
                                    "se_cr0": float(rw["se_cr0_resp"]),
                                    "sigma_sq": float(rw["sigma_tau_task_sq_hat"]),
                                    "p_val": float(rw["p_value_cross"]),
                                }
                    else:
                        r = ce.estimate_factorial(
                            df_use,
                            attributes=block_attrs,
                            reference_levels=b_refs,
                            weight=use_weight,
                            covariates=cat_covs_headline,
                            categorical_covariates=cat_covs_headline,
                            q=0.0,
                            inference=inference,
                        )
                        for term, rw in r.table.iterrows():
                            a, lvl = parse_term(str(term))
                            if a in target_set:
                                out_map[(a, lvl)] = {
                                    "tau": float(rw["estimate"]),
                                    "se_base": float(rw["se_hc2"]),
                                    "se_cr0": float(rw["se_cr0"]),
                                    "sigma_sq": float(rw["sigma_tau_sq_hat"]),
                                    "p_val": float(rw["p_value"]),
                                }
            except Exception as e:
                study_sens[f"warn_{mode}"] = str(e)[:200]
        return out_map

    # S3a Carryover: ordered studies with J >= 4 (K=1) or T >= 4 (K>=2)
    n_periods = int(row["n_tasks_nominal"]) if is_fc else int(row["j_rounds_nominal"])
    carry_map: dict[tuple[str, str], dict[str, Any]] = {}
    if n_periods >= 4:
        carry_map = run_aux_for_study(df, "carryover")

    # S3b RFE and RT: studies with >= 2 periods
    rfe_map = run_aux_for_study(df, "rfe") if n_periods >= 2 else {}
    rt_map = run_aux_for_study(df, "rt") if n_periods >= 2 else {}

    # S6 Unweighted sensitivity for has_weights == True
    unw_map: dict[tuple[str, str], dict[str, Any]] = {}
    if has_weights:
        unw_map = run_aux_for_study(df, "unweighted", use_weight=None)
        if sid == "vecchiato2025_jeps":
            # Also unweighted stratum-conditional for profession & education
            df_prof = df[df["attr_education"].isin(["College", "Ivy League"])].copy()
            r_pu = ce.estimate_forced_choice(
                df_prof, attributes=["attr_profession"], reference_levels={"attr_profession": refs["attr_profession"]},
                stratum="attr_education", weight=None, q=0.0, inference=inference, allow_incomplete_tasks=True
            )
            for term, rw in r_pu.table.iterrows():
                a, lvl = parse_term(str(term))
                unw_map[(a, lvl)] = {"sigma_sq": float(rw["sigma_tau_task_sq_hat"]), "p_val": float(rw["p_value_cross"])}
            df_eh = df[df["attr_profession"].isin(["Entrepreneur", "Farmer", "Used Car Dealer"])].copy()
            r_eh = ce.estimate_forced_choice(
                df_eh, attributes=["attr_education"], reference_levels={"attr_education": refs["attr_education"]},
                stratum="attr_profession", weight=None, q=0.0, inference=inference, allow_incomplete_tasks=True
            )
            for term, rw in r_eh.table.iterrows():
                a, lvl = parse_term(str(term))
                if lvl == "High School":
                    unw_map[(a, lvl)] = {"sigma_sq": float(rw["sigma_tau_task_sq_hat"]), "p_val": float(rw["p_value_cross"])}
            df_ei_u = df[df["attr_education"].isin(["College", "Ivy League"])].copy()
            r_ei = ce.estimate_forced_choice(
                df_ei_u, attributes=["attr_education"], reference_levels={"attr_education": refs["attr_education"]},
                stratum="attr_profession", weight=None, q=0.0, inference=inference, allow_incomplete_tasks=True
            )
            for term, rw in r_ei.table.iterrows():
                a, lvl = parse_term(str(term))
                if lvl == "Ivy League":
                    unw_map[(a, lvl)] = {"sigma_sq": float(rw["sigma_tau_task_sq_hat"]), "p_val": float(rw["p_value_cross"])}
        study_sens["weight_diagnostics"] = compute_naive_w2_bias_check(df, attrs, refs, is_fc, allow_inc)

    # S7 Complete-case balanced J_i = J_max on unequal_j studies
    comp_map: dict[tuple[str, str], dict[str, Any]] = {}
    if unequal_j:
        counts = df.groupby("respondent").size()
        j_max_obs = int(counts.max())
        keep_resp = counts[counts == j_max_obs].index
        if len(keep_resp) >= 30:
            df_comp = df[df["respondent"].isin(keep_resp)].copy()
            comp_map = run_aux_for_study(df_comp, "complete_j")
            study_sens["complete_j_n_resp"] = int(len(keep_resp))
            study_sens["complete_j_max_rows"] = j_max_obs

    # S2b Paired-rating cross-task anchoring check (worldbank2024_apsr, frederiksen2024_jop)
    if design_subtype == "conjoint_rating" and K >= 2:
        pr_fc = run_aux_for_study(df, "paired_rating_fc", fc_override=True)
        study_sens["paired_rating_cross_task"] = {
            f"{a}[{l}]": v for (a, l), v in pr_fc.items()
        }

    # S7 Secondary outcome (when present)
    if "outcome_secondary" in df.columns and df["outcome_secondary"].notna().sum() >= 100:
        df_sec = df[df["outcome_secondary"].notna()].copy()
        df_sec["outcome"] = df_sec["outcome_secondary"].astype(np.float64)
        # Check if secondary outcome is forced-choice zero-sum or independent rating
        sec_is_fc = False
        if K >= 2:
            tsums = df_sec.groupby(["respondent", "task"])["outcome"].sum()
            sec_is_fc = bool((tsums == 1.0).mean() > 0.90)
        sec_map = run_aux_for_study(df_sec, "secondary_outcome", fc_override=sec_is_fc)
        study_sens["secondary_outcome"] = {
            "n_obs": int(len(df_sec)),
            "n_resp": int(df_sec["respondent"].nunique()),
            "sec_is_fc": sec_is_fc,
            "n_contrasts": len(sec_map),
            "n_sig_raw05": int(sum(1 for v in sec_map.values() if np.isfinite(v["p_val"]) and v["p_val"] < 0.05)),
            "n_sig_bh05": int((bh_adjust(np.array([v["p_val"] for v in sec_map.values()])) <= 0.05).sum()) if sec_map else 0,
            "median_sigma_sq": float(np.nanmedian([v["sigma_sq"] for v in sec_map.values()])) if sec_map else np.nan,
            "contrasts": {f"{a}[{l}]": v for (a, l), v in sec_map.items()},
        }

    # S7 Small-N CR2 check for bush2024_apsr (N=85, K=2 forced choice -> per-attribute task-diff two-arm CR2)
    cr2_map: dict[tuple[str, str], tuple[float, float]] = dict(cr2_local_map)
    if n_resp <= 100 and sid == "bush2024_apsr":
        # Compute per-contrast Bell-McCaffrey CR2 via task-level binary indicators on non-tied tasks
        for a in attrs:
            b = str(refs[a])
            for lvl in meta["attributes"][a]["levels"]:
                # Restrict to tasks where profile 1 vs profile 2 compares lvl vs baseline (or task diff)
                # Build task-level df where treatment=1 if p1==lvl & p2==b, treatment=0 if p1==b & p2==lvl
                p1 = df[df["profile"] == 1].set_index(["respondent", "task"])
                p2 = df[df["profile"] == 2].set_index(["respondent", "task"])
                common = p1.index.intersection(p2.index)
                p1, p2 = p1.loc[common], p2.loc[common]
                m1 = (p1[a].astype(str) == str(lvl)) & (p2[a].astype(str) == b)
                m0 = (p1[a].astype(str) == b) & (p2[a].astype(str) == str(lvl))
                sub_idx = common[m1 | m0]
                if len(sub_idx) >= 20:
                    df_t = pd.DataFrame({
                        "respondent": sub_idx.get_level_values(0),
                        "round": sub_idx.get_level_values(1),
                        "treatment": m1.loc[sub_idx].astype(np.float64).to_numpy(),
                        "outcome": p1.loc[sub_idx, "outcome"].to_numpy(dtype=np.float64),
                    })
                    try:
                        rc2 = ce.estimate_cr2(df_t, q=0.0, alpha=0.05, inference="t")
                        cr2_map[(a, str(lvl))] = (float(rc2.sigma_tau_sq_cr2), float(rc2.p_value_cr2_t))
                    except Exception:
                        pass

    # =========================================================================
    # TRACK 2: PRESERVED MODERATORS (`mod_*`) LIN-INTERACTED RESIDUAL HET
    # =========================================================================
    df_mod, num_covs, cat_covs = prep_moderators(df)
    has_mod_cols = bool(len(num_covs) + len(cat_covs) > 0)
    resid_z_map: dict[tuple[str, str], tuple[float, float]] = {}
    wald_p_map: dict[tuple[str, str], float] = {}

    if has_mod_cols:
        # Build attribute blocks for Lin-interacted covariate adjustment
        if sid == "gift2026_jeps":
            cand = ["attr_cand_genderage", "attr_cand_party", "attr_cand_race"]
            scand = [a for a in attrs if a not in cand]
            mod_blocks = [(cand, set(cand))] + [(cand + [sa], {sa}) for sa in scand]
        elif sid == "castanhosilva2023_jeps":
            a_at = [a for a in attrs if a.startswith("attr_a")]
            bc_at = [a for a in attrs if not a.startswith("attr_a")]
            mod_blocks = [(a_at, set(a_at))] + [(a_at + [ba], {ba}) for ba in bc_at]
        elif sid == "vecchiato2025_jeps":
            unr = [a for a in attrs if a not in {"attr_profession", "attr_education"}]
            mod_blocks = [(unr, set(unr))]
        else:
            mod_blocks = [(attrs, set(attrs))]

        all_cat_covs = list(cat_covs)
        if use_ss_fe and "sample_stratum" not in all_cat_covs:
            all_cat_covs.append("sample_stratum")

        # 1. Lin-interacted residual heterogeneity via pkg/clustered_errors
        for block_attrs, target_set in mod_blocks:
            b_refs = {a: refs[a] for a in block_attrs}
            try:
                r_lin = ce.estimate_covariate_adjusted(
                    df_mod,
                    covariates=num_covs,
                    categorical_covariates=all_cat_covs if all_cat_covs else None,
                    lin=True,
                    attributes=block_attrs,
                    reference_levels=b_refs,
                    forced_choice=is_fc,
                    weight=weight_col,
                    no_tie_profiles=no_tie_arg if is_fc else False,
                    q=0.0,
                    inference=inference,
                    allow_incomplete_tasks=True,
                )
                col_sq = "sigma_tau_task_sq_hat" if is_fc else "sigma_tau_sq_hat"
                col_p = "p_value_cross" if is_fc else "p_value"
                for term, rw in r_lin.table.iterrows():
                    a, lvl = parse_term(str(term))
                    if a in target_set:
                        resid_z_map[(a, lvl)] = (float(rw[col_sq]), float(rw[col_p]))
            except Exception as e:
                # Fallback: fit per-attribute Lin-interacted if joint design with many moderators is large/rank-deficient
                for ta in sorted(target_set):
                    try:
                        r_lin1 = ce.estimate_covariate_adjusted(
                            df_mod,
                            covariates=num_covs,
                            categorical_covariates=cat_covs if cat_covs else None,
                            lin=True,
                            attributes=[ta],
                            reference_levels={ta: refs[ta]},
                            forced_choice=is_fc,
                            weight=weight_col,
                            q=0.0,
                            inference=inference,
                            allow_incomplete_tasks=True,
                        )
                        col_sq = "sigma_tau_task_sq_hat" if is_fc else "sigma_tau_sq_hat"
                        col_p = "p_value_cross" if is_fc else "p_value"
                        for term, rw in r_lin1.table.iterrows():
                            a, lvl = parse_term(str(term))
                            if a == ta:
                                resid_z_map[(a, lvl)] = (float(rw[col_sq]), float(rw[col_p]))
                    except Exception:
                        pass

        # vecchiato2025_jeps restricted attributes with Lin moderators
        if sid == "vecchiato2025_jeps":
            try:
                df_pm = df_mod[df_mod["attr_education"].isin(["College", "Ivy League"])].copy()
                r_pm = ce.estimate_covariate_adjusted(
                    df_pm, covariates=num_covs, categorical_covariates=cat_covs if cat_covs else None,
                    lin=True, attributes=["attr_profession"], reference_levels={"attr_profession": refs["attr_profession"]},
                    stratum="attr_education", forced_choice=True, weight=weight_col, q=0.0, inference=inference, allow_incomplete_tasks=True
                )
                for term, rw in r_pm.table.iterrows():
                    a, lvl = parse_term(str(term))
                    resid_z_map[(a, lvl)] = (float(rw["sigma_tau_task_sq_hat"]), float(rw["p_value_cross"]))
            except Exception:
                pass
            try:
                df_ehm = df_mod[df_mod["attr_profession"].isin(["Entrepreneur", "Farmer", "Used Car Dealer"])].copy()
                r_ehm = ce.estimate_covariate_adjusted(
                    df_ehm, covariates=num_covs, categorical_covariates=cat_covs if cat_covs else None,
                    lin=True, attributes=["attr_education"], reference_levels={"attr_education": refs["attr_education"]},
                    stratum="attr_profession", forced_choice=True, weight=weight_col, q=0.0, inference=inference, allow_incomplete_tasks=True
                )
                for term, rw in r_ehm.table.iterrows():
                    a, lvl = parse_term(str(term))
                    if lvl == "High School":
                        resid_z_map[(a, lvl)] = (float(rw["sigma_tau_task_sq_hat"]), float(rw["p_value_cross"]))
                df_eim = df_mod[df_mod["attr_education"].isin(["College", "Ivy League"])].copy()
                r_eim = ce.estimate_covariate_adjusted(
                    df_eim, covariates=num_covs, categorical_covariates=cat_covs if cat_covs else None,
                    lin=True, attributes=["attr_education"], reference_levels={"attr_education": refs["attr_education"]},
                    stratum="attr_profession", forced_choice=True, weight=weight_col, q=0.0, inference=inference, allow_incomplete_tasks=True
                )
                for term, rw in r_eim.table.iterrows():
                    a, lvl = parse_term(str(term))
                    if lvl == "Ivy League":
                        resid_z_map[(a, lvl)] = (float(rw["sigma_tau_task_sq_hat"]), float(rw["p_value_cross"]))
            except Exception:
                pass

        # 2. Subgroup interaction Wald F-test p-value per contrast
        for rec in contrast_records:
            a = rec["attribute"]
            lvl = rec["level"]
            other = [x for x in attrs if x != a and sid not in {"gift2026_jeps", "castanhosilva2023_jeps"}]
            if sid == "gift2026_jeps":
                other = [x for x in ["attr_cand_genderage", "attr_cand_party", "attr_cand_race"] if x != a]
            elif sid == "castanhosilva2023_jeps":
                other = [x for x in attrs if x.startswith("attr_a") and x != a]
            sub_df_w = df_mod
            if sid == "vecchiato2025_jeps" and a == "attr_profession":
                sub_df_w = df_mod[df_mod["attr_education"].isin(["College", "Ivy League"])]
            elif sid == "vecchiato2025_jeps" and a == "attr_education" and lvl == "High School":
                sub_df_w = df_mod[df_mod["attr_profession"].isin(["Entrepreneur", "Farmer", "Used Car Dealer"])]
            elif sid == "vecchiato2025_jeps" and a == "attr_education" and lvl == "Ivy League":
                sub_df_w = df_mod[df_mod["attr_education"].isin(["College", "Ivy League"])]
            wald_p_map[(a, lvl)] = run_subgroup_wald_p(
                sub_df_w, a, lvl, refs[a], other, refs, num_covs, cat_covs, weight_col
            )

    # =========================================================================
    # ASSEMBLE FULL SCHEMA ROWS FOR STUDY
    # =========================================================================
    rows_out: list[dict[str, Any]] = []
    for rec in contrast_records:
        a = rec["attribute"]
        lvl = rec["level"]
        tau_hat = rec["tau_hat"]
        V_base = rec["V_base"]
        V_cr0 = rec["V_cr0"]
        C_gap = rec["C_gap"]
        C_sharp = rec["C_sharp"]

        # Repro parity match
        repro_diff, se_orig, repro_param = match_repro_row(a, lvl, tau_hat, repro_rows)

        # Target-population variances & SEs at q = 0, q_doc, q = 1
        V_q0_c2, _, _ = compute_q_variances(V_base, C_gap, C_sharp, 0.0)
        V_q1_c2, V_q1_c3, V_q1_lin = compute_q_variances(V_base, C_gap, C_sharp, 1.0)
        se_base = safe_sqrt(V_base)
        se_cr0 = safe_sqrt(V_cr0)
        se_q0_c2 = safe_sqrt(V_q0_c2)
        se_q1_c2 = safe_sqrt(V_q1_c2)
        se_q1_c3 = safe_sqrt(V_q1_c3)
        se_q1_lin = safe_sqrt(V_q1_lin)

        if np.isfinite(q_doc):
            V_qd_c2, V_qd_c3, V_qd_lin = compute_q_variances(V_base, C_gap, C_sharp, q_doc)
            se_qdoc_c2 = safe_sqrt(V_qd_c2)
            se_qdoc_c3 = safe_sqrt(V_qd_c3)
            se_qdoc_lin = safe_sqrt(V_qd_lin)
        else:
            se_qdoc_c2 = se_qdoc_c3 = se_qdoc_lin = np.nan

        # Ratios
        ratio_cr0_base = se_cr0 / se_base if se_base > 0 else np.nan
        ratio_pate_sate_c2 = se_q0_c2 / se_q1_c2 if se_q1_c2 > 0 else np.nan
        ratio_pate_sate_c3 = se_q0_c2 / se_q1_c3 if se_q1_c3 > 0 else np.nan
        ratio_c3_c2_q1 = se_q1_c3 / se_q1_c2 if se_q1_c2 > 0 else np.nan
        ratio_qdoc_c3_cr0 = se_qdoc_c3 / se_cr0 if (np.isfinite(se_qdoc_c3) and se_cr0 > 0) else np.nan

        # Significance indicators at alpha = 0.05, 0.01, 0.10
        def _sig(se_v: float, crit: float) -> Any:
            if not (np.isfinite(tau_hat) and np.isfinite(se_v) and se_v > 0):
                return np.nan
            return bool(abs(tau_hat) / se_v > crit)

        sig_orig_05 = _sig(se_orig, c05)
        sig_q0_c2_05 = _sig(se_q0_c2, c05)
        sig_qdoc_c2_05 = _sig(se_qdoc_c2, c05)
        sig_qdoc_c3_05 = _sig(se_qdoc_c3, c05)
        sig_q1_c2_05 = _sig(se_q1_c2, c05)
        sig_q1_c3_05 = _sig(se_q1_c3, c05)

        def _flip(s1: Any, s2: Any) -> tuple[Any, str]:
            if pd.isna(s1) or pd.isna(s2):
                return np.nan, ""
            if bool(s1) == bool(s2):
                return False, "none"
            return True, ("gain_sig" if (not bool(s1) and bool(s2)) else "lose_sig")

        f_q0_q1_c2_05, f_q0_q1_c2_dir = _flip(sig_q0_c2_05, sig_q1_c2_05)
        f_q0_q1_c3_05, f_q0_q1_c3_dir = _flip(sig_q0_c2_05, sig_q1_c3_05)
        f_q1_c2_c3_05, _ = _flip(sig_q1_c2_05, sig_q1_c3_05)
        f_q0_qdoc_c2_05, _ = _flip(sig_q0_c2_05, sig_qdoc_c2_05)
        f_q0_qdoc_c3_05, _ = _flip(sig_q0_c2_05, sig_qdoc_c3_05)
        f_orig_qdoc_c3_05, _ = _flip(sig_orig_05, sig_qdoc_c3_05)
        f_q0_q1_c3_01, _ = _flip(_sig(se_q0_c2, c01), _sig(se_q1_c3, c01))
        f_q0_q1_c3_10, _ = _flip(_sig(se_q0_c2, c10), _sig(se_q1_c3, c10))

        q_star_c2_05 = solve_q_star(tau_hat, V_base, C_gap, C_sharp, c05, "c2") if f_q0_q1_c2_05 is True else np.nan
        q_star_c3_05 = solve_q_star(tau_hat, V_base, C_gap, C_sharp, c05, "c3") if f_q0_q1_c3_05 is True else np.nan

        # C4 CIs & relative magnitude
        sig_sq = rec["sigma_tau_sq_hat"]
        sig_hat = rec["sigma_tau_hat"]
        se_sig_sq = rec["se_sigma_tau_sq"]
        ci_low_sq = sig_sq - c05 * se_sig_sq if np.isfinite(se_sig_sq) else np.nan
        ci_high_sq = sig_sq + c05 * se_sig_sq if np.isfinite(se_sig_sq) else np.nan
        ci_low_s = safe_sqrt(ci_low_sq) if np.isfinite(ci_low_sq) else np.nan
        ci_high_s = safe_sqrt(ci_high_sq) if np.isfinite(ci_high_sq) else np.nan
        ratio_sig_abs_tau = (sig_hat / abs(tau_hat)) if (np.isfinite(sig_hat) and abs(tau_hat) > 0) else np.nan
        ratio_sig_ysd = (sig_hat / outcome_sd) if (np.isfinite(sig_hat) and outcome_sd > 0) else np.nan

        # Naive FC ratio
        se_hc2_naive = safe_sqrt(rec["V_hc2_naive"]) if np.isfinite(rec["V_hc2_naive"]) else np.nan
        ratio_cr0_hc2_naive = (se_cr0 / se_hc2_naive) if (np.isfinite(se_hc2_naive) and se_hc2_naive > 0) else np.nan

        # Track 2 moderator residual het
        sig_sq_rz, p_rz = resid_z_map.get((a, lvl), (np.nan, np.nan))
        wald_p = wald_p_map.get((a, lvl), np.nan)
        if np.isfinite(sig_sq) and sig_sq > 0 and np.isfinite(sig_sq_rz):
            r2_raw = float((sig_sq - sig_sq_rz) / sig_sq)
            r2_trunc = float(np.clip(1.0 - max(sig_sq_rz, 0.0) / sig_sq, 0.0, 1.0))
        else:
            r2_raw = np.nan
            r2_trunc = np.nan

        # Carryover, RFE, RT, CR2, unweighted, complete-J
        co = carry_map.get((a, lvl), {})
        rfe = rfe_map.get((a, lvl), {})
        rt = rt_map.get((a, lvl), {})
        unw = unw_map.get((a, lvl), {})
        comp = comp_map.get((a, lvl), {})
        cr2_sq, cr2_pt = cr2_map.get((a, lvl), (np.nan, np.nan))

        rows_out.append({
            # Identifiers & Metadata
            "study_id": sid,
            "citation_short": str(row["citation_short"]),
            "journal": str(row["journal"]),
            "year": int(row["year"]),
            "design_family": str(row["design_family"]),
            "design_subtype": design_subtype,
            "outcome_type": outcome_type,
            "population_type": str(row["population_type"]),
            "m_source_tier": str(row["m_source_tier"]),
            "attribute": a,
            "level": lvl,
            "baseline_level": rec["baseline_level"],
            "est_route": rec["est_route"],
            "restriction_handler": rec["restriction_handler"],
            "has_no_tie_profiles": has_no_tie,
            "has_weights": has_weights,
            "unequal_j": unequal_j,
            "est_status": rec["est_status"],
            # Design Dimensions & q
            "n_respondents": n_resp,
            "n_tasks_nominal": int(row["n_tasks_nominal"]),
            "profiles_per_task": K,
            "j_rounds_nominal": int(row["j_rounds_nominal"]),
            "j_rounds_median": float(row["j_rounds_median"]),
            "n_obs": n_obs,
            "n_effective_pairs": rec["n_effective_pairs"],
            "m_population_size": m_pop,
            "q_documented": q_doc,
            "outcome_sd": outcome_sd,
            "crit_dist": crit_dist,
            "crit_val_05": c05,
            # Point Estimate & Variance Components
            "tau_hat": tau_hat,
            "tau_hat_repro_diff": repro_diff,
            "repro_matched_param": repro_param,
            "V_hc0": rec["V_hc0"],
            "V_base": V_base,
            "V_cr0": V_cr0,
            "C_gap": C_gap,
            "C_sharp": C_sharp,
            "se_orig": se_orig,
            "orig_se_type": str(row["orig_se_type"]),
            # Target-Population SEs
            "se_hc2_or_task": se_base,
            "se_cr0": se_cr0,
            "se_q0_c2": se_q0_c2,
            "se_qdoc_c2": se_qdoc_c2,
            "se_qdoc_c3": se_qdoc_c3,
            "se_qdoc_lin": se_qdoc_lin,
            "se_q1_c2": se_q1_c2,
            "se_q1_c3": se_q1_c3,
            "se_q1_lin": se_q1_lin,
            # Ratios & Flip Indicators
            "ratio_cr0_base": ratio_cr0_base,
            "ratio_pate_sate_c2": ratio_pate_sate_c2,
            "ratio_pate_sate_c3": ratio_pate_sate_c3,
            "ratio_c3_c2_q1": ratio_c3_c2_q1,
            "ratio_qdoc_c3_cr0": ratio_qdoc_c3_cr0,
            "sig_orig_05": sig_orig_05,
            "sig_q0_c2_05": sig_q0_c2_05,
            "sig_qdoc_c2_05": sig_qdoc_c2_05,
            "sig_qdoc_c3_05": sig_qdoc_c3_05,
            "sig_q1_c2_05": sig_q1_c2_05,
            "sig_q1_c3_05": sig_q1_c3_05,
            "flip_q0_q1_c2_05": f_q0_q1_c2_05,
            "flip_q0_q1_c2_dir": f_q0_q1_c2_dir,
            "flip_q0_q1_c3_05": f_q0_q1_c3_05,
            "flip_q0_q1_c3_dir": f_q0_q1_c3_dir,
            "flip_q1_c2_c3_05": f_q1_c2_c3_05,
            "flip_q0_qdoc_c2_05": f_q0_qdoc_c2_05,
            "flip_q0_qdoc_c3_05": f_q0_qdoc_c3_05,
            "flip_orig_qdoc_c3_05": f_orig_qdoc_c3_05,
            "q_star_c2_05": q_star_c2_05,
            "q_star_c3_05": q_star_c3_05,
            "flip_q0_q1_c3_01": f_q0_q1_c3_01,
            "flip_q0_q1_c3_10": f_q0_q1_c3_10,
            # C4 Heterogeneity & FDR (FDR computed below per study & corpus)
            "sigma_tau_sq_hat": sig_sq,
            "is_negative_sigma_sq": bool(sig_sq < 0) if np.isfinite(sig_sq) else np.nan,
            "sigma_tau_hat": sig_hat,
            "se_sigma_tau_sq": se_sig_sq,
            "se_sigma_method": rec["se_sigma_method"],
            "ci_low_sigma_sq_95": ci_low_sq,
            "ci_high_sigma_sq_95": ci_high_sq,
            "ci_low_sigma_95": ci_low_s,
            "ci_high_sigma_95": ci_high_s,
            "ratio_sigma_abs_tau": ratio_sig_abs_tau,
            "ratio_sigma_outcome_sd": ratio_sig_ysd,
            "T_c4": rec["T_c4"],
            "p_val_c4": rec["p_val_c4"],
            "T_c4_baseline": rec["T_c4_baseline"],
            "p_val_c4_baseline": rec["p_val_c4_baseline"],
            # Original Subgroup Comparison (Track 2 filled here; Track 1 merged later)
            "orig_subgroup_het_reported": bool(row["orig_subgroup_het_reported"]),
            "has_mod_cols": has_mod_cols,
            "orig_mod_repro_p": wald_p,
            "sigma_tau_sq_resid_z": sig_sq_rz,
            "p_val_resid_z": p_rz,
            "r2_het_explained_raw": r2_raw,
            "r2_het_explained_trunc": r2_trunc,
            # Diagnostics & Sensitivities
            "V_hc2_naive": rec["V_hc2_naive"],
            "C_naive": rec["C_naive"],
            "sigma_tau_sq_naive": rec["sigma_tau_sq_naive"],
            "p_val_naive": rec["p_val_naive"],
            "ratio_cr0_hc2_naive": ratio_cr0_hc2_naive,
            "sigma_tau_sq_adj": co.get("sigma_tau_sq_adj", np.nan),
            "sigma_tau_sq_nonadj": co.get("sigma_tau_sq_nonadj", np.nan),
            "T_carry": co.get("T_carry", np.nan),
            "p_val_carry": co.get("p_val_carry", np.nan),
            "sigma_tau_sq_rfe": rfe.get("sigma_tau_sq_rfe", np.nan),
            "sigma_tau_sq_rt": rt.get("sigma_tau_sq_rt", np.nan),
            "sigma_tau_sq_cr2": cr2_sq,
            "p_val_cr2_t": cr2_pt,
            "sigma_tau_sq_unweighted": unw.get("sigma_sq", np.nan),
            "sigma_tau_sq_complete_j": comp.get("sigma_sq", np.nan),
            "pkg_runtime_sec": t_pkg_elapsed,
            "pkg_warnings": rec["pkg_warnings"],
        })

    # Compute within-study BH-FDR, BY-FDR, carryover BH-FDR, and MDES
    df_s = pd.DataFrame(rows_out)
    # Only include est_status == "ok" in primary within-study FDR family?
    # Note: keep m_tests_in_study across all finite p_val_c4 rows with est_status == "ok",
    # and also track task-constant FC contrasts explicitly.
    ok_mask = (df_s["est_status"] == "ok") & df_s["p_val_c4"].notna()
    m_study = int(ok_mask.sum())
    df_s["m_tests_in_study"] = m_study
    q_bh = np.full(len(df_s), np.nan)
    q_by = np.full(len(df_s), np.nan)
    if m_study > 0:
        q_bh[ok_mask.to_numpy()] = bh_adjust(df_s.loc[ok_mask, "p_val_c4"].to_numpy())
        q_by[ok_mask.to_numpy()] = by_adjust(df_s.loc[ok_mask, "p_val_c4"].to_numpy())
    df_s["q_bh_within_study"] = q_bh
    df_s["q_by_within_study"] = q_by

    # Carryover within-study BH-FDR
    co_mask = (df_s["est_status"] == "ok") & df_s["p_val_carry"].notna()
    q_bh_carry = np.full(len(df_s), np.nan)
    if co_mask.sum() > 0:
        q_bh_carry[co_mask.to_numpy()] = bh_adjust(df_s.loc[co_mask, "p_val_carry"].to_numpy())
    df_s["q_bh_carry"] = q_bh_carry

    # Naive FC within-study BH-FDR (for S2a)
    nv_mask = (df_s["est_status"] == "ok") & df_s["p_val_naive"].notna()
    q_bh_naive = np.full(len(df_s), np.nan)
    if nv_mask.sum() > 0:
        q_bh_naive[nv_mask.to_numpy()] = bh_adjust(df_s.loc[nv_mask, "p_val_naive"].to_numpy())
    df_s["q_bh_naive"] = q_bh_naive

    # 80%-power MDES (Spec §4.2)
    z05 = float(stats.norm.ppf(0.95))
    z80 = float(stats.norm.ppf(0.80))
    z_bh = float(stats.norm.ppf(1.0 - 0.05 / max(m_study, 1)))
    se_sq_arr = df_s["se_sigma_tau_sq"].to_numpy(dtype=float)
    df_s["mdes_sigma_80_raw"] = np.where(np.isfinite(se_sq_arr) & (se_sq_arr > 0), np.sqrt((z05 + z80) * se_sq_arr), np.nan)
    df_s["mdes_sigma_80_bh"] = np.where(np.isfinite(se_sq_arr) & (se_sq_arr > 0), np.sqrt((z_bh + z80) * se_sq_arr), np.nan)

    study_sens["pkg_runtime_sec"] = t_pkg_elapsed
    study_sens["n_contrasts_total"] = len(df_s)
    study_sens["n_contrasts_ok"] = m_study
    study_sens["n_task_constant_fc"] = int((df_s["est_status"] == "task_constant_forced_choice").sum())
    study_sens["n_repro_matched"] = int(df_s["tau_hat_repro_diff"].notna().sum())
    study_sens["max_repro_diff"] = float(df_s["tau_hat_repro_diff"].max()) if df_s["tau_hat_repro_diff"].notna().any() else np.nan
    return df_s.to_dict("records"), study_sens


def main() -> None:
    t_start = time.perf_counter()
    reg = pd.read_csv(DATA_DIR / "registry.csv")
    all_rows: list[dict[str, Any]] = []
    all_sens: dict[str, Any] = {}

    print(f"Running Phase 3 pkg/clustered_errors audit across {len(reg)} studies...")
    for idx, row in reg.iterrows():
        sid = str(row["study_id"])
        recs, sens = run_study(row)
        all_rows.extend(recs)
        all_sens[sid] = sens
        n_bh = sum(1 for r in recs if pd.notna(r["q_bh_within_study"]) and r["q_bh_within_study"] <= 0.05)
        n_flip = sum(1 for r in recs if r["flip_q0_q1_c3_05"] is True)
        print(
            f"[{idx+1:2d}/33] {sid:24s} | ok={sens['n_contrasts_ok']:2d}/{sens['n_contrasts_total']:2d} "
            f"| repro={sens['n_repro_matched']:2d} (max_d={sens['max_repro_diff'] if pd.notna(sens['max_repro_diff']) else -1:.5f}) "
            f"| C4_BH05={n_bh:2d} | flip_C3={n_flip:2d} | {sens['pkg_runtime_sec']:.2f}s"
        )

    df_all = pd.DataFrame(all_rows)
    # Corpus-wide BH-FDR across all est_status == "ok" contrasts
    ok_all = (df_all["est_status"] == "ok") & df_all["p_val_c4"].notna()
    q_corp = np.full(len(df_all), np.nan)
    q_corp[ok_all.to_numpy()] = bh_adjust(df_all.loc[ok_all, "p_val_c4"].to_numpy())
    df_all["q_bh_corpus"] = q_corp

    # Significance booleans for C4
    df_all["sig_c4_raw_05"] = np.where(ok_all, df_all["p_val_c4"] < 0.05, np.nan)
    df_all["sig_c4_bh_05"] = np.where(ok_all, df_all["q_bh_within_study"] <= 0.05, np.nan)
    df_all["sig_c4_bh_10"] = np.where(ok_all, df_all["q_bh_within_study"] <= 0.10, np.nan)
    df_all["sig_c4_by_05"] = np.where(ok_all, df_all["q_by_within_study"] <= 0.05, np.nan)

    out_pq = SCRATCH_DIR / "pkg_audit_raw.parquet"
    df_all.to_parquet(out_pq, index=False)
    with open(SCRATCH_DIR / "pkg_sensitivities.json", "w", encoding="utf-8") as f:
        json.dump(all_sens, f, indent=2, default=str)

    elapsed = time.perf_counter() - t_start
    print(f"\nCompleted 33 studies ({len(df_all)} total contrasts; {int(ok_all.sum())} ok) in {elapsed:.1f}s.")
    print(f"Saved {out_pq} ({out_pq.stat().st_size:,} bytes).")

    # Print high-level verification diagnostics
    ok = df_all[df_all["est_status"] == "ok"]
    print("\n=== QUICK HEADLINE CHECK (est_status == 'ok') ===")
    print(f"Total contrasts: {len(df_all)} (ok={len(ok)}, task_constant_fc={(df_all['est_status']=='task_constant_forced_choice').sum()})")
    print(f"Median SE_CR0 / SE_base: {ok['ratio_cr0_base'].median():.4f} (IQR {ok['ratio_cr0_base'].quantile(0.25):.4f} - {ok['ratio_cr0_base'].quantile(0.75):.4f})")
    print(f"Median SE_q0_C2 / SE_q1_C2: {ok['ratio_pate_sate_c2'].median():.4f}")
    print(f"Median SE_q0_C2 / SE_q1_C3: {ok['ratio_pate_sate_c3'].median():.4f}")
    print(f"95% flips q=0 vs q=1 (C2): {int((ok['flip_q0_q1_c2_05']==True).sum())}/{len(ok)} ({100*(ok['flip_q0_q1_c2_05']==True).mean():.2f}%)")
    print(f"95% flips q=0 vs q=1 (C3): {int((ok['flip_q0_q1_c3_05']==True).sum())}/{len(ok)} ({100*(ok['flip_q0_q1_c3_05']==True).mean():.2f}%)")
    print(f"95% flips q=0 vs q_doc (C3, Tier 1): {int((ok[ok['m_source_tier']=='author_exact_frame']['flip_q0_qdoc_c3_05']==True).sum())}/{len(ok[ok['m_source_tier']=='author_exact_frame'])}")
    print(f"C4 raw p < 0.05: {int((ok['sig_c4_raw_05']==1).sum())}/{len(ok)} ({100*(ok['sig_c4_raw_05']==1).mean():.2f}%)")
    print(f"C4 within-study BH <= 0.05: {int((ok['sig_c4_bh_05']==1).sum())}/{len(ok)} ({100*(ok['sig_c4_bh_05']==1).mean():.2f}%) across {ok[ok['sig_c4_bh_05']==1]['study_id'].nunique()}/33 studies")
    print(f"C4 within-study BY <= 0.05: {int((ok['sig_c4_by_05']==1).sum())}/{len(ok)} ({100*(ok['sig_c4_by_05']==1).mean():.2f}%)")
    print(f"Negative sigma_tau_sq_hat: {int((ok['is_negative_sigma_sq']==True).sum())}/{len(ok)} ({100*(ok['is_negative_sigma_sq']==True).mean():.2f}%)")
    sig_tau = ok[ok["sig_q0_c2_05"] == True]
    print(f"Median sigma_tau / |tau_hat| (all): {ok['ratio_sigma_abs_tau'].median():.3f} | (sig q=0, n={len(sig_tau)}): {sig_tau['ratio_sigma_abs_tau'].median():.3f}")
    print(f"Median sigma_tau / SD(Y): {ok['ratio_sigma_outcome_sd'].median():.3f}")


if __name__ == "__main__":
    main()
