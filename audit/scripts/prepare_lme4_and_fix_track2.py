#!/usr/bin/env python3
"""
1. Diagnose and compute Track 2 Lin-interacted residual heterogeneity across all 31
   studies with preserved mod_* columns via pkg/clustered_errors.
2. Prepare compact pre-encoded CSV inputs + balanced 16-worker manifest for the
   parallel R lme4 random-slopes & 50:50 boundary-LRT benchmark.
"""
from __future__ import annotations

import json
import os
import re
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "pkg"))
import clustered_errors as ce

DATA_DIR = ROOT / "data"
SCRATCH_DIR = ROOT / "scratch" / "974825b0-ebee-462e-b680-ed582dc49101"
LME4_IN_DIR = SCRATCH_DIR / "lme4_inputs"
LME4_IN_DIR.mkdir(parents=True, exist_ok=True)

HEADLINE_STRATUM_FE_STUDIES = {"heinzel2026_jop", "martin2021_jeps"}
PER_ATTR_NO_TIE = {
    "jiang2026_apsr": ["attr_face_treat"],
    "driscoll2022_jop": ["attr_china", "attr_court", "attr_educ", "attr_gun", "attr_lgbt"],
}


def parse_term(term: str) -> tuple[str, str]:
    m = re.match(r"^([^\[]+)\[(.*)\]$", term)
    return (m.group(1), m.group(2)) if m else (term, "")


def build_numeric_mod_dummies(df: pd.DataFrame) -> tuple[pd.DataFrame, list[str]]:
    """
    Build clean, full-rank, numeric respondent-level moderator columns from mod_*.
    Returns (sub_df, z_col_names).
    """
    mod_cols = [c for c in df.columns if c.startswith("mod_")]
    if not mod_cols:
        return df, []

    keep_cols = []
    num_cols = []
    cat_cols = []
    for c in mod_cols:
        s = df[c]
        if float(s.isna().mean()) > 0.25:
            continue
        nu = int(s.dropna().nunique())
        if nu < 2:
            continue
        if pd.api.types.is_numeric_dtype(s) and nu > 6:
            if "const" in c.lower() or "id" in c.lower():
                continue
            num_cols.append(c)
            keep_cols.append(c)
        elif nu <= 12:
            cat_cols.append(c)
            keep_cols.append(c)

    if not keep_cols:
        return df, []

    sub = df.dropna(subset=keep_cols).copy()
    z_names: list[str] = []
    z_mats: list[np.ndarray] = []

    for c in num_cols:
        v = sub[c].astype(float).to_numpy()
        if np.std(v) > 1e-10:
            cname = f"_z_{c}"
            sub[cname] = (v - np.mean(v)) / np.std(v)
            z_names.append(cname)
            z_mats.append(sub[cname].to_numpy())

    for c in cat_cols:
        vals = sub[c].astype(str).to_numpy()
        # Drop rare categories (<2% of rows) into reference or skip
        vc = pd.Series(vals).value_counts(normalize=True)
        # Keep categories with >= 2% share; reference is most frequent category
        ref_val = str(vc.index[0])
        for lvl, share in vc.items():
            if str(lvl) == ref_val or share < 0.02:
                continue
            v = (vals == str(lvl)).astype(float)
            if np.std(v) > 1e-10:
                safe_lvl = re.sub(r"[^A-Za-z0-9]+", "_", str(lvl))[:24]
                cname = f"_z_{c}_{safe_lvl}"
                if cname in sub.columns:
                    cname = f"{cname}_{len(z_names)}"
                sub[cname] = v
                z_names.append(cname)
                z_mats.append(v)

    if not z_names:
        return sub, []

    # Prune any collinear z columns (e.g. mod_resp_dem + mod_resp_rep when binary/exhaustive)
    kept_z: list[str] = []
    cur_mat = np.ones((len(sub), 1), dtype=float)
    cur_rank = 1
    for cname in z_names:
        cand = np.column_stack([cur_mat, sub[cname].to_numpy(dtype=float)])
        r = int(np.linalg.matrix_rank(cand))
        if r > cur_rank:
            kept_z.append(cname)
            cur_mat = cand
            cur_rank = r
    return sub, kept_z


def run_track2_lin_all() -> pd.DataFrame:
    """Compute Lin-interacted residual heterogeneity for all 31 mod_* studies via pkg/."""
    raw = pd.read_parquet(SCRATCH_DIR / "pkg_audit_raw.parquet")
    reg = pd.read_csv(DATA_DIR / "registry.csv")

    updated_resid: dict[tuple[str, str, str], tuple[float, float]] = {}
    diag_logs: list[str] = []

    for _, row in reg.iterrows():
        sid = str(row["study_id"])
        df = pd.read_parquet(DATA_DIR / sid / "harmonized.parquet")
        meta = json.load(open(DATA_DIR / sid / "attributes.json", encoding="utf-8"))
        attrs = list(meta["attributes"].keys())
        refs = {a: meta["attributes"][a]["baseline"] for a in attrs}
        K = int(row["profiles_per_task"])
        is_fc = (str(row["design_subtype"]) == "conjoint_forced_choice" or str(row["outcome_type"]) == "binary_forced_choice") and (K >= 2)
        has_weights = bool(row["has_weights"])
        weight_col = "weight" if has_weights else None
        inference = "t" if int(row["n_respondents"]) <= 100 else "normal"
        no_tie_arg: Any = PER_ATTR_NO_TIE.get(sid, False)
        use_ss_fe = sid in HEADLINE_STRATUM_FE_STUDIES

        df_mod, z_cols = build_numeric_mod_dummies(df)
        if not z_cols:
            continue

        # Build blocks
        if sid == "gift2026_jeps":
            cand = ["attr_cand_genderage", "attr_cand_party", "attr_cand_race"]
            scand = [a for a in attrs if a not in cand]
            blocks = [(cand, set(cand))] + [(cand + [sa], {sa}) for sa in scand]
        elif sid == "castanhosilva2023_jeps":
            a_at = [a for a in attrs if a.startswith("attr_a")]
            bc_at = [a for a in attrs if not a.startswith("attr_a")]
            blocks = [(a_at, set(a_at))] + [(a_at + [ba], {ba}) for ba in bc_at]
        elif sid == "vecchiato2025_jeps":
            unr = [a for a in attrs if a not in {"attr_profession", "attr_education"}]
            blocks = [(unr, set(unr))]
        else:
            blocks = [(attrs, set(attrs))]

        cat_covs = ["sample_stratum"] if use_ss_fe else None
        ok_count = 0
        warn_msg = ""

        # Check why toral returned NaN previously: in forced-choice, Z main effects can be dropped/collinear if lin=True
        # Let's test joint block first, and if any NaN, try per-attribute with Z!
        for block_attrs, target_set in blocks:
            b_refs = {a: refs[a] for a in block_attrs}
            try:
                r = ce.estimate_covariate_adjusted(
                    df_mod,
                    covariates=z_cols + (cat_covs or []),
                    categorical_covariates=cat_covs,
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
                if r.warnings:
                    warn_msg = ";".join(r.warnings)
                for term, rw in r.table.iterrows():
                    a, lvl = parse_term(str(term))
                    if a in target_set and np.isfinite(rw[col_sq]):
                        updated_resid[(sid, a, lvl)] = (float(rw[col_sq]), float(rw[col_p]))
                        ok_count += 1
            except Exception as e:
                warn_msg = f"ERR:{str(e)[:120]}"

        # vecchiato2025_jeps restricted attributes
        if sid == "vecchiato2025_jeps":
            for sub_df, sub_a, strat_col, keep_lvls in [
                (df_mod[df_mod["attr_education"].isin(["College", "Ivy League"])].copy(), "attr_profession", "attr_education", None),
                (df_mod[df_mod["attr_profession"].isin(["Entrepreneur", "Farmer", "Used Car Dealer"])].copy(), "attr_education", "attr_profession", {"High School"}),
                (df_mod[df_mod["attr_education"].isin(["College", "Ivy League"])].copy(), "attr_education", "attr_profession", {"Ivy League"}),
            ]:
                try:
                    r = ce.estimate_covariate_adjusted(
                        sub_df, covariates=z_cols, lin=True,
                        attributes=[sub_a], reference_levels={sub_a: refs[sub_a]},
                        stratum=strat_col, forced_choice=True, weight=weight_col,
                        q=0.0, inference=inference, allow_incomplete_tasks=True,
                    )
                    for term, rw in r.table.iterrows():
                        a, lvl = parse_term(str(term))
                        if (keep_lvls is None or lvl in keep_lvls) and np.isfinite(rw["sigma_tau_task_sq_hat"]):
                            updated_resid[(sid, a, lvl)] = (float(rw["sigma_tau_task_sq_hat"]), float(rw["p_value_cross"]))
                            ok_count += 1
                except Exception as e:
                    warn_msg = f"vec_err:{str(e)[:80]}"

        # Fallback for any still-missing contrasts (e.g. if joint Lin interaction had leverage>=1 or rank issue):
        # Run per-attribute Lin-interacted with up to first 3 moderators
        study_rows = raw[(raw["study_id"] == sid) & (raw["est_status"] == "ok")]
        missing_attrs = sorted({
            r["attribute"] for _, r in study_rows.iterrows()
            if (sid, r["attribute"], r["level"]) not in updated_resid
        })
        if missing_attrs:
            for ma in missing_attrs:
                # Try with all z_cols on single attribute, then subset z_cols if needed
                for z_try in [z_cols, z_cols[:2], z_cols[:1]]:
                    try:
                        r = ce.estimate_covariate_adjusted(
                            df_mod, covariates=z_try, lin=True,
                            attributes=[ma], reference_levels={ma: refs[ma]},
                            forced_choice=is_fc, weight=weight_col,
                            no_tie_profiles=[ma] if (is_fc and ma in PER_ATTR_NO_TIE.get(sid, [])) else False,
                            q=0.0, inference=inference, allow_incomplete_tasks=True,
                        )
                        col_sq = "sigma_tau_task_sq_hat" if is_fc else "sigma_tau_sq_hat"
                        col_p = "p_value_cross" if is_fc else "p_value"
                        got_any = False
                        for term, rw in r.table.iterrows():
                            a, lvl = parse_term(str(term))
                            if a == ma and np.isfinite(rw[col_sq]):
                                updated_resid[(sid, a, lvl)] = (float(rw[col_sq]), float(rw[col_p]))
                                ok_count += 1
                                got_any = True
                        if got_any:
                            break
                    except Exception:
                        continue

        diag_logs.append(f"  {sid:24s} | z_cols={len(z_cols):2d} | ok_resid={ok_count:2d}/{len(study_rows):2d} | {warn_msg}")

    print("=== Track 2 Lin-interacted residual heterogeneity recovery ===")
    for l in diag_logs:
        print(l)

    # Patch raw dataframe and save back
    for idx, r in raw.iterrows():
        key = (r["study_id"], r["attribute"], r["level"])
        if key in updated_resid:
            sq_z, p_z = updated_resid[key]
            raw.at[idx, "sigma_tau_sq_resid_z"] = sq_z
            raw.at[idx, "p_val_resid_z"] = p_z
            sq = r["sigma_tau_sq_hat"]
            if np.isfinite(sq) and sq > 0 and np.isfinite(sq_z):
                raw.at[idx, "r2_het_explained_raw"] = float((sq - sq_z) / sq)
                raw.at[idx, "r2_het_explained_trunc"] = float(np.clip(1.0 - max(sq_z, 0.0) / sq, 0.0, 1.0))

    raw.to_parquet(SCRATCH_DIR / "pkg_audit_raw.parquet", index=False)
    ok = raw[raw["est_status"] == "ok"]
    mod_ok = ok[ok["has_mod_cols"] == True]
    c4_sig_mod = mod_ok[mod_ok["sig_c4_bh_05"] == 1]
    print(f"\nUpdated Track 2 summary: finite resid_z = {mod_ok['sigma_tau_sq_resid_z'].notna().sum()}/{len(mod_ok)}")
    print(f"Among C4 BH-sig contrasts with mod_* (n={len(c4_sig_mod)}):")
    print(f"  Finite R2_het_trunc: {c4_sig_mod['r2_het_explained_trunc'].notna().sum()}")
    print(f"  Median R2_het_trunc: {c4_sig_mod['r2_het_explained_trunc'].median():.4f} (IQR {c4_sig_mod['r2_het_explained_trunc'].quantile(0.25):.4f} - {c4_sig_mod['r2_het_explained_trunc'].quantile(0.75):.4f})")
    print(f"  Still residual het p<0.05 after Lin(mod_*): {(c4_sig_mod['p_val_resid_z'] < 0.05).sum()}/{c4_sig_mod['p_val_resid_z'].notna().sum()}")
    return raw


def prepare_lme4_inputs() -> None:
    """Export lightweight CSVs + balanced 16-worker manifest for parallel R lme4."""
    reg = pd.read_csv(DATA_DIR / "registry.csv")
    specs: list[dict[str, Any]] = []

    for _, row in reg.iterrows():
        sid = str(row["study_id"])
        df = pd.read_parquet(DATA_DIR / sid / "harmonized.parquet")
        meta = json.load(open(DATA_DIR / sid / "attributes.json", encoding="utf-8"))
        attrs = list(meta["attributes"].keys())
        refs = {a: str(meta["attributes"][a]["baseline"]) for a in attrs}
        levels_map = {a: [str(x) for x in meta["attributes"][a]["levels"]] for a in attrs}

        K = int(row["profiles_per_task"])
        is_fc = (str(row["design_subtype"]) == "conjoint_forced_choice" or str(row["outcome_type"]) == "binary_forced_choice") and (K >= 2)
        has_weights = bool(row["has_weights"])
        use_ss_fe = sid in HEADLINE_STRATUM_FE_STUDIES

        keep = ["respondent", "round", "task", "profile", "outcome"] + attrs
        if has_weights and "weight" in df.columns:
            keep.append("weight")
        if use_ss_fe and "sample_stratum" in df.columns:
            keep.append("sample_stratum")

        out_csv = LME4_IN_DIR / f"{sid}.csv"
        df[keep].to_csv(out_csv, index=False)

        # Estimate computational weight for load balancing across 16 workers
        work_score = int(len(df)) * int(row["n_nonbaseline_levels"])
        specs.append({
            "study_id": sid,
            "csv_path": str(out_csv),
            "is_fc": is_fc,
            "K": K,
            "has_weights": has_weights,
            "use_ss_fe": use_ss_fe,
            "attrs": attrs,
            "refs": refs,
            "levels_map": levels_map,
            "per_attr_no_tie": PER_ATTR_NO_TIE.get(sid, []),
            "work_score": work_score,
        })

    # Greedy bin-packing (LPT) across 16 workers so frederiksen2024_jop runs solo on worker 0!
    n_workers = 16
    specs_sorted = sorted(specs, key=lambda x: x["work_score"], reverse=True)
    bins: list[list[dict[str, Any]]] = [[] for _ in range(n_workers)]
    bin_loads = [0] * n_workers
    for sp in specs_sorted:
        w_idx = int(np.argmin(bin_loads))
        bins[w_idx].append(sp)
        bin_loads[w_idx] += sp["work_score"]

    manifest = {"n_workers": n_workers, "bins": bins, "bin_loads": bin_loads}
    man_path = LME4_IN_DIR / "manifest.json"
    with open(man_path, "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2)

    print(f"\nPrepared {len(specs)} study CSVs and 16-worker manifest at {man_path}")
    for i, b in enumerate(bins):
        sids = [x["study_id"] for x in b]
        print(f"  Worker {i:2d} (load={bin_loads[i]:9d}): {sids}")


if __name__ == "__main__":
    run_track2_lin_all()
    if "--track2-only" not in sys.argv:
        prepare_lme4_inputs()
