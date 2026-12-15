#!/usr/bin/env python3
"""Read-only Block 1 pre-submission diagnostics.

Computes strictly read-only from frozen audit/ and data/ files:
1. Untruncated DerSimonian-Laird RE & equal-study-weight heterogeneity summaries
   (full corpus, 15 exact published pooled-AMCE studies vs. 18 standardized studies,
   non-conjoint with/without Gift, unique-attribute detection rate).
2. 5-fold respondent-level cross-fitted Lin-interacted R^2_het and pooled
   all-contrasts ratio with study-cluster bootstrap 95% CIs across the 31
   studies with preserved mod_* covariates.
3. Scale-vs.-taste diagnostics (Fiebig et al.):
   (a) Within-study dispersion of sigma_tau_hat / |tau_hat| across significant-ATE
       contrasts.
   (b) Moderator-free cross-attribute covariance Cov(tau_ia, tau_ib) estimated
       from the off-diagonal cross-round score product, testing whether
       sign(tau_a * tau_b) * Corr(tau_ia, tau_ib) approaches +1 as predicted by
       pure scalar attention/scale heterogeneity.
4. Cell-family coverage breakdown for V_sharp at sigma_tau = 0 from
   sim/results/validation_grid.csv.

Writes strictly to paper/scripts/block1_diagnostics.json (never modifies frozen files).
"""
from __future__ import annotations

import json
import re
import sys
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "pkg"))
import clustered_errors as ce

DATA_DIR = ROOT / "data"
HEADLINE_STRATUM_FE_STUDIES = {"heinzel2026_jop", "martin2021_jeps"}
PER_ATTR_NO_TIE = {
    "jiang2026_apsr": ["attr_face_treat"],
    "driscoll2022_jop": ["attr_china", "attr_court", "attr_educ", "attr_gun", "attr_lgbt"],
}


def parse_term(term: str) -> tuple[str, str]:
    m = re.match(r"^([^\[]+)\[(.*)\]$", term)
    return (m.group(1), m.group(2)) if m else (term, "")


def build_numeric_mod_dummies(df: pd.DataFrame) -> tuple[pd.DataFrame, list[str]]:
    """Mirror audit/scripts/prepare_lme4_and_fix_track2.py exact mod_* encoding."""
    mod_cols = [c for c in df.columns if c.startswith("mod_")]
    if not mod_cols:
        return df, []

    keep_cols, num_cols, cat_cols = [], [], []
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

    for c in num_cols:
        v = sub[c].astype(float).to_numpy()
        if np.std(v) > 1e-10:
            cname = f"_z_{c}"
            sub[cname] = (v - np.mean(v)) / np.std(v)
            z_names.append(cname)

    for c in cat_cols:
        vals = sub[c].astype(str).to_numpy()
        vc = pd.Series(vals).value_counts(normalize=True)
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

    if not z_names:
        return sub, []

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


def dl_random_effects(est: np.ndarray, se: np.ndarray) -> dict[str, float]:
    """DerSimonian-Laird random-effects meta-analysis on untruncated estimates."""
    mask = np.isfinite(est) & np.isfinite(se) & (se > 0)
    y = est[mask]
    v = se[mask] ** 2
    w_fe = 1.0 / v
    mu_fe = float(np.sum(w_fe * y) / np.sum(w_fe))
    Q = float(np.sum(w_fe * (y - mu_fe) ** 2))
    df = len(y) - 1
    C = float(np.sum(w_fe) - np.sum(w_fe ** 2) / np.sum(w_fe))
    tau2 = max(0.0, (Q - df) / C) if (df > 0 and C > 0) else 0.0
    w_re = 1.0 / (v + tau2)
    mu_re = float(np.sum(w_re * y) / np.sum(w_re))
    se_re = float(np.sqrt(1.0 / np.sum(w_re)))
    ci_lo = mu_re - 1.96 * se_re
    ci_hi = mu_re + 1.96 * se_re
    i2 = max(0.0, (Q - df) / Q) * 100.0 if Q > 0 else 0.0
    return {
        "n": int(len(y)),
        "mu_re": mu_re,
        "se_re": se_re,
        "ci_lo": ci_lo,
        "ci_hi": ci_hi,
        "sqrt_mu_re": float(np.sqrt(max(mu_re, 0.0))),
        "sqrt_ci_lo": float(np.sqrt(max(ci_lo, 0.0))),
        "sqrt_ci_hi": float(np.sqrt(max(ci_hi, 0.0))),
        "tau_dl": float(np.sqrt(tau2)),
        "i2_pct": i2,
    }


def get_study_blocks(sid: str, attrs: list[str]) -> list[tuple[list[str], set[str]]]:
    if sid == "gift2026_jeps":
        cand = ["attr_cand_genderage", "attr_cand_party", "attr_cand_race"]
        scand = [a for a in attrs if a not in cand]
        return [(cand, set(cand))] + [(cand + [sa], {sa}) for sa in scand]
    if sid == "castanhosilva2023_jeps":
        a_at = [a for a in attrs if a.startswith("attr_a")]
        bc_at = [a for a in attrs if not a.startswith("attr_a")]
        return [(a_at, set(a_at))] + [(a_at + [ba], {ba}) for ba in bc_at]
    if sid == "vecchiato2025_jeps":
        unr = [a for a in attrs if a not in {"attr_profession", "attr_education"}]
        return [(unr, set(unr))]
    return [(attrs, set(attrs))]


def build_treatment_dummies(
    df: pd.DataFrame, block_attrs: list[str], refs: dict[str, Any]
) -> tuple[np.ndarray, list[tuple[str, str]]]:
    """Construct reference-coded treatment dummy matrix matching pkg/clustered_errors."""
    cols = []
    meta_list: list[tuple[str, str]] = []
    for a in block_attrs:
        s = df[a].astype(str)
        ref = str(refs[a])
        lvls = sorted([v for v in s.dropna().unique() if v != ref])
        for lvl in lvls:
            cols.append((s == lvl).astype(float).to_numpy())
            meta_list.append((a, lvl))
    X = np.column_stack(cols) if cols else np.zeros((len(df), 0))
    return X, meta_list


def crossfit_residual_outcome(
    df_mod: pd.DataFrame,
    block_attrs: list[str],
    refs: dict[str, Any],
    z_cols: list[str],
    *,
    is_fc: bool,
    weight_col: str | None,
    use_ss_fe: bool,
    n_folds: int = 5,
    seed: int = 20261214,
) -> np.ndarray:
    """5-fold respondent-level cross-fitted Lin-interacted outcome adjustment.

    For each fold f, fits Y ~ 1 + X + Z_tilde + X:Z_tilde (+ sample_stratum FE if used)
    via WLS/OLS strictly on training folds (-f), using training-fold means for Z_tilde
    (and task-differenced Y, X when is_fc=True so forced-choice pairing is respected).
    Then subtracts out-of-fold moderator-by-treatment interaction predictions
    sum_m X_m * (Z_tilde' delta_m^(-f)) (and main Z_tilde' gamma^(-f) in K=1) from
    held-out fold f outcomes.
    """
    resp = df_mod["respondent"].to_numpy()
    uniq_resp = np.unique(resp)
    rng = np.random.default_rng(seed)
    perm = rng.permutation(len(uniq_resp))
    fold_of_resp = {}
    for idx, r_id in enumerate(uniq_resp[perm]):
        fold_of_resp[r_id] = idx % n_folds
    row_folds = np.array([fold_of_resp[r] for r in resp], dtype=int)

    y = df_mod["outcome"].astype(float).to_numpy()
    X, _ = build_treatment_dummies(df_mod, block_attrs, refs)
    Z_raw = df_mod[z_cols].astype(float).to_numpy()
    w = (
        df_mod[weight_col].astype(float).to_numpy()
        if weight_col is not None and weight_col in df_mod.columns
        else np.ones(len(df_mod), dtype=float)
    )
    w = np.where(np.isfinite(w) & (w > 0), w, 1.0)

    # Optional stratum FE dummies (for K=1 only; in forced choice task differencing cancels respondent-constant FEs)
    if use_ss_fe and (not is_fc) and ("sample_stratum" in df_mod.columns):
        ss_d = pd.get_dummies(df_mod["sample_stratum"].astype(str), drop_first=True, dtype=float).to_numpy()
    else:
        ss_d = np.zeros((len(df_mod), 0), dtype=float)

    p_x = X.shape[1]
    p_z = Z_raw.shape[1]
    y_cf = y.copy()

    if is_fc:
        # Compute task-level within-task centered Y and X for fitting delta^(-f) cleanly
        task_keys = pd.MultiIndex.from_arrays(
            [df_mod["respondent"].to_numpy(), df_mod["task"].to_numpy()]
        )
        t_codes, _ = pd.factorize(task_keys, sort=False)
        n_t = int(t_codes.max()) + 1
        t_cnt = np.bincount(t_codes, minlength=n_t).astype(float)
        y_tmean = np.bincount(t_codes, weights=y, minlength=n_t) / np.maximum(t_cnt, 1.0)
        y_dm = y - y_tmean[t_codes]
        X_dm = np.empty_like(X)
        for m in range(p_x):
            xm_mean = np.bincount(t_codes, weights=X[:, m], minlength=n_t) / np.maximum(t_cnt, 1.0)
            X_dm[:, m] = X[:, m] - xm_mean[t_codes]
    else:
        y_dm = y
        X_dm = X

    for f in range(n_folds):
        tr = row_folds != f
        te = row_folds == f
        # Center Z using training fold mean
        z_mean = np.average(Z_raw[tr], axis=0, weights=w[tr])
        Z_tr = Z_raw[tr] - z_mean
        Z_te = Z_raw[te] - z_mean

        # Build interaction block X * Z (shape n x (p_x * p_z))
        XZ_tr = (X_dm[tr, :, None] * Z_tr[:, None, :]).reshape(int(tr.sum()), p_x * p_z)
        XZ_te = (X[te, :, None] * Z_te[:, None, :]).reshape(int(te.sum()), p_x * p_z)

        if is_fc:
            # Within-task demeaned regression: y_dm ~ X_dm + (X_dm * Z_tr)
            # (Intercept and respondent-constant Z cancel identically within task)
            D_tr = np.hstack([X_dm[tr], XZ_tr])
            sw = np.sqrt(w[tr])
            beta, *_ = np.linalg.lstsq(D_tr * sw[:, None], y_dm[tr] * sw, rcond=1e-10)
            delta = beta[p_x:]
            # Subtract out-of-fold interaction effect from held-out raw outcome
            y_cf[te] = y[te] - XZ_te @ delta
        else:
            # Standard K=1 Lin regression: y ~ 1 + X + Z + X:Z (+ stratum FE)
            D_tr = np.hstack([np.ones((int(tr.sum()), 1)), X[tr], Z_tr, XZ_tr, ss_d[tr]])
            sw = np.sqrt(w[tr])
            beta, *_ = np.linalg.lstsq(D_tr * sw[:, None], y[tr] * sw, rcond=1e-10)
            gamma = beta[1 + p_x : 1 + p_x + p_z]
            delta = beta[1 + p_x + p_z : 1 + p_x + p_z + p_x * p_z]
            y_cf[te] = y[te] - Z_te @ gamma - XZ_te @ delta

    return y_cf


def run_crossfit_r2(res_ok: pd.DataFrame, reg: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Run 5-fold respondent-level cross-fitted Lin R^2_het across all 31 mod_* studies."""
    cf_records: dict[tuple[str, str, str], dict[str, float]] = {}

    for _, row in reg.iterrows():
        sid = str(row["study_id"])
        df = pd.read_parquet(DATA_DIR / sid / "harmonized.parquet")
        meta = json.load(open(DATA_DIR / sid / "attributes.json", encoding="utf-8"))
        attrs = list(meta["attributes"].keys())
        refs = {a: meta["attributes"][a]["baseline"] for a in attrs}
        K = int(row["profiles_per_task"])
        is_fc = (
            str(row["design_subtype"]) == "conjoint_forced_choice"
            or str(row["outcome_type"]) == "binary_forced_choice"
        ) and (K >= 2)
        has_weights = bool(row["has_weights"])
        weight_col = "weight" if has_weights else None
        inference = "t" if int(row["n_respondents"]) <= 100 else "normal"
        no_tie_arg: Any = PER_ATTR_NO_TIE.get(sid, False)
        use_ss_fe = sid in HEADLINE_STRATUM_FE_STUDIES

        df_mod, z_cols = build_numeric_mod_dummies(df)
        if not z_cols:
            continue

        blocks = get_study_blocks(sid, attrs)
        cat_covs = ["sample_stratum"] if use_ss_fe else None

        for block_attrs, target_set in blocks:
            b_refs = {a: refs[a] for a in block_attrs}
            y_cf = crossfit_residual_outcome(
                df_mod,
                block_attrs,
                b_refs,
                z_cols,
                is_fc=is_fc,
                weight_col=weight_col,
                use_ss_fe=use_ss_fe,
            )
            df_eval = df_mod.copy()
            df_eval["outcome"] = y_cf

            # Compute unadjusted baseline on exact same complete-moderator df_mod sample too
            # (and compare against primary sigma_tau_sq_hat as well)
            try:
                if use_ss_fe:
                    r_cf = ce.estimate_covariate_adjusted(
                        df_eval,
                        covariates=cat_covs,
                        categorical_covariates=cat_covs,
                        lin=False,
                        attributes=block_attrs,
                        reference_levels=b_refs,
                        forced_choice=is_fc,
                        weight=weight_col,
                        no_tie_profiles=no_tie_arg if is_fc else False,
                        q=0.0,
                        inference=inference,
                        allow_incomplete_tasks=True,
                    )
                    r_base = ce.estimate_covariate_adjusted(
                        df_mod,
                        covariates=cat_covs,
                        categorical_covariates=cat_covs,
                        lin=False,
                        attributes=block_attrs,
                        reference_levels=b_refs,
                        forced_choice=is_fc,
                        weight=weight_col,
                        no_tie_profiles=no_tie_arg if is_fc else False,
                        q=0.0,
                        inference=inference,
                        allow_incomplete_tasks=True,
                    )
                elif is_fc:
                    r_cf = ce.estimate_forced_choice(
                        df_eval,
                        attributes=block_attrs,
                        reference_levels=b_refs,
                        weight=weight_col,
                        no_tie_profiles=no_tie_arg,
                        q=0.0,
                        inference=inference,
                        allow_incomplete_tasks=True,
                    )
                    r_base = ce.estimate_forced_choice(
                        df_mod,
                        attributes=block_attrs,
                        reference_levels=b_refs,
                        weight=weight_col,
                        no_tie_profiles=no_tie_arg,
                        q=0.0,
                        inference=inference,
                        allow_incomplete_tasks=True,
                    )
                else:
                    r_cf = ce.estimate_factorial(
                        df_eval,
                        attributes=block_attrs,
                        reference_levels=b_refs,
                        weight=weight_col,
                        q=0.0,
                        inference=inference,
                    )
                    r_base = ce.estimate_factorial(
                        df_mod,
                        attributes=block_attrs,
                        reference_levels=b_refs,
                        weight=weight_col,
                        q=0.0,
                        inference=inference,
                    )
                col_sq = "sigma_tau_task_sq_hat" if is_fc else "sigma_tau_sq_hat"
                col_p = "p_value_cross" if is_fc else "p_value"
                for term, rw in r_cf.table.iterrows():
                    a, lvl = parse_term(str(term))
                    if a in target_set and np.isfinite(rw[col_sq]):
                        base_sq = float(r_base.table.loc[term, col_sq])
                        cf_records[(sid, a, lvl)] = {
                            "sigma_sq_cf": float(rw[col_sq]),
                            "p_cf": float(rw[col_p]),
                            "sigma_sq_modbase": base_sq,
                            "k_mod": len(z_cols),
                        }
            except Exception as e:
                print(f"  [WARN] CF failed on {sid} {block_attrs}: {e}")

        # vecchiato2025_jeps restricted attributes (mirroring prepare_lme4_and_fix_track2.py)
        if sid == "vecchiato2025_jeps":
            for sub_df, sub_a, strat_col, keep_lvls in [
                (
                    df_mod[df_mod["attr_education"].isin(["College", "Ivy League"])].copy(),
                    "attr_profession",
                    "attr_education",
                    None,
                ),
                (
                    df_mod[
                        ~df_mod["attr_profession"].isin(["Doctor", "Lawyer", "Teacher"])
                    ].copy(),
                    "attr_education",
                    "attr_profession",
                    {"High School"},
                ),
                (
                    df_mod[df_mod["attr_education"].isin(["College", "Ivy League"])].copy(),
                    "attr_education",
                    "attr_profession",
                    {"Ivy League"},
                ),
            ]:
                if len(sub_df) == 0:
                    continue
                b_refs = {sub_a: refs[sub_a]}
                y_cf = crossfit_residual_outcome(
                    sub_df,
                    [sub_a],
                    b_refs,
                    z_cols,
                    is_fc=True,
                    weight_col=weight_col,
                    use_ss_fe=False,
                )
                sub_eval = sub_df.copy()
                sub_eval["outcome"] = y_cf
                try:
                    r_cf = ce.estimate_forced_choice(
                        sub_eval,
                        attributes=[sub_a],
                        reference_levels=b_refs,
                        weight=weight_col,
                        q=0.0,
                        inference=inference,
                        allow_incomplete_tasks=True,
                    )
                    r_base = ce.estimate_forced_choice(
                        sub_df,
                        attributes=[sub_a],
                        reference_levels=b_refs,
                        weight=weight_col,
                        q=0.0,
                        inference=inference,
                        allow_incomplete_tasks=True,
                    )
                    for term, rw in r_cf.table.iterrows():
                        a, lvl = parse_term(str(term))
                        if (keep_lvls is None or lvl in keep_lvls) and np.isfinite(
                            rw["sigma_tau_task_sq_hat"]
                        ):
                            cf_records[(sid, a, lvl)] = {
                                "sigma_sq_cf": float(rw["sigma_tau_task_sq_hat"]),
                                "p_cf": float(rw["p_value_cross"]),
                                "sigma_sq_modbase": float(
                                    r_base.table.loc[term, "sigma_tau_task_sq_hat"]
                                ),
                                "k_mod": len(z_cols),
                            }
                except Exception as e:
                    print(f"  [WARN] CF failed on vecchiato {sub_a}: {e}")

    # Merge onto res_ok
    df_cf = res_ok.copy()
    df_cf["sigma_sq_cf"] = [
        cf_records.get((r.study_id, r.attribute, str(r.level)), {}).get("sigma_sq_cf", np.nan)
        for r in df_cf.itertuples()
    ]
    df_cf["p_cf"] = [
        cf_records.get((r.study_id, r.attribute, str(r.level)), {}).get("p_cf", np.nan)
        for r in df_cf.itertuples()
    ]
    df_cf["sigma_sq_modbase"] = [
        cf_records.get((r.study_id, r.attribute, str(r.level)), {}).get("sigma_sq_modbase", np.nan)
        for r in df_cf.itertuples()
    ]
    df_cf["k_mod"] = [
        cf_records.get((r.study_id, r.attribute, str(r.level)), {}).get("k_mod", np.nan)
        for r in df_cf.itertuples()
    ]

    # Compute raw & truncated CF R^2 using exact same denominator (modbase on identical non-missing sample, and primary)
    df_cf["r2_cf_raw_modbase"] = 1.0 - df_cf["sigma_sq_cf"] / df_cf["sigma_sq_modbase"]
    df_cf["r2_cf_trunc_modbase"] = np.clip(df_cf["r2_cf_raw_modbase"], 0.0, 1.0)
    df_cf["r2_cf_raw_prim"] = 1.0 - df_cf["sigma_sq_cf"] / df_cf["sigma_tau_sq_hat"]
    df_cf["r2_cf_trunc_prim"] = np.clip(df_cf["r2_cf_raw_prim"], 0.0, 1.0)

    # Study-cluster bootstrap 95% CI for pooled standardized all-contrasts R^2
    def study_boot_pooled_r2(sub: pd.DataFrame, num_col: str, den_col: str, n_boot: int = 5000) -> dict[str, float]:
        s = sub[sub[num_col].notna() & sub[den_col].notna()].copy()
        s["num_std"] = s[num_col] / (s["outcome_sd"] ** 2)
        s["den_std"] = s[den_col] / (s["outcome_sd"] ** 2)
        pt = float(1.0 - s["num_std"].sum() / s["den_std"].sum())
        st_agg = s.groupby("study_id")[["num_std", "den_std"]].sum()
        nums = st_agg["num_std"].to_numpy()
        dens = st_agg["den_std"].to_numpy()
        n_st = len(nums)
        rng = np.random.default_rng(20261214)
        idx = rng.integers(0, n_st, size=(n_boot, n_st))
        b_num = nums[idx].sum(axis=1)
        b_den = dens[idx].sum(axis=1)
        b_r2 = 1.0 - b_num / b_den
        return {
            "n_contrasts": int(len(s)),
            "n_studies": int(n_st),
            "pooled_r2": pt,
            "ci_lo": float(np.percentile(b_r2, 2.5)),
            "ci_hi": float(np.percentile(b_r2, 97.5)),
            "se_boot": float(np.std(b_r2, ddof=1)),
        }

    # Residual BH-FDR significance after cross-fitting (within-study BH on p_cf)
    df_cf["q_bh_cf"] = np.nan
    for sid, g in df_cf[df_cf["p_cf"].notna()].groupby("study_id"):
        pvals = g["p_cf"].to_numpy()
        m = len(pvals)
        order = np.argsort(pvals)
        ranks = np.arange(1, m + 1)
        q_ord = np.minimum.accumulate((pvals[order] * m / ranks)[::-1])[::-1]
        q_ord = np.clip(q_ord, 0.0, 1.0)
        q_back = np.empty(m)
        q_back[order] = q_ord
        df_cf.loc[g.index, "q_bh_cf"] = q_back

    sig_mask = df_cf["sig_c4_bh_05"].fillna(False).astype(bool)
    cf_sig = df_cf[sig_mask & df_cf["sigma_sq_cf"].notna()]
    cf_all = df_cf[df_cf["sigma_sq_cf"].notna()]

    out = {
        "n_cf_all": int(len(cf_all)),
        "n_cf_studies": int(cf_all["study_id"].nunique()),
        "n_cf_bh_sig": int(len(cf_sig)),
        # Median among BH-sig contrasts (primary denom & modbase denom)
        "cf_r2_med_raw_modbase_pct": float(cf_sig["r2_cf_raw_modbase"].median() * 100.0),
        "cf_r2_med_trunc_modbase_pct": float(cf_sig["r2_cf_trunc_modbase"].median() * 100.0),
        "cf_r2_q25_trunc_modbase_pct": float(cf_sig["r2_cf_trunc_modbase"].quantile(0.25) * 100.0),
        "cf_r2_q75_trunc_modbase_pct": float(cf_sig["r2_cf_trunc_modbase"].quantile(0.75) * 100.0),
        "cf_r2_med_raw_prim_pct": float(cf_sig["r2_cf_raw_prim"].median() * 100.0),
        "cf_r2_med_trunc_prim_pct": float(cf_sig["r2_cf_trunc_prim"].median() * 100.0),
        "cf_neg_count_sig": int((cf_sig["r2_cf_raw_modbase"] < 0).sum()),
        "cf_resid_sig_n": int((cf_sig["q_bh_cf"] <= 0.05).sum()),
        "cf_resid_sig_pct": float((cf_sig["q_bh_cf"] <= 0.05).mean() * 100.0),
        # Pooled all-contrasts ratios with study-cluster bootstrap 95% CIs
        "insample_pooled_all": study_boot_pooled_r2(df_cf, "sigma_tau_sq_resid_z", "sigma_tau_sq_hat"),
        "cf_pooled_all_modbase": study_boot_pooled_r2(df_cf, "sigma_sq_cf", "sigma_sq_modbase"),
        "cf_pooled_all_prim": study_boot_pooled_r2(df_cf, "sigma_sq_cf", "sigma_tau_sq_hat"),
        "insample_pooled_sig": study_boot_pooled_r2(df_cf[sig_mask], "sigma_tau_sq_resid_z", "sigma_tau_sq_hat"),
        "cf_pooled_sig_modbase": study_boot_pooled_r2(df_cf[sig_mask], "sigma_sq_cf", "sigma_sq_modbase"),
    }
    return df_cf, out


def run_scale_vs_taste(res_ok: pd.DataFrame, reg: pd.DataFrame) -> dict[str, Any]:
    """Two complementary tests of pure scalar attention/scale heterogeneity (Fiebig et al.).

    Test A: Within-study variation of sigma_tau_hat / |tau_hat| across significant-ATE
            contrasts (pure scale heterogeneity predicts a constant ratio within study).
    Test B: Moderator-free cross-attribute covariance Cov(tau_ia, tau_ib) estimated
            directly from the off-diagonal cross-round influence-function product:
              Cov_hat(tau_ia, tau_ib) = [sum_i (Psi_{i,a} Psi_{i,b} - sum_t psi_{it,a} psi_{it,b})]
                                        / sum_i T_i (T_i - 1)
            Pure scale heterogeneity (tau_ia = lambda_i * tau_a) predicts
              sign(tau_a * tau_b) * Corr(tau_ia, tau_ib) = +1.0
            for every distinct attribute pair (a, b) with nonzero ATEs and heterogeneity.
    """
    # --- Test A: Within-study max/min ratio of sigma_tau / |tau| ---
    sig_ate = res_ok[
        res_ok["sig_q0_c2_05"].fillna(False).astype(bool)
        & (res_ok["sigma_tau_hat"] > 0)
        & (res_ok["tau_hat"].abs() > 1e-6)
    ].copy()
    sig_ate["cv"] = sig_ate["sigma_tau_hat"] / sig_ate["tau_hat"].abs()
    study_ratios = []
    for sid, g in sig_ate.groupby("study_id"):
        if len(g) >= 3:
            study_ratios.append(
                {
                    "study_id": sid,
                    "n_contrasts": int(len(g)),
                    "min_cv": float(g["cv"].min()),
                    "max_cv": float(g["cv"].max()),
                    "ratio_max_min": float(g["cv"].max() / g["cv"].min()),
                }
            )
    sr_df = pd.DataFrame(study_ratios)

    # --- Test B: Off-diagonal cross-round cross-attribute covariance ---
    pair_rows = []
    for _, row in reg.iterrows():
        sid = str(row["study_id"])
        sub_res = res_ok[res_ok["study_id"] == sid]
        if sub_res["attribute"].nunique() < 2:
            continue
        df = pd.read_parquet(DATA_DIR / sid / "harmonized.parquet")
        meta = json.load(open(DATA_DIR / sid / "attributes.json", encoding="utf-8"))
        attrs = list(meta["attributes"].keys())
        refs = {a: meta["attributes"][a]["baseline"] for a in attrs}
        K = int(row["profiles_per_task"])
        is_fc = (
            str(row["design_subtype"]) == "conjoint_forced_choice"
            or str(row["outcome_type"]) == "binary_forced_choice"
        ) and (K >= 2)
        has_weights = bool(row["has_weights"])
        w = (
            df["weight"].astype(float).to_numpy()
            if has_weights and "weight" in df.columns
            else np.ones(len(df), dtype=float)
        )
        w = np.where(np.isfinite(w) & (w > 0), w, 1.0)

        # Use main full-rank attribute block (unrestricted attributes for vecchiato, main block for castanhosilva/gift)
        if sid == "vecchiato2025_jeps":
            use_attrs = [a for a in attrs if a not in {"attr_profession", "attr_education"}]
        elif sid == "castanhosilva2023_jeps":
            use_attrs = [a for a in attrs if a.startswith("attr_a")]
        elif sid == "gift2026_jeps":
            use_attrs = ["attr_cand_genderage", "attr_cand_party", "attr_cand_race"]
        elif sid in {"jiang2026_apsr", "driscoll2022_jop"}:
            # Drop task-constant attributes
            use_attrs = [a for a in attrs if a in set(sub_res["attribute"])]
        else:
            use_attrs = attrs

        if len(use_attrs) < 2:
            continue

        y = df["outcome"].astype(float).to_numpy()
        X, meta_list = build_treatment_dummies(df, use_attrs, refs)
        if X.shape[1] < 2:
            continue

        # Aggregate to independent-unit level: task level (K>=2) or round level (K=1)
        resp_codes, _ = pd.factorize(df["respondent"].to_numpy(), sort=False)
        N = int(resp_codes.max()) + 1

        if is_fc:
            # Within-task demeaned OLS (exact cross-task influence score per task)
            t_keys = pd.MultiIndex.from_arrays(
                [df["respondent"].to_numpy(), df["task"].to_numpy()]
            )
            t_codes, _ = pd.factorize(t_keys, sort=False)
            n_t = int(t_codes.max()) + 1
            t_cnt = np.bincount(t_codes, minlength=n_t).astype(float)
            y_dm = y - (np.bincount(t_codes, weights=y, minlength=n_t) / np.maximum(t_cnt, 1.0))[t_codes]
            X_dm = np.empty_like(X)
            for m in range(X.shape[1]):
                X_dm[:, m] = X[:, m] - (
                    np.bincount(t_codes, weights=X[:, m], minlength=n_t) / np.maximum(t_cnt, 1.0)
                )[t_codes]
            # Fit WLS on demeaned data
            sw = np.sqrt(w)
            XtWX = (X_dm * w[:, None]).T @ X_dm
            if np.linalg.cond(XtWX) > 1e10:
                continue
            XtWX_inv = np.linalg.inv(XtWX)
            beta = XtWX_inv @ ((X_dm * w[:, None]).T @ y_dm)
            resid = y_dm - X_dm @ beta
            # Row-level score contribution: n_obs * (XtWX)^-1 * (w_r * x_dm_r * resid_r)
            # Summed to task level -> task score psi_{it} has E[psi_{it} | i] = tau_{i} - tau
            # Scale factor: for task-level average, M_t = (1/n_t) sum_t (sum_{k in t} w x_dm x_dm^T)
            M_inv = n_t * XtWX_inv
            row_scores = (X_dm * (w * resid)[:, None]) @ M_inv.T  # shape (n_obs, p)
            # Aggregate row_scores to task level
            u_scores = np.zeros((n_t, X.shape[1]), dtype=float)
            np.add.at(u_scores, t_codes, row_scores)
            # Map each task to its respondent
            u_resp = np.empty(n_t, dtype=int)
            u_resp[t_codes] = resp_codes
        else:
            # Standard K=1 round-level OLS: Y ~ 1 + X
            D = np.column_stack([np.ones(len(df)), X])
            DtWD = (D * w[:, None]).T @ D
            if np.linalg.cond(DtWD) > 1e10:
                continue
            DtWD_inv = np.linalg.inv(DtWD)
            beta_full = DtWD_inv @ ((D * w[:, None]).T @ y)
            beta = beta_full[1:]
            resid = y - D @ beta_full
            n_u = len(df)
            M_inv = n_u * DtWD_inv[1:, :]
            u_scores = (D * (w * resid)[:, None]) @ M_inv.T  # shape (n_u, p)
            u_resp = resp_codes

        # Compute cross-round covariance matrix across all p contrasts:
        # C_mat[a, b] = [sum_i (Psi_{i,a} Psi_{i,b} - sum_u psi_{iu,a} psi_{iu,b})] / sum_i T_i (T_i - 1)
        p = X.shape[1]
        T_i = np.bincount(u_resp, minlength=N).astype(float)
        denom = float(np.sum(T_i * (T_i - 1.0)))
        if denom <= 0:
            continue
        Psi_i = np.zeros((N, p), dtype=float)
        np.add.at(Psi_i, u_resp, u_scores)
        S_clust = Psi_i.T @ Psi_i
        S_unit = u_scores.T @ u_scores
        cov_mat = (S_clust - S_unit) / denom
        diag_var = np.diag(cov_mat)

        # Lookup which contrasts are BH-sig for heterogeneity and have significant ATE
        res_lookup = {
            (r.attribute, str(r.level)): (
                bool(r.sig_c4_bh_05) if pd.notna(r.sig_c4_bh_05) else False,
                bool(r.sig_q0_c2_05) if pd.notna(r.sig_q0_c2_05) else False,
                float(r.tau_hat),
                float(r.sigma_tau_sq_hat),
            )
            for r in sub_res.itertuples()
        }

        for a_idx in range(p):
            attr_a, lvl_a = meta_list[a_idx]
            info_a = res_lookup.get((attr_a, lvl_a))
            if info_a is None:
                continue
            for b_idx in range(a_idx + 1, p):
                attr_b, lvl_b = meta_list[b_idx]
                if attr_a == attr_b:
                    continue  # strictly distinct attributes!
                info_b = res_lookup.get((attr_b, lvl_b))
                if info_b is None:
                    continue
                both_het_sig = info_a[0] and info_b[0]
                both_ate_sig = info_a[1] and info_b[1]
                va, vb = float(diag_var[a_idx]), float(diag_var[b_idx])
                cab = float(cov_mat[a_idx, b_idx])
                ta, tb = float(beta[a_idx]), float(beta[b_idx])
                if va > 0 and vb > 0:
                    corr = cab / np.sqrt(va * vb)
                    sgn = 1.0 if (ta * tb >= 0) else -1.0
                    aligned_corr = sgn * corr
                    aligned_cov = sgn * cab
                else:
                    corr, aligned_corr, aligned_cov = np.nan, np.nan, np.nan
                pair_rows.append(
                    {
                        "study_id": sid,
                        "attr_a": attr_a,
                        "lvl_a": lvl_a,
                        "attr_b": attr_b,
                        "lvl_b": lvl_b,
                        "both_het_sig": both_het_sig,
                        "both_ate_sig": both_ate_sig,
                        "tau_a": ta,
                        "tau_b": tb,
                        "tau_prod": ta * tb,
                        "var_a": va,
                        "var_b": vb,
                        "cov_ab": cab,
                        "corr_ab": corr,
                        "aligned_corr": aligned_corr,
                        "aligned_cov": aligned_cov,
                    }
                )

    pf = pd.DataFrame(pair_rows)
    # Focus on pairs where both contrasts have BH-significant heterogeneity AND significant ATE
    pf_both = pf[pf["both_het_sig"] & pf["both_ate_sig"] & pf["aligned_corr"].notna()].copy()
    pf_het = pf[pf["both_het_sig"] & pf["aligned_corr"].notna()].copy()
    # Clip extreme noisy correlations only for reporting sensitivity; also report raw median/IQR!
    return {
        "within_study_cv": {
            "n_studies_ge3": int(len(sr_df)),
            "median_max_min_ratio": float(sr_df["ratio_max_min"].median()),
            "q25_max_min_ratio": float(sr_df["ratio_max_min"].quantile(0.25)),
            "q75_max_min_ratio": float(sr_df["ratio_max_min"].quantile(0.75)),
            "min_max_min_ratio": float(sr_df["ratio_max_min"].min()),
            "max_max_min_ratio": float(sr_df["ratio_max_min"].max()),
        },
        "cross_attr_cov": {
            "n_total_distinct_pairs": int(len(pf)),
            "n_studies_total": int(pf["study_id"].nunique()) if len(pf) else 0,
            "n_pairs_both_het_sig": int(len(pf_het)),
            "n_studies_both_het_sig": int(pf_het["study_id"].nunique()) if len(pf_het) else 0,
            "n_pairs_both_het_and_ate_sig": int(len(pf_both)),
            "n_studies_both_het_and_ate_sig": int(pf_both["study_id"].nunique()) if len(pf_both) else 0,
            "median_aligned_corr_het_ate": float(pf_both["aligned_corr"].median()) if len(pf_both) else np.nan,
            "q25_aligned_corr_het_ate": float(pf_both["aligned_corr"].quantile(0.25)) if len(pf_both) else np.nan,
            "q75_aligned_corr_het_ate": float(pf_both["aligned_corr"].quantile(0.75)) if len(pf_both) else np.nan,
            "share_aligned_pos_het_ate_pct": float((pf_both["aligned_corr"] > 0).mean() * 100.0) if len(pf_both) else np.nan,
            "share_aligned_ge05_het_ate_pct": float((pf_both["aligned_corr"] >= 0.5).mean() * 100.0) if len(pf_both) else np.nan,
            "share_aligned_ge08_het_ate_pct": float((pf_both["aligned_corr"] >= 0.8).mean() * 100.0) if len(pf_both) else np.nan,
            "median_abs_corr_het_ate": float(pf_both["corr_ab"].abs().median()) if len(pf_both) else np.nan,
            # Also study-equal-weight median of aligned_corr
            "study_median_aligned_corr": float(pf_both.groupby("study_id")["aligned_corr"].median().median()) if len(pf_both) else np.nan,
            # Overall OLS R^2 of cov_ab on tau_a * tau_b across all distinct-attribute pairs (scale model predicts cov_ab = v_lambda * tau_a * tau_b)
            "within_study_r2_cov_on_tauprod_median": float(
                np.median([
                    np.corrcoef(g["tau_prod"], g["cov_ab"])[0, 1] ** 2
                    for _, g in pf.groupby("study_id")
                    if len(g) >= 5 and np.std(g["tau_prod"]) > 0 and np.std(g["cov_ab"]) > 0
                ])
            ),
        },
    }


def main() -> None:
    res = pd.read_csv(ROOT / "audit" / "results.csv")
    reg = pd.read_csv(DATA_DIR / "registry.csv")
    ok = res[res["est_status"] == "ok"].copy()
    ok["sig_c4_bh_05"] = ok["sig_c4_bh_05"].fillna(False).astype(bool)
    ok["flip_q0_q1_c3_05"] = ok["flip_q0_q1_c3_05"].fillna(False).astype(bool)
    ok["flip_q0_q1_c2_05"] = ok["flip_q0_q1_c2_05"].fillna(False).astype(bool)
    ok["exact_tol"] = ok["tau_hat_repro_diff"].notna() & (ok["tau_hat_repro_diff"].abs() <= 5e-5)
    st_all_exact = ok.groupby("study_id")["exact_tol"].all()
    pooled15_ids = set(st_all_exact[st_all_exact].index)
    ok["in_pooled15"] = ok["study_id"].isin(pooled15_ids)

    # 1. Untruncated meta-summaries & specification-parity split
    def stratum_stats(g: pd.DataFrame) -> dict[str, Any]:
        std_s2 = (g["sigma_tau_sq_hat"] / (g["outcome_sd"] ** 2)).to_numpy()
        std_se = (g["se_sigma_tau_sq"] / (g["outcome_sd"] ** 2)).to_numpy()
        dl = dl_random_effects(std_s2, std_se)
        st_means = (g["sigma_tau_sq_hat"] / (g["outcome_sd"] ** 2)).groupby(g["study_id"]).mean()
        n_c = len(g)
        n_s = int(g["study_id"].nunique())
        flips_c3 = int(g["flip_q0_q1_c3_05"].sum())
        c4_bh = int(g["sig_c4_bh_05"].sum())
        c4_st = int(g.groupby("study_id")["sig_c4_bh_05"].any().sum())
        # Median cluster ratio, PATE/SATE, median sigma/SD(Y)
        r_cr0 = float(g["ratio_cr0_base"].median()) if "ratio_cr0_base" in g.columns else float((g["se_cr0"] / g["se_base"]).median())
        r_ps = float((g["se_q0_c2"] / g["se_q1_c3"]).median()) if "se_q0_c2" in g.columns else float(g["ratio_pate_sate_c3"].median())
        med_sd = float(g["ratio_sigma_outcome_sd"].median())
        return {
            "n_studies": n_s,
            "n_contrasts": n_c,
            "flips_c3_n": flips_c3,
            "flips_c3_pct": round(100.0 * flips_c3 / n_c, 2),
            "c4_bh_n": c4_bh,
            "c4_bh_pct": round(100.0 * c4_bh / n_c, 2),
            "c4_bh_studies": c4_st,
            "med_r_cr0_base": round(r_cr0, 4),
            "med_pate_sate_c3": round(r_ps, 4),
            "med_sig_sd_y": round(med_sd, 3),
            "dl_re": dl,
            "study_eq_mean_s2": float(st_means.mean()),
            "study_eq_sqrt_mean": float(np.sqrt(max(st_means.mean(), 0.0))),
            "study_eq_med_s2": float(st_means.median()),
            "study_eq_sqrt_med": float(np.sqrt(max(st_means.median(), 0.0))),
        }

    # Check exact column names for ratio_cr0_base / ratio_pate_sate_c3
    print("Ratio cols:", [c for c in ok.columns if "ratio" in c or "se_" in c][:20])

    # Unique (study_id, attribute) pairs
    ua = ok.groupby(["study_id", "attribute"])["sig_c4_bh_05"].any()
    nonconj = ok[ok["design_family"] != "conjoint"]
    nonconj_no_gift = nonconj[nonconj["study_id"] != "gift2026_jeps"]
    gift = nonconj[nonconj["study_id"] == "gift2026_jeps"]
    fred = ok[ok["study_id"] == "frederiksen2024_jop"]

    meta_summary = {
        "all": stratum_stats(ok),
        "exact15": stratum_stats(ok[ok["in_pooled15"]]),
        "std18": stratum_stats(ok[~ok["in_pooled15"]]),
        "unique_attr_total": int(len(ua)),
        "unique_attr_sig": int(ua.sum()),
        "unique_attr_sig_pct": round(100.0 * float(ua.mean()), 1),
        "gift_c4_bh_n": int(gift["sig_c4_bh_05"].sum()),
        "gift_contrasts_n": int(len(gift)),
        "nonconj_no_gift_c4_bh_n": int(nonconj_no_gift["sig_c4_bh_05"].sum()),
        "nonconj_no_gift_contrasts_n": int(len(nonconj_no_gift)),
        "nonconj_no_gift_c4_bh_pct": round(100.0 * float(nonconj_no_gift["sig_c4_bh_05"].mean()), 1),
        "frederiksen_c4_bh_n": int(fred["sig_c4_bh_05"].sum()),
        "frederiksen_contrasts_n": int(len(fred)),
        "exact_individual_1e4_n": int((ok["tau_hat_repro_diff"].notna() & (ok["tau_hat_repro_diff"].abs() <= 1e-4)).sum()),
        "exact_individual_5e5_n": int(ok["exact_tol"].sum()),
    }

    # 2. Cross-fitted Lin R^2_het
    print("\nRunning 5-fold respondent-level cross-fitted Lin R^2_het across 31 studies...")
    df_cf, cf_summary = run_crossfit_r2(ok, reg)

    # Also compute exact15 vs std18 CF pooled R^2
    sig_m = df_cf["sig_c4_bh_05"].fillna(False).astype(bool)
    for tag, mask in [("exact15", df_cf["in_pooled15"]), ("std18", ~df_cf["in_pooled15"])]:
        s_all = df_cf[mask & df_cf["sigma_sq_cf"].notna()]
        s_sig = df_cf[mask & sig_m & df_cf["sigma_sq_cf"].notna()]
        num_cf = (s_all["sigma_sq_cf"] / s_all["outcome_sd"] ** 2).sum()
        den_cf = (s_all["sigma_sq_modbase"] / s_all["outcome_sd"] ** 2).sum()
        cf_summary[f"{tag}_cf_pooled_all_pct"] = round(100.0 * float(1.0 - num_cf / den_cf), 2)
        cf_summary[f"{tag}_cf_med_trunc_sig_pct"] = round(100.0 * float(s_sig["r2_cf_trunc_modbase"].median()), 2)
        cf_summary[f"{tag}_cf_med_raw_sig_pct"] = round(100.0 * float(s_sig["r2_cf_raw_modbase"].median()), 2)
        # In-sample
        s_in = df_cf[mask & df_cf["sigma_tau_sq_resid_z"].notna()]
        s_insig = df_cf[mask & sig_m & df_cf["r2_het_explained_trunc"].notna()]
        num_in = (s_in["sigma_tau_sq_resid_z"] / s_in["outcome_sd"] ** 2).sum()
        den_in = (s_in["sigma_tau_sq_hat"] / s_in["outcome_sd"] ** 2).sum()
        cf_summary[f"{tag}_insample_pooled_all_pct"] = round(100.0 * float(1.0 - num_in / den_in), 2)
        cf_summary[f"{tag}_insample_med_sig_pct"] = round(100.0 * float(s_insig["r2_het_explained_trunc"].median()), 2)

    # 3. Scale vs. taste diagnostics
    print("Running scale-vs.-taste cross-attribute covariance diagnostics...")
    svt = run_scale_vs_taste(ok, reg)

    # 4. V_sharp constant-effect (sigma_tau = 0) cell-family breakdown from sim/results/validation_grid.csv
    vg = pd.read_csv(ROOT / "sim" / "results" / "validation_grid.csv")
    vg0 = vg[(vg["sigma_tau"] == 0) & (vg["q"] == 1.0)]
    vsharp_null = {}
    for J_val, g in vg0.groupby("J"):
        vsharp_null[f"J{int(J_val)}"] = {
            "n_cells": int(len(g)),
            "mean_cov_c3": round(float(g["cov_c3"].mean()), 4),
            "min_cov_c3": round(float(g["cov_c3"].min()), 4),
            "mean_cov_lin": round(float(g["cov_lin"].mean()), 4),
            "min_cov_lin": round(float(g["cov_lin"].min()), 4),
            "mean_cov_hc2": round(float(g["cov_hc2"].mean()), 4),
            "c3_misses": int((g["cov_c3"] < 0.9408).sum()),
            "lin_misses": int((g["cov_lin"] < 0.9408).sum()),
        }
    vsharp_misses_by_sig = (
        vg[vg["cov_c3"] < 0.9408].groupby(["sigma_tau", "N", "J"]).size().reset_index(name="n_miss").to_dict("records")
    )

    out = {
        "meta_summary": meta_summary,
        "crossfit_r2": cf_summary,
        "scale_vs_taste": svt,
        "vsharp_null_q1": vsharp_null,
        "vsharp_all_misses": vsharp_misses_by_sig,
    }
    out_path = ROOT / "paper" / "scripts" / "block1_diagnostics.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print("\n=== BLOCK 1 DIAGNOSTICS COMPLETE ===")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
