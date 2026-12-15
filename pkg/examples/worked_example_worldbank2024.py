"""Reproducible worked example on a frozen CC0 1.0 A4 dataset (`worldbank2024_apsr`).

Dataset provenance (read-only; never modified by this script):
- Study: Heinzel, Weaver & Jorgensen (2024), *American Political Science Review*
  (DOI: 10.1017/s0003055424000285; Harvard Dataverse: doi:10.7910/DVN/U090WG)
- License: CC0 1.0 Public Domain Dedication (`redistribution_permitted = True`)
- Design: Weighted 2-profile rating conjoint of World Bank Task Team Leaders
  (N = 178 respondents out of M = 4,949 target elite population => q = 0.035967;
  T = 7 paired tasks, K = 2 profiles/task, J = 14 rated profiles/respondent;
  N_obs = 2,492; 8 binary attributes; 1-10 approval outcome).

Demonstrates the pre-registered composite routes in `clustered_errors`:
1. Weighted multi-attribute factorial estimation (`estimate_factorial` with
   `weight="weight"`), reproducing Table A17 WLS AMCEs and computing PATE (q=0),
   documented elite finite-population (q=0.035967), and SATE (q=1) C2/C3 SEs
   plus linear-weighted Hajek heterogeneity estimates (C4).
2. Paired cross-task anchoring sensitivity check (`estimate_forced_choice` with
   `weight="weight"` on `(task, profile)` pairs).
3. Lin-interacted moderator decomposition (`estimate_covariate_adjusted` with
   `lin=True`) using `mod_women` and `mod_gender_expertise`.
4. Round/order sensitivity (multi-attribute weighted RFE & RT, S3b) and lag-1
   interactive carryover diagnostic (`diagnose_carryover`, S3a).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

# Allow running directly from workspace root without pip install
PKG_ROOT = Path(__file__).resolve().parent.parent
REPO_ROOT = PKG_ROOT.parent
if str(PKG_ROOT) not in sys.path:
    sys.path.insert(0, str(PKG_ROOT))

from clustered_errors import (  # noqa: E402
    diagnose_carryover,
    estimate_covariate_adjusted,
    estimate_factorial,
    estimate_forced_choice,
    estimate_round_by_treatment,
    estimate_round_fe,
)

# Published Table A17 WLS approval AMCEs (from data/worldbank2024_apsr/repro_check.md)
PUBLISHED_TABLE_A17 = {
    "attr_gender_targets[Yes]": 0.5099,
    "attr_conditionality[High]": -0.2009,
    "attr_amount[High]": 0.2226,
    "attr_env_soc_risk[Yes]": -0.4218,
    "attr_macro_risk[High]": -0.2765,
    "attr_cpia[High]": 0.3638,
    "attr_us_board[Voted against]": -1.2684,
    "attr_country_income[MIC]": -0.1160,
}

Q_DOCUMENTED = 178.0 / 4949.0  # N = 178 out of M = 4,949 World Bank TTLs


def load_worldbank2024(data_dir: Path | None = None) -> tuple[pd.DataFrame, list[str], dict[str, str]]:
    """Load the frozen CC0 1.0 worldbank2024_apsr dataset and reference levels read-only."""
    study_dir = (REPO_ROOT / "data" / "worldbank2024_apsr") if data_dir is None else Path(data_dir)
    parquet_path = study_dir / "harmonized.parquet"
    attr_path = study_dir / "attributes.json"
    if not parquet_path.exists():
        raise FileNotFoundError(f"Frozen study file not found at {parquet_path}")

    df = pd.read_parquet(parquet_path)
    with attr_path.open("r", encoding="utf-8") as fh:
        meta = json.load(fh)

    attributes = list(meta["attributes"].keys())
    reference_levels = {col: spec["baseline"] for col, spec in meta["attributes"].items()}
    return df, attributes, reference_levels


def run_worldbank2024_example() -> None:
    df, attributes, reference_levels = load_worldbank2024()
    print("=============================================================================")
    print("Worked Example: Heinzel, Weaver & Jorgensen (2024, APSR) [CC0 1.0]")
    print(f"N = {df['respondent'].nunique()} respondents, J = {df['round'].nunique()} profiles/resp "
          f"(T = {df['task'].nunique()} paired tasks x K = {df['profile'].nunique()}), "
          f"N_obs = {len(df)}, documented q = {Q_DOCUMENTED:.6f}")
    print("=============================================================================\n")

    # 1. Weighted multi-attribute factorial estimation (primary route)
    res_w = estimate_factorial(
        df,
        attributes=attributes,
        reference_levels=reference_levels,
        weight="weight",
        q=Q_DOCUMENTED,
        alpha=0.05,
        inference="normal",
    )

    tbl = res_w.table.copy()
    tbl["pub_A17"] = tbl.index.map(PUBLISHED_TABLE_A17)
    tbl["abs_diff_pub"] = (tbl["estimate"] - tbl["pub_A17"]).abs()
    tbl["se_pate"] = np.sqrt(np.maximum(res_w.variance_at(0.0), 0.0))
    tbl["se_sate_c2"] = np.sqrt(np.maximum(res_w.variance_at(1.0), 0.0))
    tbl["se_sate_sharp"] = np.sqrt(np.maximum(res_w.variance_at(1.0, sharp=True), 0.0))
    max_diff = float(tbl["abs_diff_pub"].max())

    print("1. Weighted Multi-Attribute Conjoint AMCEs, Target-Population SEs, & Heterogeneity (C2-C4)")
    print(f"   Max |estimate - published Table A17| = {max_diff:.6f} (PASS_EXACT threshold < 1e-4)\n")
    cols_main = [
        "estimate",
        "pub_A17",
        "se_pate",
        "se_q",
        "se_sate_sharp",
        "sigma_tau_hat",
        "T",
        "p_value",
    ]
    print(tbl[cols_main].to_string(float_format=lambda x: f"{x:.4f}"))
    print()

    # 2. Cross-task paired anchoring check (task-clustered vs profile-level gap)
    res_fc = estimate_forced_choice(
        df,
        respondent="respondent",
        task="task",
        profile="profile",
        attributes=attributes,
        reference_levels=reference_levels,
        outcome="outcome",
        weight="weight",
        q=Q_DOCUMENTED,
        include_diagnostic_naive=True,
    )
    anchor_cmp = pd.DataFrame(
        {
            "sigma_tau_profile": res_w.table["sigma_tau_hat"],
            "sigma_tau_cross_task": res_fc.table["sigma_tau_task_hat"],
            "p_profile": res_w.table["p_value"],
            "p_cross_task": res_fc.table["p_value_cross"],
        },
        index=res_w.table.index,
    )
    print("2. Cross-Task Paired Anchoring Check (Profile-Level vs. Cross-Task Heterogeneity)")
    print(f"   Diagnostic flags on rating outcome: {res_fc.warnings}")
    print(anchor_cmp.to_string(float_format=lambda x: f"{x:.4f}"))
    print()

    # 3. Lin moderator decomposition on respondent-level moderators (mod_women, mod_gender_expertise)
    df_mod = df.copy()
    df_mod["women_num"] = pd.to_numeric(df_mod["mod_women"], errors="coerce")
    df_mod["gender_exp_num"] = pd.to_numeric(df_mod["mod_gender_expertise"], errors="coerce")
    df_mod_complete = df_mod.dropna(subset=["women_num", "gender_exp_num"]).reset_index(drop=True)
    n_mod_resp = df_mod_complete["respondent"].nunique()

    res_base_mod = estimate_factorial(
        df_mod_complete,
        attributes=attributes,
        reference_levels=reference_levels,
        weight="weight",
        q=Q_DOCUMENTED,
    )
    res_lin = estimate_covariate_adjusted(
        df_mod_complete,
        attributes=attributes,
        reference_levels=reference_levels,
        covariates=["women_num", "gender_exp_num"],
        lin=True,
        weight="weight",
        q=Q_DOCUMENTED,
    )
    lin_attr = res_lin.table.iloc[: len(attributes)]
    sig2_unadj = res_base_mod.table["sigma_tau_sq_hat"].to_numpy()
    sig2_resid = lin_attr["sigma_tau_sq_hat"].to_numpy()
    expl_share = np.where(sig2_unadj > 0.0, 1.0 - sig2_resid / sig2_unadj, np.nan)
    mod_cmp = pd.DataFrame(
        {
            "sigma2_unadj": sig2_unadj,
            "sigma2_lin_resid": sig2_resid,
            "explained_share": expl_share,
            "T_resid": lin_attr["T"].to_numpy(),
            "p_resid": lin_attr["p_value"].to_numpy(),
        },
        index=res_base_mod.table.index,
    )
    print(f"3. Lin Moderator Decomposition (mod_women + mod_gender_expertise, N = {n_mod_resp} complete)")
    print(mod_cmp.to_string(float_format=lambda x: f"{x:.4f}"))
    print()

    # 4. Round/order sensitivity (RFE & RT, S3b) and lag-1 carryover diagnostic (S3a)
    res_rfe = estimate_round_fe(
        df,
        attributes=attributes,
        reference_levels=reference_levels,
        round="round",
        weight="weight",
        q=Q_DOCUMENTED,
    )
    res_rt = estimate_round_by_treatment(
        df,
        attributes=attributes,
        reference_levels=reference_levels,
        round="round",
        weight="weight",
        q=Q_DOCUMENTED,
    )
    res_carry_round = diagnose_carryover(
        df,
        attributes=attributes,
        reference_levels=reference_levels,
        round="round",
        weight="weight",
        drop_round1=True,
    )
    res_carry_task = diagnose_carryover(
        df,
        attributes=attributes,
        reference_levels=reference_levels,
        forced_choice=True,
        task="task",
        profile="profile",
        weight="weight",
        drop_round1=True,
    )

    sens_cmp = pd.DataFrame(
        {
            "sig_pooled": res_w.table["sigma_tau_hat"],
            "sig_rfe": res_rfe.table["sigma_tau_hat"],
            "sig_rt": res_rt.table["sigma_tau_hat"],
            "T_carry_round": res_carry_round.table["T_carry"],
            "p_carry_round": res_carry_round.table["p_value_carry"],
            "T_carry_task": res_carry_task.table["T_carry"],
            "p_carry_task": res_carry_task.table["p_value_carry"],
        },
        index=res_w.table.index,
    )
    print("4. Order-Effect Sensitivity (RFE, RT) & Lag-1 Carryover Diagnostics (Round & Task Level)")
    print(sens_cmp.to_string(float_format=lambda x: f"{x:.4f}"))


if __name__ == "__main__":
    run_worldbank2024_example()
