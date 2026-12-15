"""Unit and integration tests for pre-registered composite routes (P2-MAJOR-1).

Covers:
1. Weighted factorial & stratum-conditional factorial (exact parity with §2.6
   estimate_weighted, scale invariance, empirical vs explicit stratum shares,
   covariates + strata + survey weights).
2. Weighted, IPW, stratum-conditional, and no-tie forced-choice conjoints
   (linear-weighted Hajek sigma_tau_task^2, scale invariance, m_l/(m_l - 1)
   amce/profile_diff scaling + scale_no_tie_profile_diff helper, naive diagnostic
   columns, and allow_incomplete_tasks).
3. Multi-attribute & forced-choice additive/Lin covariates (numeric and
   categorical moderators, residual heterogeneity reduction).
4. Multi-attribute & forced-choice RFE / RT (S3b: exact parity with scalar §2.3,
   drift removal, task_order, weights, unbalanced panels).
5. Multi-attribute & forced-choice lag-1 diagnose_carryover (S3a: exact parity
   with scalar §3, unbalanced panels, weights, task_order, carryover detection).
6. Read-only integration check on frozen CC0 1.0 worldbank2024_apsr dataset.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from clustered_errors import (
    FactorialResult,
    ForcedChoiceResult,
    MultiAttributeCarryoverResult,
    MultiAttributeRoundEffectsResult,
    diagnose_carryover,
    estimate_covariate_adjusted,
    estimate_factorial,
    estimate_forced_choice,
    estimate_round_by_treatment,
    estimate_round_fe,
    estimate_stratum_conditional,
    estimate_weighted,
    scale_no_tie_profile_diff,
)


def _make_weighted_two_arm_df(seed: int = 101, N: int = 80, J: int = 5) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    w_i = rng.uniform(0.4, 3.5, size=N)
    pi_i = rng.uniform(0.05, 0.45, size=N)
    alpha_i = rng.normal(0.0, 1.0, size=N)
    tau_i = rng.normal(0.5, 0.6, size=N)
    D = rng.binomial(1, 0.5, size=(N, J)).astype(float)
    Y = alpha_i[:, None] + tau_i[:, None] * D + rng.normal(0.0, 0.7, size=(N, J))
    return pd.DataFrame(
        {
            "respondent": np.repeat(np.arange(N), J),
            "round": np.tile(np.arange(1, J + 1), N),
            "treatment": D.ravel(),
            "outcome": Y.ravel(),
            "weight": np.repeat(w_i, J),
            "pi": np.repeat(pi_i, J),
        }
    )


def _make_forced_choice_df(
    seed: int = 202,
    N: int = 160,
    T: int = 5,
    K: int = 2,
    *,
    no_tie_a1: bool = False,
    het_sd: float = 0.6,
    with_weights: bool = True,
    with_moderator: bool = False,
    with_carryover: float = 0.0,
) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    w_i = rng.uniform(0.5, 3.0, size=N) if with_weights else np.ones(N)
    pi_i = rng.uniform(0.02, 0.30, size=N)
    mod_cat = rng.choice(["GroupA", "GroupB", "GroupC"], size=N)
    mod_num = rng.normal(0.0, 1.0, size=N)

    a1_levels = ["L0", "L1", "L2", "L3"]  # m_1 = 4
    a2_levels = ["B0", "B1"]  # m_2 = 2

    rows = []
    for i in range(N):
        mod_shift = 0.7 * mod_num[i] + (0.6 if mod_cat[i] == "GroupB" else 0.0) if with_moderator else 0.0
        b_a1_1 = 0.4 + mod_shift + rng.normal(0.0, het_sd)
        b_a1_2 = -0.3 + rng.normal(0.0, 0.25 * het_sd)
        b_a1_3 = 0.2 + rng.normal(0.0, 0.5 * het_sd)
        b_a2_1 = 0.35 + rng.normal(0.0, het_sd)
        prev_choice_b1 = 0.0
        for t in range(1, T + 1):
            if no_tie_a1 and K == 2:
                a1 = rng.choice(a1_levels, size=2, replace=False)
            else:
                a1 = rng.choice(a1_levels, size=K, replace=True)
            a2 = rng.choice(a2_levels, size=K, replace=True)
            u = (
                b_a1_1 * (a1 == "L1")
                + b_a1_2 * (a1 == "L2")
                + b_a1_3 * (a1 == "L3")
                + b_a2_1 * (a2 == "B1")
                + with_carryover * prev_choice_b1 * (a2 == "B1")
                + rng.normal(0.0, 0.5, size=K)
            )
            chosen = int(np.argmax(u))
            if K == 2 and a2[0] != a2[1]:
                prev_choice_b1 = 1.0 if a2[chosen] == "B1" else -1.0
            else:
                prev_choice_b1 = 0.0
            for p in range(K):
                rows.append(
                    (
                        i,
                        t,
                        t,
                        p + 1,
                        a1[p],
                        a2[p],
                        1.0 if p == chosen else 0.0,
                        w_i[i],
                        pi_i[i],
                        mod_cat[i],
                        mod_num[i],
                    )
                )
    return pd.DataFrame(
        rows,
        columns=[
            "respondent",
            "task",
            "task_order",
            "profile",
            "a1",
            "a2",
            "outcome",
            "weight",
            "pi",
            "mod_group",
            "mod_score",
        ],
    )


# ---------------------------------------------------------------------------
# 1. Weighted & stratum-conditional factorial routes
# ---------------------------------------------------------------------------


def test_weighted_factorial_exact_parity_with_estimate_weighted_and_scale_invariance() -> None:
    df = _make_weighted_two_arm_df(seed=301, N=70, J=5)

    # Scalar q parity
    w_res = estimate_weighted(df, weight="weight", q=0.2, inference="normal")
    f_res = estimate_factorial(
        df,
        attributes=["treatment"],
        pre_encoded=True,
        weight="weight",
        q=0.2,
        inference="normal",
    )
    assert f_res.respondent_weighted is True
    row = f_res.table.loc["treatment"]
    assert row["estimate"] == pytest.approx(w_res.tau_hat_w, rel=1e-12, abs=1e-12)
    assert row["V_hc0"] == pytest.approx(w_res.V_hc0_w, rel=1e-12, abs=1e-12)
    assert row["V_hc2"] == pytest.approx(w_res.V_hc2_w, rel=1e-12, abs=1e-12)
    assert row["V_cr0"] == pytest.approx(w_res.V_cr0_w, rel=1e-12, abs=1e-12)
    assert row["C"] == pytest.approx(w_res.C_w, rel=1e-12, abs=1e-12)
    assert row["V_q"] == pytest.approx(w_res.V_w_pi, rel=1e-12, abs=1e-12)
    assert row["V_sharp_q"] == pytest.approx(w_res.V_sharp_w_pi, rel=1e-12, abs=1e-12)
    assert row["sigma_tau_sq_hat"] == pytest.approx(w_res.sigma_tau_sq_w, rel=1e-12, abs=1e-12)
    assert row["T"] == pytest.approx(w_res.T_w, rel=1e-12, abs=1e-12)
    assert row["p_value"] == pytest.approx(w_res.p_value_w, rel=1e-12, abs=1e-12)

    # Heterogeneous respondent inclusion_prob parity
    w_pi = estimate_weighted(df, weight="weight", inclusion_prob="pi", inference="t")
    f_pi = estimate_factorial(
        df,
        attributes=["treatment"],
        pre_encoded=True,
        weight="weight",
        inclusion_prob="pi",
        inference="t",
    )
    row_pi = f_pi.table.loc["treatment"]
    assert row_pi["V_q"] == pytest.approx(w_pi.V_w_pi, rel=1e-12, abs=1e-12)
    assert row_pi["V_sharp_q"] == pytest.approx(w_pi.V_sharp_w_pi, rel=1e-12, abs=1e-12)
    assert row_pi["sigma_tau_sq_hat"] == pytest.approx(w_pi.sigma_tau_sq_w, rel=1e-12, abs=1e-12)
    assert row_pi["p_value"] == pytest.approx(w_pi.p_value_w, rel=1e-12, abs=1e-12)

    # Scale invariance under weight * 13.7 and profile_ipw * 4.2
    df_scaled = df.copy()
    df_scaled["weight"] = df_scaled["weight"] * 13.7
    df_scaled["ipw"] = 4.2
    f_scaled = estimate_factorial(
        df_scaled,
        attributes=["treatment"],
        pre_encoded=True,
        weight="weight",
        profile_ipw="ipw",
        q=0.2,
        inference="normal",
    )
    for col in ["estimate", "V_hc2", "C", "V_q", "V_sharp_q", "sigma_tau_sq_hat", "T", "p_value"]:
        assert f_scaled.table.loc["treatment", col] == pytest.approx(row[col], rel=1e-11, abs=1e-12)


def test_factorial_stratum_conditional_auto_weights_survey_weights_and_covariates() -> None:
    rng = np.random.default_rng(302)
    N, J = 120, 6
    w_i = rng.uniform(0.5, 2.5, size=N)
    z_i = rng.normal(0.0, 1.0, size=N)
    rows = []
    for i in range(N):
        b1 = 0.5 + 0.4 * z_i[i] + rng.normal(0.0, 0.4)
        b2 = -0.3 + rng.normal(0.0, 0.3)
        for j in range(1, J + 1):
            s = rng.choice(["S1", "S2", "PROHIB"], p=[0.45, 0.45, 0.10])
            x1 = rng.choice(["A", "B"])
            x2 = rng.choice(["Lo", "Hi"]) if s != "PROHIB" else "Lo"
            y = b1 * (x1 == "B") + b2 * (x2 == "Hi") + (0.6 if s == "S2" else 0.0) + rng.normal(0.0, 0.5)
            rows.append((i, j, s, x1, x2, y, w_i[i], z_i[i]))
    df = pd.DataFrame(rows, columns=["respondent", "round", "stratum", "x1", "x2", "outcome", "weight", "z"])

    # Empirical shares automatic vs explicit on non-prohibited strata
    df_allowed = df[df["stratum"] != "PROHIB"].reset_index(drop=True)
    shares = df_allowed["stratum"].value_counts(normalize=True).to_dict()
    r_auto = estimate_factorial(
        df_allowed,
        attributes=["x1", "x2"],
        stratum="stratum",
        stratum_weights=None,
        q=0.1,
    )
    r_expl = estimate_stratum_conditional(
        df_allowed,
        attributes=["x1", "x2"],
        stratum="stratum",
        stratum_weights=shares,
        q=0.1,
    )
    assert r_auto.stratum_conditional is True
    for col in ["estimate", "V_hc2", "C", "V_q", "V_sharp_q", "sigma_tau_sq_hat", "T"]:
        np.testing.assert_allclose(r_auto.table[col].to_numpy(), r_expl.table[col].to_numpy(), rtol=1e-12, atol=1e-12)

    # Combined stratum_weights (dropping PROHIB) + respondent survey weights + scale invariance
    r_w = estimate_factorial(
        df,
        attributes=["x1", "x2"],
        stratum="stratum",
        stratum_weights={"S1": 0.5, "S2": 0.5},
        weight="weight",
        q=0.15,
    )
    df_w2 = df.copy()
    df_w2["weight"] = df_w2["weight"] * 7.5
    r_w2 = estimate_factorial(
        df_w2,
        attributes=["x1", "x2"],
        stratum="stratum",
        stratum_weights={"S1": 0.5, "S2": 0.5},
        weight="weight",
        q=0.15,
    )
    assert r_w.respondent_weighted is True
    for col in ["estimate", "V_hc2", "C", "V_q", "V_sharp_q", "sigma_tau_sq_hat", "T"]:
        np.testing.assert_allclose(r_w.table[col].to_numpy(), r_w2.table[col].to_numpy(), rtol=1e-11, atol=1e-12)

    # Stratum + Lin covariates via estimate_covariate_adjusted
    r_lin = estimate_covariate_adjusted(
        df,
        attributes=["x1", "x2"],
        covariates=["z"],
        lin=True,
        stratum="stratum",
        stratum_weights={"S1": 0.5, "S2": 0.5},
        weight="weight",
    )
    assert isinstance(r_lin, FactorialResult)
    assert r_lin.stratum_conditional is True
    assert r_lin.respondent_weighted is True
    assert r_lin.table.loc["x1[B]", "sigma_tau_sq_hat"] < r_w.table.loc["x1[B]", "sigma_tau_sq_hat"]


# ---------------------------------------------------------------------------
# 2. Forced-choice composite routes: weights, IPW, strata, no_tie, incomplete
# ---------------------------------------------------------------------------


def test_forced_choice_weights_ipw_and_strata_scale_invariance() -> None:
    df = _make_forced_choice_df(seed=401, N=120, T=5, K=2, het_sd=0.6, with_weights=True)
    df["ipw"] = np.where(df["a1"] == "L0", 1.25, 0.90)
    df["stratum"] = np.where(df["a1"].isin(["L0", "L1"]), "Low", "High")

    # Constant weight == unweighted
    df_const = df.copy()
    df_const["w_const"] = 5.0
    r_unw = estimate_forced_choice(df, attributes=["a1", "a2"], q=0.2)
    r_cw = estimate_forced_choice(df_const, attributes=["a1", "a2"], weight="w_const", q=0.2)
    assert r_cw.respondent_weighted is True
    for col in ["estimate", "V_task", "C_cross", "V_fc_q", "V_fc_sharp_q", "sigma_tau_task_sq_hat", "T_cross"]:
        np.testing.assert_allclose(r_cw.table[col].to_numpy(), r_unw.table[col].to_numpy(), rtol=1e-12, atol=1e-12)

    # Scale invariance for weight + profile_ipw + heterogeneous inclusion_prob
    r_wipw = estimate_forced_choice(
        df,
        attributes=["a1", "a2"],
        weight="weight",
        profile_ipw="ipw",
        inclusion_prob="pi",
        include_diagnostic_naive=True,
    )
    df_sc = df.copy()
    df_sc["weight"] = df_sc["weight"] * 9.3
    df_sc["ipw"] = df_sc["ipw"] * 2.7
    r_wipw2 = estimate_forced_choice(
        df_sc,
        attributes=["a1", "a2"],
        weight="weight",
        profile_ipw="ipw",
        inclusion_prob="pi",
        include_diagnostic_naive=True,
    )
    assert r_wipw.weighted_ipw is True
    assert r_wipw.respondent_weighted is True
    for col in [
        "estimate",
        "V_task",
        "C_cross",
        "V_fc_q",
        "V_fc_sharp_q",
        "sigma_tau_task_sq_hat",
        "T_cross",
        "C_naive_diagnostic",
        "V_hc2_naive",
        "sigma_tau_sq_naive",
        "p_val_naive",
    ]:
        np.testing.assert_allclose(r_wipw.table[col].to_numpy(), r_wipw2.table[col].to_numpy(), rtol=1e-11, atol=1e-12)

    # Stratum-conditional forced choice (unweighted & survey-weighted)
    r_strat = estimate_forced_choice(
        df,
        attributes=["a2"],
        stratum="stratum",
        stratum_weights=None,
        weight="weight",
        q=0.1,
    )
    r_strat_sc = estimate_forced_choice(
        df_sc,
        attributes=["a2"],
        stratum="stratum",
        stratum_weights=None,
        weight="weight",
        q=0.1,
    )
    assert r_strat.stratum_conditional is True
    for col in ["estimate", "V_task", "C_cross", "V_fc_q", "V_fc_sharp_q", "sigma_tau_task_sq_hat", "T_cross"]:
        np.testing.assert_allclose(r_strat.table[col].to_numpy(), r_strat_sc.table[col].to_numpy(), rtol=1e-11, atol=1e-12)


def test_forced_choice_no_tie_profiles_scaling_and_helper() -> None:
    df = _make_forced_choice_df(seed=402, N=300, T=6, K=2, no_tie_a1=True, het_sd=0.5, with_weights=False)

    # Auto-detect zero-tie attribute a1 (m=4 => 4/3) while a2 has ties (=> 1.0)
    r_amce = estimate_forced_choice(
        df,
        attributes=["a1", "a2"],
        reference_levels={"a1": "L0", "a2": "B0"},
        no_tie_profiles=True,
        no_tie_target="amce",
    )
    r_pdiff = estimate_forced_choice(
        df,
        attributes=["a1", "a2"],
        reference_levels={"a1": "L0", "a2": "B0"},
        no_tie_profiles=True,
        no_tie_target="profile_diff",
    )
    assert r_amce.no_tie_scale_factors["a1[L1]"] == pytest.approx(4.0 / 3.0)
    assert r_amce.no_tie_scale_factors["a2[B1]"] == pytest.approx(1.0)

    # Exact ratio between amce and profile_diff modes; T_cross & p_value_cross invariant
    f_a1 = 4.0 / 3.0
    assert r_amce.table.loc["a1[L1]", "estimate_profile_diff"] == pytest.approx(
        r_amce.table.loc["a1[L1]", "estimate"] / f_a1, rel=1e-12
    )
    assert r_pdiff.table.loc["a1[L1]", "estimate"] == pytest.approx(
        r_amce.table.loc["a1[L1]", "estimate"] / f_a1, rel=1e-12
    )
    assert r_pdiff.table.loc["a1[L1]", "sigma_tau_task_sq_hat"] == pytest.approx(
        r_amce.table.loc["a1[L1]", "sigma_tau_task_sq_hat"] / (f_a1**2), rel=1e-12
    )
    assert r_pdiff.table.loc["a1[L1]", "T_cross"] == pytest.approx(
        r_amce.table.loc["a1[L1]", "T_cross"], rel=1e-12
    )
    assert r_pdiff.table.loc["a1[L1]", "p_value_cross"] == pytest.approx(
        r_amce.table.loc["a1[L1]", "p_value_cross"], rel=1e-12
    )
    # Explicit mapping mode
    r_map = estimate_forced_choice(
        df,
        attributes=["a1", "a2"],
        reference_levels={"a1": "L0", "a2": "B0"},
        no_tie_profiles={"a1": 4},
        no_tie_target="amce",
    )
    assert r_map.no_tie_scale_factors["a1[L1]"] == pytest.approx(4.0 / 3.0)

    # Standalone helper
    assert scale_no_tie_profile_diff(0.15, 4) == pytest.approx(0.20)
    assert scale_no_tie_profile_diff(0.09, 4, is_variance=True) == pytest.approx(0.16)
    with pytest.raises(ValueError, match="integer >= 2"):
        scale_no_tie_profile_diff(0.1, 1)


def test_forced_choice_allow_incomplete_tasks_guardrail() -> None:
    df = _make_forced_choice_df(seed=403, N=60, T=4, K=2, with_weights=False)
    # Drop 1 profile from 1 task (mirroring odd n_obs studies like teele2018_apsr)
    df_inc = df.iloc[1:].reset_index(drop=True)

    with pytest.raises(ValueError, match="constant number K >= 2"):
        estimate_forced_choice(df_inc, attributes=["a1", "a2"])

    res = estimate_forced_choice(df_inc, attributes=["a1", "a2"], allow_incomplete_tasks=True)
    assert "incomplete_tasks_present" in res.warnings
    assert np.all(np.isfinite(res.table["estimate"].to_numpy()))
    assert np.all(np.isfinite(res.table["se_fc_q"].to_numpy()))


# ---------------------------------------------------------------------------
# 3. Multi-attribute & forced-choice covariates (additive & Lin, categorical)
# ---------------------------------------------------------------------------


def test_forced_choice_and_factorial_lin_categorical_moderators() -> None:
    df = _make_forced_choice_df(
        seed=501, N=260, T=6, K=2, het_sd=0.15, with_weights=True, with_moderator=True
    )

    r_unadj = estimate_forced_choice(df, attributes=["a1", "a2"], weight="weight")
    r_add = estimate_covariate_adjusted(
        df,
        attributes=["a1", "a2"],
        covariates=["mod_group", "mod_score"],
        categorical_covariates=["mod_group"],
        lin=False,
        forced_choice=True,
        weight="weight",
    )
    r_lin = estimate_covariate_adjusted(
        df,
        attributes=["a1", "a2"],
        covariates=["mod_group", "mod_score"],
        categorical_covariates=["mod_group"],
        lin=True,
        forced_choice=True,
        weight="weight",
    )
    assert isinstance(r_add, ForcedChoiceResult)
    assert isinstance(r_lin, ForcedChoiceResult)
    # Lin interaction with informative moderators reduces residual heterogeneity on a1[L1]
    assert r_lin.table.loc["a1[L1]", "sigma_tau_task_sq_hat"] < r_unadj.table.loc[
        "a1[L1]", "sigma_tau_task_sq_hat"
    ]
    # Non-constant covariate within respondent rejected when lin=True
    df_bad = df.copy()
    df_bad["varying"] = df_bad["task"].astype(float)
    with pytest.raises(ValueError, match="constant across rounds/tasks"):
        estimate_forced_choice(df_bad, attributes=["a1", "a2"], covariates=["varying"], lin=True)


# ---------------------------------------------------------------------------
# 4. Multi-attribute & forced-choice RFE and RT (S3b)
# ---------------------------------------------------------------------------


def test_multi_attribute_rfe_rt_exact_parity_with_scalar_and_forced_choice() -> None:
    df = _make_weighted_two_arm_df(seed=601, N=90, J=5)

    # Exact parity with scalar Section 2.3 RFE & RT
    s_rfe = estimate_round_fe(df, q=0.25)
    m_rfe = estimate_round_fe(df, attributes=["treatment"], pre_encoded=True, q=0.25)
    assert isinstance(m_rfe, MultiAttributeRoundEffectsResult)
    row_rfe = m_rfe.table.loc["treatment"]
    assert row_rfe["estimate"] == pytest.approx(s_rfe.tau_hat, rel=1e-12, abs=1e-12)
    assert row_rfe["V_hc2"] == pytest.approx(s_rfe.V_hc2, rel=1e-12, abs=1e-12)
    assert row_rfe["C"] == pytest.approx(s_rfe.C, rel=1e-12, abs=1e-12)
    assert row_rfe["V_q"] == pytest.approx(s_rfe.V_q, rel=1e-12, abs=1e-12)
    assert row_rfe["V_sharp_q"] == pytest.approx(s_rfe.V_sharp_q, rel=1e-12, abs=1e-12)
    assert row_rfe["sigma_tau_sq_hat"] == pytest.approx(s_rfe.sigma_tau_sq_hat, rel=1e-12, abs=1e-12)
    assert row_rfe["T"] == pytest.approx(s_rfe.T, rel=1e-12, abs=1e-12)
    assert row_rfe["p_value"] == pytest.approx(s_rfe.p_value, rel=1e-12, abs=1e-12)

    s_rt = estimate_round_by_treatment(df, q=0.25)
    m_rt = estimate_round_by_treatment(df, attributes=["treatment"], pre_encoded=True, q=0.25)
    assert isinstance(m_rt, MultiAttributeRoundEffectsResult)
    row_rt = m_rt.table.loc["treatment"]
    assert row_rt["estimate"] == pytest.approx(s_rt.tau_hat, rel=1e-12, abs=1e-12)
    assert row_rt["V_hc2"] == pytest.approx(s_rt.V_hc2, rel=1e-12, abs=1e-12)
    assert row_rt["C"] == pytest.approx(s_rt.C, rel=1e-12, abs=1e-12)
    assert row_rt["V_q"] == pytest.approx(s_rt.V_q, rel=1e-12, abs=1e-12)
    assert row_rt["V_sharp_q"] == pytest.approx(s_rt.V_sharp_q, rel=1e-12, abs=1e-12)
    assert row_rt["sigma_tau_sq_hat"] == pytest.approx(s_rt.sigma_tau_sq_hat, rel=1e-12, abs=1e-12)
    assert row_rt["T"] == pytest.approx(s_rt.T, rel=1e-12, abs=1e-12)
    assert row_rt["p_value"] == pytest.approx(s_rt.p_value, rel=1e-12, abs=1e-12)

    # RT removes common round-varying treatment drift in multi-attribute factorial
    df_drift = df.copy()
    drift = 3.0 * (df_drift["round"] - 3.0)
    df_drift["outcome"] = df_drift["outcome"] + 5.0 * df_drift["round"] + drift * df_drift["treatment"]
    m_rt_drift = estimate_round_by_treatment(df_drift, attributes=["treatment"], pre_encoded=True, q=0.25)
    assert m_rt_drift.table.loc["treatment", "sigma_tau_sq_hat"] == pytest.approx(
        row_rt["sigma_tau_sq_hat"], rel=1e-11, abs=1e-11
    )

    # Forced-choice multi-attribute RFE and RT (weighted & unbalanced)
    df_fc = _make_forced_choice_df(seed=602, N=140, T=5, K=2, het_sd=0.5, with_weights=True)
    fc_rfe = estimate_round_fe(
        df_fc,
        attributes=["a1", "a2"],
        forced_choice=True,
        task_order="task_order",
        weight="weight",
        q=0.1,
    )
    fc_rt = estimate_round_by_treatment(
        df_fc,
        attributes=["a1", "a2"],
        forced_choice=True,
        task_order="task_order",
        weight="weight",
        q=0.1,
    )
    assert fc_rfe.forced_choice is True and fc_rfe.method == "rfe"
    assert fc_rt.forced_choice is True and fc_rt.method == "rt"
    assert fc_rt.round_beta_hats is not None and len(fc_rt.round_beta_hats) == 5
    assert np.all(np.isfinite(fc_rfe.table["sigma_tau_task_sq_hat"].to_numpy()))
    assert np.all(np.isfinite(fc_rt.table["sigma_tau_task_sq_hat"].to_numpy()))

    # Unbalanced forced-choice RFE/RT (drop final task for first 10 respondents)
    df_fc_unb = df_fc[~((df_fc["respondent"] < 10) & (df_fc["task"] == 5))].reset_index(drop=True)
    with pytest.raises(ValueError, match="balanced panel"):
        estimate_round_by_treatment(df_fc_unb, attributes=["a1", "a2"], forced_choice=True)
    fc_rt_unb = estimate_round_by_treatment(
        df_fc_unb,
        attributes=["a1", "a2"],
        forced_choice=True,
        weight="weight",
        allow_unbalanced=True,
    )
    assert np.all(np.isfinite(fc_rt_unb.table["estimate"].to_numpy()))


# ---------------------------------------------------------------------------
# 5. Multi-attribute & forced-choice lag-1 carryover (S3a)
# ---------------------------------------------------------------------------


def test_multi_attribute_and_forced_choice_carryover_parity_and_detection() -> None:
    df = _make_weighted_two_arm_df(seed=701, N=100, J=6)

    # Exact parity with scalar Section 3 diagnose_carryover
    s_car = diagnose_carryover(df, drop_round1=True)
    m_car = diagnose_carryover(df, attributes=["treatment"], pre_encoded=True, drop_round1=True)
    assert isinstance(m_car, MultiAttributeCarryoverResult)
    row = m_car.table.loc["treatment"]
    assert row["sigma_tau_sq_adj"] == pytest.approx(s_car.sigma_tau_sq_adj, rel=1e-12, abs=1e-12)
    assert row["sigma_tau_sq_nonadj"] == pytest.approx(s_car.sigma_tau_sq_nonadj, rel=1e-12, abs=1e-12)
    assert row["delta_lag_mean"] == pytest.approx(s_car.delta_lag_mean, rel=1e-12, abs=1e-12)
    assert row["delta_lag_sd"] == pytest.approx(s_car.delta_lag_sd, rel=1e-12, abs=1e-12)
    assert row["T_carry"] == pytest.approx(s_car.T_carry, rel=1e-12, abs=1e-12)
    assert row["p_value_carry"] == pytest.approx(s_car.p_value_carry, rel=1e-12, abs=1e-12)

    # Survey weight scale invariance + unbalanced panel support
    df_unb = df[~((df["respondent"] < 12) & (df["round"] == 6))].reset_index(drop=True)
    c_w1 = diagnose_carryover(
        df_unb, attributes=["treatment"], pre_encoded=True, weight="weight", allow_unbalanced=True
    )
    df_unb2 = df_unb.copy()
    df_unb2["weight"] = df_unb2["weight"] * 11.4
    c_w2 = diagnose_carryover(
        df_unb2, attributes=["treatment"], pre_encoded=True, weight="weight", allow_unbalanced=True
    )
    for col in ["sigma_tau_sq_adj", "sigma_tau_sq_nonadj", "delta_lag_mean", "delta_lag_sd", "T_carry"]:
        assert c_w1.table.loc["treatment", col] == pytest.approx(
            c_w2.table.loc["treatment", col], rel=1e-11, abs=1e-12
        )

    # Forced-choice lag-1 interactive carryover detection
    df_fc_null = _make_forced_choice_df(seed=702, N=300, T=6, K=2, het_sd=0.3, with_carryover=0.0)
    res_null = diagnose_carryover(
        df_fc_null,
        attributes=["a1", "a2"],
        forced_choice=True,
        task_order="task_order",
        drop_round1=True,
    )
    assert np.all(np.isfinite(res_null.table["T_carry"].to_numpy()))

    df_fc_carry = _make_forced_choice_df(seed=703, N=350, T=6, K=2, het_sd=0.0, with_carryover=2.0)
    res_carry = diagnose_carryover(
        df_fc_carry,
        attributes=["a1", "a2"],
        forced_choice=True,
        task_order="task_order",
        drop_round1=True,
    )
    assert res_carry.table.loc["a2[B1]", "p_value_carry"] < 0.01
    assert bool(res_carry.table.loc["a2[B1]", "reject_no_carryover"]) is True


# ---------------------------------------------------------------------------
# 6. Read-only CC0 1.0 worldbank2024_apsr integration test
# ---------------------------------------------------------------------------


def test_worldbank2024_cc0_readonly_integration() -> None:
    study_dir = Path(__file__).resolve().parent.parent.parent / "data" / "worldbank2024_apsr"
    parquet_path = study_dir / "harmonized.parquet"
    attr_path = study_dir / "attributes.json"
    if not parquet_path.exists():
        pytest.skip("Frozen worldbank2024_apsr dataset not present in standalone package layout.")

    df = pd.read_parquet(parquet_path)
    with attr_path.open("r", encoding="utf-8") as fh:
        meta = json.load(fh)
    attributes = list(meta["attributes"].keys())
    refs = {k: v["baseline"] for k, v in meta["attributes"].items()}
    q_doc = 178.0 / 4949.0

    published = {
        "attr_gender_targets[Yes]": 0.5099,
        "attr_conditionality[High]": -0.2009,
        "attr_amount[High]": 0.2226,
        "attr_env_soc_risk[Yes]": -0.4218,
        "attr_macro_risk[High]": -0.2765,
        "attr_cpia[High]": 0.3638,
        "attr_us_board[Voted against]": -1.2684,
        "attr_country_income[MIC]": -0.1160,
    }

    res = estimate_factorial(df, attributes=attributes, reference_levels=refs, weight="weight", q=q_doc)
    assert res.N == 178
    assert res.n_S == 2492
    for term, pub_val in published.items():
        assert abs(float(res.table.loc[term, "estimate"]) - pub_val) < 1e-4

    # Cross-task anchoring, RFE, RT, and lag-1 carryover all execute cleanly
    res_fc = estimate_forced_choice(df, attributes=attributes, reference_levels=refs, weight="weight", q=q_doc)
    assert "non_unit_task_outcome_sum" in res_fc.warnings
    res_rfe = estimate_round_fe(df, attributes=attributes, reference_levels=refs, weight="weight", q=q_doc)
    res_rt = estimate_round_by_treatment(df, attributes=attributes, reference_levels=refs, weight="weight", q=q_doc)
    res_car = diagnose_carryover(df, attributes=attributes, reference_levels=refs, weight="weight", drop_round1=True)
    assert np.all(np.isfinite(res_rfe.table["estimate"].to_numpy()))
    assert np.all(np.isfinite(res_rt.table["estimate"].to_numpy()))
    assert np.all(np.isfinite(res_car.table["T_carry"].to_numpy()))
