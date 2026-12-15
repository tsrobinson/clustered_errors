"""Hand-solved analytical and matrix cross-check tests for Extensions 6a-6f and Section 3."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from clustered_errors import (
    diagnose_carryover,
    estimate_covariate_adjusted,
    estimate_cr2,
    estimate_factorial,
    estimate_forced_choice,
    estimate_respondent_fe,
    estimate_round_by_treatment,
    estimate_round_fe,
    estimate_stratum_conditional,
    estimate_two_arm,
    estimate_weighted,
)


# ---------------------------------------------------------------------------
# Section 2.1: Multi-Attribute Factorial, IPW WLS, and Stratum-Conditional
# ---------------------------------------------------------------------------


def test_factorial_matches_two_arm_exactly_equal_and_unequal_J() -> None:
    """Section 2.1 with single binary attribute must match Section 1 to machine precision."""
    rng = np.random.default_rng(101)
    rows = []
    for i in range(18):
        Ji = int(rng.integers(1, 5))
        tau_i = rng.normal(0.8, 0.5)
        for j in range(1, Ji + 1):
            d = int(rng.binomial(1, 0.45))
            y = tau_i * d + rng.normal(0.0, 1.0)
            rows.append((i, j, d, y))
    df = pd.DataFrame(rows, columns=["respondent", "round", "treatment", "outcome"])

    r_core = estimate_two_arm(df, q=0.35, alpha=0.05)
    r_fac = estimate_factorial(df, attributes=["treatment"], q=0.35, alpha=0.05)

    row = r_fac.table.loc["treatment[1]"]
    assert row["estimate"] == pytest.approx(r_core.tau_hat, abs=1e-13)
    assert row["V_hc0"] == pytest.approx(r_core.V_hc0, abs=1e-13)
    assert row["V_hc2"] == pytest.approx(r_core.V_hc2, abs=1e-13)
    assert row["V_cr0"] == pytest.approx(r_core.V_cr0, abs=1e-13)
    assert row["C"] == pytest.approx(r_core.C, abs=1e-13)
    assert row["C_sharp"] == pytest.approx(r_core.C_sharp, abs=1e-13)
    assert row["V_q"] == pytest.approx(r_core.V_q, abs=1e-13)
    assert row["V_sharp_q"] == pytest.approx(r_core.V_sharp_q, abs=1e-13)
    assert row["V_lin_q"] == pytest.approx(r_core.V_lin_q, abs=1e-13)
    assert row["sigma_tau_sq_hat"] == pytest.approx(r_core.sigma_tau_sq_hat, abs=1e-12)
    assert row["se_sigma_tau_sq_naive"] == pytest.approx(r_core.se_sigma_tau_sq_naive, abs=1e-12)
    assert row["T"] == pytest.approx(r_core.T, abs=1e-12)
    assert row["p_value"] == pytest.approx(r_core.p_value, abs=1e-12)


def test_factorial_multi_level_matrix_and_ipw_scale_invariance() -> None:
    """Verify multi-level factorial OLS & IPW WLS against direct matrix algebra."""
    rng = np.random.default_rng(202)
    rows = []
    for i in range(25):
        Ji = 4
        b_x = rng.normal(0.5, 0.4)
        b_z1 = rng.normal(-0.3, 0.3)
        b_z2 = rng.normal(0.7, 0.5)
        for j in range(1, Ji + 1):
            a1 = rng.choice(["low", "high"])
            a2 = rng.choice(["A", "B", "C"])
            w_ipw = float(rng.uniform(0.5, 2.0))
            y = (
                1.0
                + b_x * (a1 == "high")
                + b_z1 * (a2 == "B")
                + b_z2 * (a2 == "C")
                + rng.normal(0.0, 0.8)
            )
            rows.append((i, j, a1, a2, w_ipw, y))
    df = pd.DataFrame(rows, columns=["respondent", "round", "a1", "a2", "ipw", "outcome"])

    res = estimate_factorial(
        df,
        attributes=["a1", "a2"],
        reference_levels={"a1": "low", "a2": "A"},
        profile_ipw="ipw",
        q=0.4,
    )

    # Direct brute-force matrix reference
    W = np.column_stack(
        [
            np.ones(len(df)),
            (df["a1"] == "high").astype(float),
            (df["a2"] == "B").astype(float),
            (df["a2"] == "C").astype(float),
        ]
    )
    Y = df["outcome"].to_numpy(dtype=float)
    w = df["ipw"].to_numpy(dtype=float)
    H = np.linalg.inv((W * w[:, None]).T @ W)
    beta = H @ (W.T @ (w * Y))
    e = Y - W @ beta
    u = (w * e)[:, None] * W
    h = w * np.sum((W @ H) * W, axis=1)

    U_i = np.array([u[df["respondent"] == i].sum(axis=0) for i in range(25)])
    V_hc0_ref = H @ (u.T @ u) @ H
    V_hc2_ref = H @ ((u / (1.0 - h)[:, None]).T @ u) @ H
    V_cr0_ref = H @ (U_i.T @ U_i) @ H
    C_ref = V_cr0_ref - V_hc0_ref
    Sigma_ref = (len(df) ** 2 / (25 * 4 * 3)) * C_ref[1:, 1:]

    assert res.beta_hat == pytest.approx(beta, abs=1e-12)
    assert res.V_hc0 == pytest.approx(V_hc0_ref, abs=1e-12)
    assert res.V_hc2 == pytest.approx(V_hc2_ref, abs=1e-12)
    assert res.V_cr0 == pytest.approx(V_cr0_ref, abs=1e-12)
    assert res.C_matrix == pytest.approx(C_ref, abs=1e-12)
    assert res.Sigma_tau_hat == pytest.approx(Sigma_ref, abs=1e-11)

    # Scale invariance of profile_ipw
    df_scaled = df.copy()
    df_scaled["ipw"] = df_scaled["ipw"] * 7.5
    res_scaled = estimate_factorial(
        df_scaled,
        attributes=["a1", "a2"],
        reference_levels={"a1": "low", "a2": "A"},
        profile_ipw="ipw",
        q=0.4,
    )
    assert res_scaled.beta_hat == pytest.approx(res.beta_hat, abs=1e-12)
    assert res_scaled.Sigma_tau_hat == pytest.approx(res.Sigma_tau_hat, abs=1e-11)
    assert res_scaled.table["V_sharp_q"].to_numpy() == pytest.approx(
        res.table["V_sharp_q"].to_numpy(), abs=1e-12
    )


def test_stratum_conditional_combined_score_with_prohibited_stratum() -> None:
    """Section 2.1(4b): verifies common-support strata aggregation & zeroing excluded rows."""
    rng = np.random.default_rng(303)
    rows = []
    # Strata S in {0, 1} form R_0 (target weights 0.4, 0.6); S=2 is prohibited with extra level 'prohib'
    for i in range(40):
        tau_i = rng.normal(1.2, 0.6)
        for j in range(1, 7):
            s = int(rng.choice([0, 1, 2], p=[0.35, 0.45, 0.20]))
            if s == 2:
                lvl = "prohib"
                y = 5.0 + rng.normal(0.0, 1.0)
            else:
                lvl = rng.choice(["base", "treat"])
                y = 1.0 + 0.5 * s + tau_i * (lvl == "treat") + rng.normal(0.0, 0.8)
            rows.append((i, j, s, lvl, y))
    df = pd.DataFrame(rows, columns=["respondent", "round", "stratum", "attr", "outcome"])

    res = estimate_stratum_conditional(
        df,
        attributes=["attr"],
        stratum="stratum",
        stratum_weights={0: 0.4, 1: 0.6},
        reference_levels={"attr": "base"},
        q=0.5,
    )
    assert res.stratum_conditional is True
    assert res.warnings == ()

    # Independent hand computation
    omegas = {0: 0.4, 1: 0.6}
    beta_ref = 0.0
    v_hc2_ref = 0.0
    u_tilde_full = np.zeros(len(df), dtype=float)
    for s, om in omegas.items():
        idx = np.flatnonzero(df["stratum"].to_numpy() == s)
        d_s = (df.iloc[idx]["attr"] == "treat").to_numpy(dtype=float)
        y_s = df.iloc[idx]["outcome"].to_numpy(dtype=float)
        W_s = np.column_stack([np.ones(len(idx)), d_s])
        H_s = np.linalg.inv(W_s.T @ W_s)
        b_s = H_s @ (W_s.T @ y_s)
        e_s = y_s - W_s @ b_s
        u_s = e_s[:, None] * W_s
        ut_s = (u_s @ H_s)[:, 1]
        h_s = np.sum((W_s @ H_s) * W_s, axis=1)
        beta_ref += om * b_s[1]
        v_hc2_ref += (om**2) * float(np.sum((ut_s**2) / (1.0 - h_s)))
        u_tilde_full[idx] = om * ut_s

    c_i = []
    for i in range(40):
        ui = u_tilde_full[df["respondent"].to_numpy() == i]
        c_i.append(float(np.sum(ui) ** 2 - np.sum(ui**2)))
    C_ref = sum(c_i)
    n_S = 40 * 6
    P_S = 40 * 6 * 5
    row = res.table.loc["attr[treat]"]
    assert row["estimate"] == pytest.approx(beta_ref, abs=1e-13)
    assert row["V_hc2"] == pytest.approx(v_hc2_ref, abs=1e-13)
    assert row["C"] == pytest.approx(C_ref, abs=1e-13)
    assert row["C_sharp"] == pytest.approx(C_ref / 5.0, abs=1e-13)
    assert row["sigma_tau_sq_hat"] == pytest.approx((n_S**2 / P_S) * C_ref, abs=1e-12)


# ---------------------------------------------------------------------------
# Section 2.2: Forced-Choice K-Profile Cross-Task Estimators
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("K", [2, 3])
def test_forced_choice_cross_task_exact_matrix_match_and_guardrail(K: int) -> None:
    """Verify Section 2.2 formulas for K=2 and K=3 with unequal T_i."""
    rng = np.random.default_rng(400 + K)
    rows = []
    for i in range(16):
        Ti = int(rng.integers(1, 5))
        tau_i = rng.normal(0.5, 0.4)
        for t in range(1, Ti + 1):
            ds = rng.binomial(1, 0.5, size=K)
            utils = tau_i * ds + rng.normal(0.0, 0.5, size=K)
            chosen = int(np.argmax(utils))
            for a in range(K):
                rows.append((i, t, a + 1, int(ds[a]), 1.0 if a == chosen else 0.0))
    df = pd.DataFrame(rows, columns=["respondent", "task", "profile", "treatment", "outcome"])

    res = estimate_forced_choice(df, treatment="treatment", q=0.3)
    assert res.K == K
    assert res.C_naive_diagnostic is None
    assert "non_unit_task_outcome_sum" not in res.warnings

    res_diag = estimate_forced_choice(df, treatment="treatment", q=0.3, include_diagnostic_naive=True)
    assert res_diag.C_naive_diagnostic is not None

    # Direct reference calculation
    W = np.column_stack([np.ones(len(df)), df["treatment"].to_numpy(dtype=float)])
    Y = df["outcome"].to_numpy(dtype=float)
    H = np.linalg.inv(W.T @ W)
    beta = H @ (W.T @ Y)
    e = Y - W @ beta
    u_prof = e[:, None] * W

    task_groups = df.groupby(["respondent", "task"], sort=False)
    U_task_list = []
    task_resps = []
    for (r, _), idxs in task_groups.indices.items():
        U_task_list.append(u_prof[idxs].sum(axis=0))
        task_resps.append(r)
    U_task = np.vstack(U_task_list)
    n_T = len(U_task)
    task_resps_arr = np.array(task_resps)

    U_resp = np.vstack([U_task[task_resps_arr == i].sum(axis=0) for i in range(16)])
    V_cr0_task_ref = H @ (U_task.T @ U_task) @ H
    V_task_ref = (n_T / (n_T - 1)) * V_cr0_task_ref
    V_cr0_resp_ref = H @ (U_resp.T @ U_resp) @ H
    C_cross_ref = V_cr0_resp_ref - V_cr0_task_ref

    T_i = np.array([np.sum(task_resps_arr == i) for i in range(16)])
    P_T = int(np.sum(T_i * (T_i - 1)))
    U_tilde_task = (U_task @ H)[:, 1]
    c_i_cross = []
    for i in range(16):
        ut = U_tilde_task[task_resps_arr == i]
        c_i_cross.append(float(np.sum(ut) ** 2 - np.sum(ut**2)))
    c_i_cross_arr = np.array(c_i_cross)
    C_sharp_ref = float(np.sum(c_i_cross_arr[T_i >= 2] / (T_i[T_i >= 2] - 1.0)))

    row = res.table.loc["treatment"]
    assert row["estimate"] == pytest.approx(beta[1], abs=1e-13)
    assert row["V_cr0_task"] == pytest.approx(V_cr0_task_ref[1, 1], abs=1e-13)
    assert row["V_task"] == pytest.approx(V_task_ref[1, 1], abs=1e-13)
    assert row["V_cr0_resp"] == pytest.approx(V_cr0_resp_ref[1, 1], abs=1e-13)
    assert row["C_cross"] == pytest.approx(C_cross_ref[1, 1], abs=1e-13)
    assert row["C_cross_sharp"] == pytest.approx(C_sharp_ref, abs=1e-13)
    assert row["sigma_tau_task_sq_hat"] == pytest.approx((n_T**2 / P_T) * C_cross_ref[1, 1], abs=1e-12)
    # Deterministic non-negativity
    assert row["V_fc_sharp_q"] >= row["V_task"] - row["V_cr0_task"] - 1e-14


# ---------------------------------------------------------------------------
# Section 2.3: Round Fixed Effects (RFE) and Round-by-Treatment (RT)
# ---------------------------------------------------------------------------


def test_round_fe_invariance_to_additive_round_effects_and_ols_equivalence() -> None:
    """RFE must match explicit round-dummy OLS and be invariant to additive lambda_j."""
    rng = np.random.default_rng(501)
    N, J = 20, 4
    rows = []
    for i in range(N):
        tau_i = rng.normal(1.0, 0.5)
        for j in range(1, J + 1):
            d = int(rng.binomial(1, 0.5))
            y = tau_i * d + rng.normal(0.0, 1.0)
            rows.append((i, j, d, y))
    df = pd.DataFrame(rows, columns=["respondent", "round", "treatment", "outcome"])
    r1 = estimate_round_fe(df, q=0.5)

    # Add huge round fixed effects lambda_j
    df_shifted = df.copy()
    lambdas = {1: -50.0, 2: 120.0, 3: 10.0, 4: -80.0}
    df_shifted["outcome"] = df_shifted["outcome"] + df_shifted["round"].map(lambdas)
    r2 = estimate_round_fe(df_shifted, q=0.5)

    for attr in ("tau_hat", "V_hc0", "V_cr0", "V_hc2", "C", "V_q", "V_sharp_q", "sigma_tau_sq_hat", "T"):
        assert getattr(r1, attr) == pytest.approx(getattr(r2, attr), abs=1e-11)

    # Cross-check against explicit round-dummy OLS
    round_dummies = pd.get_dummies(df["round"], dtype=float).to_numpy()
    W = np.column_stack([df["treatment"].to_numpy(dtype=float), round_dummies])
    Y = df["outcome"].to_numpy(dtype=float)
    H = np.linalg.inv(W.T @ W)
    beta = H @ (W.T @ Y)
    e = Y - W @ beta
    h = np.sum((W @ H) * W, axis=1)
    u = e[:, None] * W
    V_hc2_ols = (H @ ((u / (1.0 - h)[:, None]).T @ u) @ H)[0, 0]

    assert r1.tau_hat == pytest.approx(beta[0], abs=1e-13)
    assert r1.V_hc2 == pytest.approx(V_hc2_ols, abs=1e-13)


def test_round_by_treatment_removes_common_round_varying_effects() -> None:
    """RT must match round-wise difference-in-means and be invariant to common delta_j."""
    rng = np.random.default_rng(502)
    N, J = 30, 4
    rows = []
    for i in range(N):
        tau_i = rng.normal(1.0, 0.4)
        for j in range(1, J + 1):
            d = int(rng.binomial(1, 0.5))
            y = tau_i * d + rng.normal(0.0, 0.8)
            rows.append((i, j, d, y))
    df = pd.DataFrame(rows, columns=["respondent", "round", "treatment", "outcome"])
    r1 = estimate_round_by_treatment(df, q=0.4)

    # Add large common round-varying treatment effects delta_j (summing to 0)
    deltas = {1: 4.0, 2: -4.0, 3: 2.0, 4: -2.0}
    df_delta = df.copy()
    df_delta["outcome"] = df_delta["outcome"] + df_delta["treatment"] * df_delta["round"].map(deltas)
    r2 = estimate_round_by_treatment(df_delta, q=0.4)

    assert r2.tau_hat == pytest.approx(r1.tau_hat, abs=1e-12)
    assert r2.C == pytest.approx(r1.C, abs=1e-13)
    assert r2.V_hc2 == pytest.approx(r1.V_hc2, abs=1e-13)
    assert r2.sigma_tau_sq_hat == pytest.approx(r1.sigma_tau_sq_hat, abs=1e-12)
    assert r2.T == pytest.approx(r1.T, abs=1e-12)
    # Pooled OLS sigma_tau_sq_hat is strictly pulled down by delta_j
    assert estimate_two_arm(df_delta).sigma_tau_sq_hat < estimate_two_arm(df).sigma_tau_sq_hat


# ---------------------------------------------------------------------------
# Section 2.4: Covariates (Additive / Lin) and Respondent Fixed Effects
# ---------------------------------------------------------------------------


def test_covariates_additive_and_lin_respondent_centering() -> None:
    """Verify additive and Lin-interacted covariates under unequal J_i."""
    rng = np.random.default_rng(601)
    rows = []
    for i in range(20):
        Ji = int(rng.integers(2, 5))
        z_i = rng.normal(2.0, 1.5)
        for j in range(1, Ji + 1):
            d = int(rng.binomial(1, 0.5))
            y = 1.0 + 0.5 * z_i + (1.0 + 0.8 * z_i) * d + rng.normal(0.0, 0.5)
            rows.append((i, j, d, z_i, y))
    df = pd.DataFrame(rows, columns=["respondent", "round", "treatment", "z", "outcome"])

    res_add = estimate_covariate_adjusted(df, covariates=["z"], lin=False, q=0.5)
    res_lin = estimate_covariate_adjusted(df, covariates=["z"], lin=True, q=0.5)

    # Check Lin uses respondent-level mean N^{-1} sum_i Z_i (NOT observation-level mean)
    z_resp_mean = df.groupby("respondent")["z"].first().mean()
    z_tilde = df["z"].to_numpy() - z_resp_mean
    D = df["treatment"].to_numpy(dtype=float)
    W_lin = np.column_stack([np.ones(len(df)), D, z_tilde, D * z_tilde])
    beta_lin = np.linalg.lstsq(W_lin, df["outcome"].to_numpy(), rcond=None)[0]
    assert res_lin.beta_hat == pytest.approx(beta_lin, abs=1e-12)
    assert res_lin.table.index[0] == "treatment"
    # Lin explains the z_i-driven heterogeneity, so residual sigma_{tau|Z}^2 < additive sigma_tau^2
    assert res_lin.table.loc["treatment", "sigma_tau_sq_hat"] < res_add.table.loc["treatment", "sigma_tau_sq_hat"]


def test_respondent_fe_exact_formulas_invariance_and_J2_guard() -> None:
    """Verify Section 2.4(2) FE estimator for J=4, J=2 non-identification, and alpha_i invariance."""
    rng = np.random.default_rng(602)
    N, J = 25, 4
    rows = []
    for i in range(N):
        alpha_i = rng.normal(0.0, 10.0)
        tau_i = rng.normal(1.0, 0.6)
        for j in range(1, J + 1):
            d = int(rng.binomial(1, 0.5))
            y = alpha_i + tau_i * d + rng.normal(0.0, 0.7)
            rows.append((i, j, d, y))
    df = pd.DataFrame(rows, columns=["respondent", "round", "treatment", "outcome"])

    res = estimate_respondent_fe(df, p=0.5, q=0.4)
    assert res.status == "ok"
    assert res.phi_fe == pytest.approx(
        ((4 - 2) * (1 + (4 - 3) * (4 + 2) * 0.25)) / (4 * 9 * 0.25), abs=1e-14
    )

    # Exact invariance to adding huge respondent intercepts
    df_shift = df.copy()
    df_shift["outcome"] = df_shift["outcome"] + 1000.0 * df_shift["respondent"]
    res_shift = estimate_respondent_fe(df_shift, p=0.5, q=0.4)
    for attr in ("tau_hat_fe", "V_hc0_fe", "V_cr0_fe", "C_fe_adj", "V_fe_sharp_q", "sigma_tau_sq_fe", "T_fe"):
        assert getattr(res, attr) == pytest.approx(getattr(res_shift, attr), abs=1e-10)

    # Non-identification guard at J = 2
    df_j2 = df[df["round"] <= 2].copy()
    res_j2 = estimate_respondent_fe(df_j2, q=0.5)
    assert res_j2.status == "not_identified_at_J_equals_2"
    assert "not_identified_at_J_equals_2" in res_j2.warnings
    assert res_j2.phi_fe == 0.0
    assert np.isfinite(res_j2.tau_hat_fe)
    assert np.isfinite(res_j2.V_cr0_fe)
    assert np.isnan(res_j2.sigma_tau_sq_fe)
    assert np.isnan(res_j2.T_fe)
    assert np.isnan(res_j2.V_fe_sharp_q)

    # Unequal J_i guardrail warning
    df_unbal = df.drop(index=0).reset_index(drop=True)
    with pytest.warns(UserWarning, match="unequal J_i"):
        res_unbal = estimate_respondent_fe(df_unbal)
    assert "unequal_J_fe" in res_unbal.warnings
    assert np.isfinite(res_unbal.tau_hat_fe)
    assert np.isnan(res_unbal.sigma_tau_sq_fe)


# ---------------------------------------------------------------------------
# Section 2.5: Exact Scalar CR2 vs Bell-McCaffrey Matrix CR2
# ---------------------------------------------------------------------------


def test_scalar_cr2_matches_bell_mccaffrey_matrix_cr2_exactly() -> None:
    """Verify Section 2.5 scalar CR2 equals Bell-McCaffrey (I - H_ii)^{-1/2} matrix CR2."""
    rng = np.random.default_rng(701)
    rows = []
    for i in range(14):
        Ji = int(rng.integers(1, 5))
        tau_i = rng.normal(0.5, 0.6)
        for j in range(1, Ji + 1):
            d = int(rng.binomial(1, 0.4))
            y = tau_i * d + rng.normal(0.0, 1.0)
            rows.append((i, j, d, y))
    df = pd.DataFrame(rows, columns=["respondent", "round", "treatment", "outcome"])

    res = estimate_cr2(df, q=0.5)
    assert res.warnings == ()

    # Independent matrix Bell-McCaffrey CR2 reference
    W = np.column_stack([np.ones(len(df)), df["treatment"].to_numpy(dtype=float)])
    Y = df["outcome"].to_numpy(dtype=float)
    H = np.linalg.inv(W.T @ W)
    beta = H @ (W.T @ Y)
    e = Y - W @ beta

    meat_cr2 = np.zeros((2, 2), dtype=float)
    for i in range(14):
        idx = np.flatnonzero(df["respondent"].to_numpy() == i)
        W_i = W[idx, :]
        e_i = e[idx]
        H_ii = W_i @ H @ W_i.T
        M_ii = np.eye(len(idx)) - H_ii
        eigvals, eigvecs = np.linalg.eigh(M_ii)
        A_i = eigvecs @ np.diag(1.0 / np.sqrt(eigvals)) @ eigvecs.T
        score_i = W_i.T @ (A_i @ e_i)
        meat_cr2 += np.outer(score_i, score_i)

    V_cr2_matrix = (H @ meat_cr2 @ H)[1, 1]
    core = estimate_two_arm(df, q=0.5)

    assert res.V_hc2 == pytest.approx(core.V_hc2, abs=1e-13)
    assert res.V_cr2 == pytest.approx(V_cr2_matrix, abs=1e-12)
    assert res.C_cr2 == pytest.approx(res.V_cr2 - res.V_hc2, abs=1e-13)
    assert res.p_value_cr2 == pytest.approx(res.p_value_cr2_t, abs=1e-15)


# ---------------------------------------------------------------------------
# Section 2.6: Survey Weights
# ---------------------------------------------------------------------------


def test_weighted_reduces_to_core_and_is_scale_invariant() -> None:
    """Verify Section 2.6 matches Section 1 under constant weights and is scale-invariant."""
    rng = np.random.default_rng(801)
    N, J = 20, 4
    rows = []
    for i in range(N):
        w_i = float(rng.uniform(0.5, 4.0))
        pi_i = float(rng.uniform(0.05, 0.8))
        tau_i = rng.normal(1.0, 0.5)
        for j in range(1, J + 1):
            d = int(rng.binomial(1, 0.5))
            y = tau_i * d + rng.normal(0.0, 0.9)
            rows.append((i, j, d, y, w_i, pi_i, 3.5))
    df = pd.DataFrame(
        rows,
        columns=["respondent", "round", "treatment", "outcome", "w", "pi", "w_const"],
    )

    # Constant weights + scalar q == core estimate_two_arm
    r_core = estimate_two_arm(df, q=0.35)
    r_w_const = estimate_weighted(df, weight="w_const", q=0.35)
    assert r_w_const.tau_hat_w == pytest.approx(r_core.tau_hat, abs=1e-13)
    assert r_w_const.V_hc2_w == pytest.approx(r_core.V_hc2, abs=1e-13)
    assert r_w_const.V_w_pi == pytest.approx(r_core.V_q, abs=1e-13)
    assert r_w_const.V_sharp_w_pi == pytest.approx(r_core.V_sharp_q, abs=1e-13)
    assert r_w_const.sigma_tau_sq_w == pytest.approx(r_core.sigma_tau_sq_hat, abs=1e-12)
    assert r_w_const.T_w == pytest.approx(r_core.T, abs=1e-12)

    # Scale invariance under w -> 12.3 * w
    r_w1 = estimate_weighted(df, weight="w", inclusion_prob="pi")
    df_scaled = df.copy()
    df_scaled["w"] = df_scaled["w"] * 12.3
    r_w2 = estimate_weighted(df_scaled, weight="w", inclusion_prob="pi")
    for attr in ("tau_hat_w", "V_hc2_w", "V_w_pi", "V_sharp_w_pi", "sigma_tau_sq_w", "T_w"):
        assert getattr(r_w1, attr) == pytest.approx(getattr(r_w2, attr), abs=1e-12)


# ---------------------------------------------------------------------------
# Section 3: Carryover Diagnostic
# ---------------------------------------------------------------------------


def test_carryover_diagnostic_hand_exact_and_decomposition() -> None:
    """Verify Section 3 lag-stratified decomposition c_adj + c_nonadj == c_total."""
    rng = np.random.default_rng(901)
    N, J = 15, 5
    rows = []
    for i in range(N):
        for j in range(1, J + 1):
            d = int(rng.binomial(1, 0.5))
            y = 1.0 * d + rng.normal(0.0, 1.0)
            rows.append((i, j, d, y))
    df = pd.DataFrame(rows, columns=["respondent", "round", "treatment", "outcome"])

    r_drop = diagnose_carryover(df, drop_round1=True)
    assert r_drop.J_total == 5
    assert r_drop.J_used == 4
    assert r_drop.P_adj == 6
    assert r_drop.P_nonadj == 6

    # Weighted average of adj and nonadj must equal pooled sigma_tau_sq_hat on rounds 2..5
    df_sub = df[df["round"] >= 2].copy()
    core_sub = estimate_two_arm(df_sub)
    combined = (
        r_drop.P_adj * r_drop.sigma_tau_sq_adj + r_drop.P_nonadj * r_drop.sigma_tau_sq_nonadj
    ) / (r_drop.P_adj + r_drop.P_nonadj)
    assert combined == pytest.approx(core_sub.sigma_tau_sq_hat, abs=1e-12)

    r_keep = diagnose_carryover(df, drop_round1=False)
    assert r_keep.J_used == 5
    assert r_keep.P_adj == 8
    assert r_keep.P_nonadj == 12
    assert r_keep.p_value_carry == pytest.approx(
        2.0 * stats.norm.sf(abs(r_keep.T_carry)), abs=1e-14
    )
