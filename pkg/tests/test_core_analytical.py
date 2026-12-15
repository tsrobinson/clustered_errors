"""Hand-solved analytical tests and exact algebraic invariants for Section 1 (C1-C4)."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from clustered_errors import estimate_pate, estimate_sate, estimate_two_arm


def test_hand_solved_balanced_core_c1_to_c4() -> None:
    """Verify every Section 1 quantity against exact hand-derived numbers (N=3, J=2)."""
    # 3 respondents, J=2 rounds each (n_S=6, P_S=6, N1=3, N0=3, D_bar=0.5, S_DD=1.5)
    # Resp 0: (D=1, Y=4), (D=0, Y=1)
    # Resp 1: (D=1, Y=2), (D=0, Y=3)
    # Resp 2: (D=1, Y=6), (D=0, Y=2)
    df = pd.DataFrame(
        {
            "respondent": [0, 0, 1, 1, 2, 2],
            "round": [1, 2, 1, 2, 1, 2],
            "treatment": [1, 0, 1, 0, 1, 0],
            "outcome": [4.0, 1.0, 2.0, 3.0, 6.0, 2.0],
        }
    )

    # Hand derivation:
    # Y1 = [4, 2, 6] => Y1_bar = 4, e1 = [0, -2, 2], s1^2 = (0 + 4 + 4) / 2 = 4
    # Y0 = [1, 3, 2] => Y0_bar = 2, e0 = [-1, 1, 0], s0^2 = (1 + 1 + 0) / 2 = 1
    # tau_hat = 4 - 2 = 2
    # D_bar = 0.5, S_DD = 1.5, S_DD^2 = 2.25
    # u_ij = (D_ij - 0.5) * e_ij:
    #   Resp 0: u01 = +0.5 * 0 = 0,     u02 = -0.5 * (-1) = +0.5  => U0 = 0.5,  sum_u2 = 0.25, c0 = 0
    #   Resp 1: u11 = +0.5 * (-2) = -1, u12 = -0.5 * (+1) = -0.5  => U1 = -1.5, sum_u2 = 1.25, c1 = 2.25 - 1.25 = 1.0
    #   Resp 2: u21 = +0.5 * 2 = +1,    u22 = -0.5 * 0 = 0        => U2 = 1.0,  sum_u2 = 1.00, c2 = 0
    # sum(u^2) = 2.5 => V_hc0 = 2.5 / 2.25 = 10/9
    # sum(U_i^2) = 0.25 + 2.25 + 1.0 = 3.5 => V_cr0 = 3.5 / 2.25 = 14/9
    # C = (0 + 1 + 0) / 2.25 = 4/9
    # C_sharp = C / (J - 1) = 4/9
    # V_hc2 = s1^2/3 + s0^2/3 = 4/3 + 1/3 = 5/3
    # At q = 0.25:
    #   V_q = 5/3 + 0.75 * 4/9 = 5/3 + 1/3 = 2.0
    #   V_sharp_q = 2.0 - 0.25 * 4/9 = 17/9
    #   V_lin_q = 17/9
    # Heterogeneity:
    #   sigma_tau_sq_hat = (N*J/(J-1)) * C = 6 * (4/9) = 8/3
    #   c_bar = 1/3, s_c^2 = ((0-1/3)^2 + (1-1/3)^2 + (0-1/3)^2)/2 = (1/9 + 4/9 + 1/9)/2 = 1/3
    #   s_c = 1/sqrt(3)
    #   T = sqrt(3) * (1/3) / (1/sqrt(3)) = 1.0
    #   se_naive = sqrt(3) * (1/sqrt(3)) / (6 * (1/16)) = 1 / (6/16) = 8/3
    # Influence function:
    #   P_i = [2, 2, 2], P_bar = 2, kappa_un = 2 * (1/16) = 1/8
    #   D_bar_i = [0.5, 0.5, 0.5] => D_bar_i - D_bar == 0 for all i!
    #   sum_e_i = [-1, -1, 2], sum_eu_i = [-0.5, 1.5, 2.0]
    #   sum_e_i * U_i - sum_eu_i = [(-1)(0.5)-(-0.5), (-1)(-1.5)-1.5, (2)(1)-2] = [0, 0, 0] => Gamma_D = 0
    #   1 - 2*D_bar = 0 => gamma_D = 0
    #   K_i = [1, 1, 1], sum(K_i * U_i) = 0.5 - 1.5 + 1.0 = 0 => G1 = 0, G0 = 0
    #   Therefore psi_i = c_i / kappa_un = [0, 8, 0], mean = 8/3, s_psi = 8/sqrt(3)
    #   se_if = (8/sqrt(3))/sqrt(3) = 8/3, T_if = (8/3)/(8/3) = 1.0

    res = estimate_two_arm(df, q=0.25, alpha=0.05, inference="normal")

    assert res.N == 3
    assert res.n_S == 6
    assert res.P_S == 6
    assert res.N1 == 3 and res.N0 == 3
    assert res.is_balanced is True
    assert res.warnings == ()

    assert res.tau_hat == pytest.approx(2.0, abs=1e-14)
    assert res.V_hc0 == pytest.approx(10.0 / 9.0, abs=1e-14)
    assert res.V_cr0 == pytest.approx(14.0 / 9.0, abs=1e-14)
    assert res.C == pytest.approx(4.0 / 9.0, abs=1e-14)
    assert res.C_sharp == pytest.approx(4.0 / 9.0, abs=1e-14)
    assert res.V_hc2 == pytest.approx(5.0 / 3.0, abs=1e-14)
    assert res.V_q == pytest.approx(2.0, abs=1e-14)
    assert res.V_sharp_q == pytest.approx(17.0 / 9.0, abs=1e-14)
    assert res.V_lin_q == pytest.approx(17.0 / 9.0, abs=1e-14)

    assert res.sigma_tau_sq_hat == pytest.approx(8.0 / 3.0, abs=1e-14)
    assert res.sigma_tau_hat == pytest.approx(np.sqrt(8.0 / 3.0), abs=1e-14)
    assert res.is_negative is False
    assert res.c_bar == pytest.approx(1.0 / 3.0, abs=1e-14)
    assert res.s_c == pytest.approx(1.0 / np.sqrt(3.0), abs=1e-14)
    assert res.se_sigma_tau_sq_naive == pytest.approx(8.0 / 3.0, abs=1e-14)
    assert res.T == pytest.approx(1.0, abs=1e-14)
    assert res.p_value == pytest.approx(stats.norm.sf(1.0), abs=1e-14)
    assert res.p_value_t == pytest.approx(stats.t.sf(1.0, df=2), abs=1e-14)

    assert res.kappa_un == pytest.approx(1.0 / 8.0, abs=1e-14)
    assert res.Gamma_D == pytest.approx(0.0, abs=1e-14)
    assert res.gamma_D == pytest.approx(0.0, abs=1e-14)
    assert res.G1 == pytest.approx(0.0, abs=1e-14)
    assert res.G0 == pytest.approx(0.0, abs=1e-14)
    assert res.se_sigma_tau_sq_if == pytest.approx(8.0 / 3.0, abs=1e-14)
    assert res.T_if == pytest.approx(1.0, abs=1e-14)
    assert res.p_value_if == pytest.approx(stats.norm.sf(1.0), abs=1e-14)

    z = stats.norm.ppf(0.975)
    expected_ci_sig2 = (8.0 / 3.0 - z * (8.0 / 3.0), 8.0 / 3.0 + z * (8.0 / 3.0))
    assert res.ci_sigma_tau_sq == pytest.approx(expected_ci_sig2, abs=1e-13)
    assert res.ci_sigma_tau == pytest.approx(
        (0.0, np.sqrt(expected_ci_sig2[1])), abs=1e-13
    )

    # Convenience presets PATE (q=0) and SATE (q=1)
    pate = estimate_pate(df)
    sate = estimate_sate(df)
    assert pate.V_q == pytest.approx(5.0 / 3.0 + 4.0 / 9.0, abs=1e-14)
    assert pate.V_sharp_q == pytest.approx(pate.V_q, abs=1e-14)
    assert sate.V_q == pytest.approx(5.0 / 3.0, abs=1e-14)
    assert sate.V_sharp_q == pytest.approx(5.0 / 3.0 - 4.0 / 9.0, abs=1e-14)
    assert res.variance_at(0.0) == pytest.approx(pate.V_q, abs=1e-14)
    assert res.variance_at(1.0, sharp=True) == pytest.approx(sate.V_sharp_q, abs=1e-14)


def test_unequal_Ji_respondent_scaled_C_sharp_and_full_influence_function() -> None:
    """Verify unequal J_i (1, 2, 3, 4) C_sharp and full IF terms against explicit reference."""
    # Asymmetric treatment probability p != 0.5 and unequal J_i = [1, 2, 3, 4]
    rows = [
        ("A", 1, 1, 3.2),
        ("B", 1, 0, 1.5),
        ("B", 2, 1, 5.1),
        ("C", 1, 0, 2.0),
        ("C", 2, 0, 2.8),
        ("C", 3, 1, 0.4),
        ("D", 1, 1, 7.0),
        ("D", 2, 0, -0.5),
        ("D", 3, 1, 6.2),
        ("D", 4, 0, 0.9),
    ]
    df = pd.DataFrame(rows, columns=["respondent", "round", "treatment", "outcome"])
    res = estimate_two_arm(df, q=0.6, alpha=0.10, inference="t")

    # Explicit independent scalar-loop reference from spec.md Section 1
    N = 4
    J_map = {"A": 1, "B": 2, "C": 3, "D": 4}
    n_S = 10
    P_S = sum(j * (j - 1) for j in J_map.values())  # 0 + 2 + 6 + 12 = 20
    N1 = int(df["treatment"].sum())
    N0 = n_S - N1
    D_bar = N1 / n_S
    S_DD = N1 * N0 / n_S
    Y1_bar = df.loc[df["treatment"] == 1, "outcome"].mean()
    Y0_bar = df.loc[df["treatment"] == 0, "outcome"].mean()

    c_list = []
    U_list = []
    psi_list = []
    P_bar = P_S / N
    kappa_un = P_bar * (D_bar**2) * ((1 - D_bar) ** 2)

    resp_groups = []
    for r in ["A", "B", "C", "D"]:
        sub = df[df["respondent"] == r]
        D_r = sub["treatment"].to_numpy(dtype=float)
        Y_r = sub["outcome"].to_numpy(dtype=float)
        e_r = Y_r - (D_r * Y1_bar + (1 - D_r) * Y0_bar)
        u_r = (D_r - D_bar) * e_r
        U_r = float(np.sum(u_r))
        c_r = U_r**2 - float(np.sum(u_r**2))
        c_list.append(c_r)
        U_list.append(U_r)
        resp_groups.append((len(sub), D_r, e_r, u_r, U_r, c_r))

    assert c_list[0] == 0.0
    C_ref = sum(c_list) / (S_DD**2)
    C_sharp_ref = sum(c_r / (j - 1) for j, _, _, _, _, c_r in resp_groups if j >= 2) / (S_DD**2)
    sig2_ref = (n_S**2 / P_S) * C_ref

    # Global scaling would be n_S / P_S * C_ref != C_sharp_ref in general
    assert not np.isclose(C_sharp_ref, (n_S / P_S) * C_ref)

    Gamma_D_ref = (-2.0 / N) * sum(
        float(np.sum(e_r)) * U_r - float(np.sum(e_r * u_r))
        for _, _, e_r, u_r, U_r, _ in resp_groups
    )
    gamma_D_ref = Gamma_D_ref / kappa_un - (2.0 * (1 - 2 * D_bar) / (D_bar * (1 - D_bar))) * sig2_ref
    G1_ref = (-2.0 * (1 - D_bar) / N) * sum(float(np.sum(D_r)) * U_r for _, D_r, _, _, U_r, _ in resp_groups)
    G0_ref = (2.0 * D_bar / N) * sum(float(j - np.sum(D_r)) * U_r for j, D_r, _, _, U_r, _ in resp_groups)

    for j, D_r, e_r, _, _, c_r in resp_groups:
        P_i = j * (j - 1)
        D_bar_i = float(np.mean(D_r))
        psi_i = (
            c_r / kappa_un
            - ((P_i - P_bar) / P_bar) * sig2_ref
            + gamma_D_ref * (j * (D_bar_i - D_bar) / (n_S / N))
            + (G1_ref / kappa_un) * (N / N1) * float(np.sum(D_r * e_r))
            + (G0_ref / kappa_un) * (N / N0) * float(np.sum((1 - D_r) * e_r))
        )
        psi_list.append(psi_i)

    # Spec Section 1.4(3) exact check: mean(psi_i) == sigma_tau_sq_hat identically
    assert np.mean(psi_list) == pytest.approx(sig2_ref, abs=1e-13)
    se_if_ref = float(np.std(psi_list, ddof=1) / np.sqrt(N))

    assert res.P_S == P_S
    assert res.is_balanced is False
    assert res.J_min == 1 and res.J_max == 4
    assert res.C == pytest.approx(C_ref, abs=1e-14)
    assert res.C_sharp == pytest.approx(C_sharp_ref, abs=1e-14)
    assert res.sigma_tau_sq_hat == pytest.approx(sig2_ref, abs=1e-13)
    assert res.Gamma_D == pytest.approx(Gamma_D_ref, abs=1e-13)
    assert res.gamma_D == pytest.approx(gamma_D_ref, abs=1e-13)
    assert res.G1 == pytest.approx(G1_ref, abs=1e-13)
    assert res.G0 == pytest.approx(G0_ref, abs=1e-13)
    assert res.se_sigma_tau_sq_if == pytest.approx(se_if_ref, abs=1e-13)
    assert res.T_if == pytest.approx(sig2_ref / se_if_ref, abs=1e-13)
    assert res.p_value_if == pytest.approx(stats.t.sf(res.T_if, df=N - 1), abs=1e-13)


def test_deterministic_nonnegativity_and_negative_C_handling() -> None:
    """Verify V(q), V_sharp(q), V_lin(q) >= V_hc2 - V_hc0 >= 0 even when C < 0."""
    rng = np.random.default_rng(12345)
    found_negative_C = False
    for draw in range(40):
        N = 12
        J_vals = rng.integers(1, 6, size=N)
        rows = []
        for i, Ji in enumerate(J_vals):
            alpha_i = rng.normal(0.0, 1.0)
            for j in range(1, Ji + 1):
                d = int(rng.binomial(1, 0.35))
                y = alpha_i + 0.5 * d + rng.normal(0.0, 1.0)
                rows.append((i, j, d, y))
        df = pd.DataFrame(rows, columns=["respondent", "round", "treatment", "outcome"])
        res = estimate_two_arm(df, q=0.5)
        if np.isnan(res.V_hc2):
            continue

        assert abs((res.V_cr0 - res.V_hc0) - res.C) <= 1e-12 * max(1.0, res.V_cr0)
        floor = res.V_hc2 - res.V_hc0
        assert floor >= -1e-15

        for q_val in (0.0, 0.2, 0.5, 0.8, 1.0):
            vq = res.variance_at(q_val)
            vs = res.variance_at(q_val, sharp=True)
            vl = res.variance_at(q_val, linear=True)
            assert vq >= floor - 1e-14
            assert vs >= floor - 1e-14
            assert vl >= floor - 1e-14

        if res.C < 0.0:
            found_negative_C = True
            assert res.is_negative is True
            assert res.sigma_tau_sq_hat < 0.0
            assert res.sigma_tau_hat == 0.0
        if res.C_sharp < 0.0:
            assert res.V_sharp_q == pytest.approx(res.V_q, abs=1e-15)
            assert res.V_lin_q > res.V_q

    assert found_negative_C


def test_row_order_and_id_relabeling_invariance() -> None:
    """Shuffling rows and relabeling respondent IDs must leave all estimates invariant."""
    rng = np.random.default_rng(77)
    rows = []
    for i in range(15):
        Ji = int(rng.integers(2, 6))
        tau_i = rng.normal(1.0, 0.7)
        for j in range(1, Ji + 1):
            d = int(rng.binomial(1, 0.4))
            y = tau_i * d + rng.normal(0.0, 1.0)
            rows.append((i, j, d, y))
    df1 = pd.DataFrame(rows, columns=["respondent", "round", "treatment", "outcome"])
    df2 = df1.sample(frac=1.0, random_state=99).reset_index(drop=True)
    df2["respondent"] = df2["respondent"].map(lambda x: f"resp_{x:03d}")

    r1 = estimate_two_arm(df1, q=0.3)
    r2 = estimate_two_arm(df2, q=0.3)

    for field_name in (
        "tau_hat",
        "V_hc0",
        "V_cr0",
        "V_hc2",
        "C",
        "C_sharp",
        "V_q",
        "V_sharp_q",
        "V_lin_q",
        "sigma_tau_sq_hat",
        "T",
        "p_value",
        "se_sigma_tau_sq_if",
        "T_if",
        "p_value_if",
    ):
        assert getattr(r1, field_name) == pytest.approx(getattr(r2, field_name), rel=1e-13, abs=1e-13)
