"""Fast deterministic statistical recovery sanity checks across core and extension estimators."""

from __future__ import annotations

import numpy as np
import pandas as pd

from clustered_errors import (
    diagnose_carryover,
    estimate_forced_choice,
    estimate_respondent_fe,
    estimate_two_arm,
    estimate_weighted,
)


def test_core_unbiased_heterogeneity_recovery_and_null_mean_zero() -> None:
    """Verify sigma_tau_sq_hat recovers 0 under constant effect and 0.36 under sigma_tau=0.6."""
    rng = np.random.default_rng(20261207)
    N, J = 600, 6

    # Constant effect: sigma_tau = 0
    alpha_0 = rng.normal(0.0, 0.5, size=N)
    D0 = rng.binomial(1, 0.5, size=(N, J))
    Y0 = alpha_0[:, None] + 1.0 * D0 + rng.normal(0.0, 0.5, size=(N, J))
    df0 = pd.DataFrame(
        {
            "respondent": np.repeat(np.arange(N), J),
            "round": np.tile(np.arange(1, J + 1), N),
            "treatment": D0.ravel(),
            "outcome": Y0.ravel(),
        }
    )
    res0 = estimate_two_arm(df0, q=0.0)
    assert abs(res0.sigma_tau_sq_hat) < 3.0 * res0.se_sigma_tau_sq_if

    # Heterogeneous effect: sigma_tau = 0.6 => sigma_tau^2 = 0.36
    tau_i = rng.normal(1.0, 0.6, size=N)
    alpha_i = rng.normal(0.0, 0.5, size=N)
    D = rng.binomial(1, 0.5, size=(N, J))
    Y = alpha_i[:, None] + tau_i[:, None] * D + rng.normal(0.0, 0.5, size=(N, J))

    df = pd.DataFrame(
        {
            "respondent": np.repeat(np.arange(N), J),
            "round": np.tile(np.arange(1, J + 1), N),
            "treatment": D.ravel(),
            "outcome": Y.ravel(),
        }
    )
    res = estimate_two_arm(df, q=0.0)
    assert abs(res.sigma_tau_sq_hat - 0.36) < 3.0 * res.se_sigma_tau_sq_if
    assert res.p_value_if < 0.001
    # SATE sharp bound strictly beats Neyman HC2 when sigma_tau > 0
    assert res.variance_at(1.0, sharp=True) < res.V_hc2


def test_forced_choice_cross_task_removes_binary_fc_negative_bias() -> None:
    """Under constant effects in K=2 binary forced choice, naive C is negative while C_cross ~ 0."""
    rng = np.random.default_rng(20261208)
    N, T, K = 500, 5, 2
    rows = []
    tau_const = 2.0
    for i in range(N):
        for t in range(1, T + 1):
            d0, d1 = int(rng.binomial(1, 0.5)), int(rng.binomial(1, 0.5))
            u0 = tau_const * d0 + rng.normal(0.0, 0.5)
            u1 = tau_const * d1 + rng.normal(0.0, 0.5)
            y0 = 1.0 if u0 > u1 else 0.0
            rows.append((i, t, 1, d0, y0))
            rows.append((i, t, 2, d1, 1.0 - y0))
    df = pd.DataFrame(rows, columns=["respondent", "task", "profile", "treatment", "outcome"])

    res = estimate_forced_choice(df, treatment="treatment", include_diagnostic_naive=True)
    row = res.table.loc["treatment"]
    # Cross-task heterogeneity test should not falsely reject constant effects
    assert row["p_value_cross"] > 0.01
    # Naive profile-level C is strongly negative under binary forced choice with large tau
    assert row["C_naive_diagnostic"] < -0.5 * abs(row["C_naive_diagnostic"])
    assert row["C_naive_diagnostic"] < row["C_cross"]


def test_respondent_fe_recovers_sigma_tau_sq_at_J4() -> None:
    """DF-adjusted respondent FE recovers true sigma_tau^2 at J = 4."""
    rng = np.random.default_rng(20261209)
    N, J = 600, 4
    alpha_i = rng.normal(0.0, 3.0, size=N)
    tau_i = rng.normal(1.0, 0.8, size=N)  # true var = 0.64
    D = rng.binomial(1, 0.5, size=(N, J))
    Y = alpha_i[:, None] + tau_i[:, None] * D + rng.normal(0.0, 0.5, size=(N, J))

    df = pd.DataFrame(
        {
            "respondent": np.repeat(np.arange(N), J),
            "round": np.tile(np.arange(1, J + 1), N),
            "treatment": D.ravel(),
            "outcome": Y.ravel(),
        }
    )
    res = estimate_respondent_fe(df, p=0.5)
    assert res.status == "ok"
    assert abs(res.sigma_tau_sq_fe - 0.64) < 0.25
    assert res.p_value_fe < 0.001


def test_weighted_linear_hajek_recovers_population_sigma_tau_sq() -> None:
    """With unequal inclusion probabilities correlated with sigma_tau_i^2, linear w_i is unbiased."""
    rng = np.random.default_rng(20261210)
    # Two equal-sized population strata: stratum 0 (sigma_tau=0.0, pi=0.5), stratum 1 (sigma_tau=1.0, pi=0.1)
    # True population sigma_tau^2 = 0.5 * 0 + 0.5 * 1.0 = 0.50 (with same mean tau = 1.0)
    # Sample has 5x more respondents from stratum 0 than stratum 1!
    N0_s, N1_s, J = 1000, 200, 6
    rows = []
    rid = 0
    for n_s, sig_s, pi_s in ((N0_s, 0.0, 0.5), (N1_s, 1.0, 0.1)):
        w_s = 1.0 / pi_s
        for _ in range(n_s):
            tau_i = 1.0 + (rng.normal(0.0, sig_s) if sig_s > 0 else 0.0)
            for j in range(1, J + 1):
                d = int(rng.binomial(1, 0.5))
                y = tau_i * d + rng.normal(0.0, 0.4)
                rows.append((rid, j, d, y, w_s, pi_s))
            rid += 1
    df = pd.DataFrame(
        rows,
        columns=["respondent", "round", "treatment", "outcome", "weight", "inclusion_prob"],
    )
    r_unw = estimate_two_arm(df)
    r_w = estimate_weighted(df, weight="weight", inclusion_prob="inclusion_prob")
    # Unweighted sample average is ~ 200/1200 * 1.0 = 0.167, far below population 0.50
    assert r_unw.sigma_tau_sq_hat < 0.30
    # Linear-weighted Hajek recovers population ~ 0.50
    assert abs(r_w.sigma_tau_sq_w - 0.50) < 0.15


def test_carryover_diagnostic_detects_interactive_carryover() -> None:
    """Section 3 diagnostic detects heterogeneous first-order interactive carryover delta_i."""
    rng = np.random.default_rng(20261211)
    N, J = 1000, 6
    D = rng.binomial(1, 0.5, size=(N, J))
    D_lag = np.hstack([np.zeros((N, 1)), D[:, :-1]])
    # Constant main effect tau=0.5 (sigma_tau^2 = 0), heterogeneous interactive carryover delta_i
    delta_i = rng.normal(0.0, 2.0, size=N)
    Y = 0.5 * D + delta_i[:, None] * D_lag * D + rng.normal(0.0, 0.4, size=(N, J))
    df = pd.DataFrame(
        {
            "respondent": np.repeat(np.arange(N), J),
            "round": np.tile(np.arange(1, J + 1), N),
            "treatment": D.ravel(),
            "outcome": Y.ravel(),
        }
    )
    res = diagnose_carryover(df, drop_round1=True)
    assert res.reject_no_carryover is True
    assert res.p_value_carry < 0.001
    # Adjacent estimate is strictly larger than non-adjacent estimate under positive delta_i^2 bias
    assert res.sigma_tau_sq_adj > res.sigma_tau_sq_nonadj
