"""Input validation (ValueError) and degenerate-precondition (NaN + flags) tests.

Covers Section 0.2 of theory/spec.md (v1.2).
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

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


def _valid_df() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "respondent": [0, 0, 1, 1, 2, 2, 3, 3],
            "round": [1, 2, 1, 2, 1, 2, 1, 2],
            "treatment": [0, 1, 1, 0, 1, 0, 0, 1],
            "outcome": [1.0, 2.5, 3.0, 1.2, 2.8, 0.9, 1.1, 3.4],
        }
    )


# ---------------------------------------------------------------------------
# Section 0.2(2): Input Validation (ValueError)
# ---------------------------------------------------------------------------


def test_rejects_nan_and_inf_in_required_columns() -> None:
    df = _valid_df()
    df_nan = df.copy()
    df_nan.loc[0, "outcome"] = np.nan
    with pytest.raises(ValueError, match="missing/NaN"):
        estimate_two_arm(df_nan)

    df_inf = df.copy()
    df_inf.loc[1, "outcome"] = np.inf
    with pytest.raises(ValueError, match="non-finite"):
        estimate_two_arm(df_inf)


def test_rejects_duplicate_keys() -> None:
    df = _valid_df()
    df_dup = pd.concat([df, df.iloc[[0]]], ignore_index=True)
    with pytest.raises(ValueError, match="Duplicate rows"):
        estimate_two_arm(df_dup)

    fc = pd.DataFrame(
        {
            "respondent": [0, 0, 0],
            "task": [1, 1, 1],
            "profile": [1, 1, 2],
            "treatment": [0, 1, 1],
            "outcome": [0.0, 1.0, 0.0],
        }
    )
    with pytest.raises(ValueError, match="Duplicate rows"):
        estimate_forced_choice(fc, treatment="treatment")


def test_rejects_invalid_treatment_q_alpha() -> None:
    df = _valid_df()
    df_bad_d = df.copy()
    df_bad_d.loc[0, "treatment"] = 2
    with pytest.raises(ValueError, match="outside \\{0, 1\\}"):
        estimate_two_arm(df_bad_d)

    for bad_q in (-0.01, 1.01, np.nan, np.inf):
        with pytest.raises(ValueError, match="q must"):
            estimate_two_arm(df, q=bad_q)

    for bad_alpha in (0.0, 1.0, -0.05, 1.2, np.nan):
        with pytest.raises(ValueError, match="alpha must"):
            estimate_two_arm(df, alpha=bad_alpha)


def test_rejects_extension_specific_invalid_inputs() -> None:
    df = _valid_df()

    # Non-positive or within-respondent varying survey weights
    df_w = df.copy()
    df_w["weight"] = [1.0, 2.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0]
    with pytest.raises(ValueError, match="constant across all rounds"):
        estimate_weighted(df_w)

    df_w0 = df.copy()
    df_w0["weight"] = [0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0]
    with pytest.raises(ValueError, match="strictly positive"):
        estimate_weighted(df_w0)

    # Non-constant covariate in Lin mode
    df_z = df.copy()
    df_z["z"] = [1.0, 2.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0]
    with pytest.raises(ValueError, match="constant across rounds"):
        estimate_covariate_adjusted(df_z, covariates=["z"], lin=True)

    # Carryover with too few rounds
    with pytest.raises(ValueError, match="requires J >= 4"):
        diagnose_carryover(df, drop_round1=True)

    # Forced choice with uneven K across tasks
    fc_bad = pd.DataFrame(
        {
            "respondent": [0, 0, 0, 0, 0],
            "task": [1, 1, 2, 2, 2],
            "profile": [1, 2, 1, 2, 3],
            "treatment": [0, 1, 0, 1, 0],
            "outcome": [0.0, 1.0, 0.0, 1.0, 0.0],
        }
    )
    with pytest.raises(ValueError, match="constant number K >= 2"):
        estimate_forced_choice(fc_bad, treatment="treatment")

    # Stratum weights not summing to 1
    df_s = df.copy()
    df_s["stratum"] = 0
    with pytest.raises(ValueError, match="sum to 1"):
        estimate_stratum_conditional(
            df_s,
            attributes=["treatment"],
            stratum="stratum",
            stratum_weights={0: 0.7},
        )


# ---------------------------------------------------------------------------
# Section 0.2(3): Non-Degeneracy Preconditions (NaN + Structured Flags)
# ---------------------------------------------------------------------------


def test_event_E1_violation_returns_nan_and_flag() -> None:
    df = _valid_df()
    df["treatment"] = 1
    res = estimate_two_arm(df)
    assert "degeneracy_E1" in res.warnings
    assert np.isnan(res.tau_hat)
    assert np.isnan(res.V_hc0)
    assert np.isnan(res.V_cr0)
    assert np.isnan(res.V_hc2)
    assert np.isnan(res.C)
    assert np.isnan(res.sigma_tau_sq_hat)
    assert np.isnan(res.T)


def test_event_E2_violation_keeps_C_and_returns_nan_for_HC2_Vq() -> None:
    # Exactly N1 = 1 treated observation, N0 = 7 control observations
    df = _valid_df()
    df["treatment"] = [1, 0, 0, 0, 0, 0, 0, 0]
    res = estimate_two_arm(df, q=0.5)
    assert "degeneracy_E2" in res.warnings
    assert np.isfinite(res.tau_hat)
    assert np.isfinite(res.V_hc0)
    assert np.isfinite(res.V_cr0)
    assert np.isfinite(res.C)
    assert np.isfinite(res.sigma_tau_sq_hat)
    assert np.isnan(res.V_hc2)
    assert np.isnan(res.V_q)
    assert np.isnan(res.V_sharp_q)
    assert np.isnan(res.V_lin_q)


def test_PS_zero_single_round_per_respondent() -> None:
    df = pd.DataFrame(
        {
            "respondent": [0, 1, 2, 3],
            "round": [1, 1, 1, 1],
            "treatment": [0, 1, 0, 1],
            "outcome": [1.0, 3.0, 2.0, 5.0],
        }
    )
    res = estimate_two_arm(df, q=0.5)
    assert res.P_S == 0
    assert "no_repeated_rounds" in res.warnings
    assert res.C == 0.0
    assert res.C_sharp == 0.0
    assert res.V_q == pytest.approx(res.V_hc2, abs=1e-14)
    assert np.isnan(res.sigma_tau_sq_hat)
    assert np.isnan(res.T)
    assert np.isnan(res.T_if)


def test_zero_se_override_returns_nan_never_infinity() -> None:
    """Section 0.2(3): even when numerator != 0, s_c == 0 MUST return NaN (not +/-inf)."""
    # Symmetric 2-respondent dataset with identical nonzero c_0 == c_1 > 0
    df = pd.DataFrame(
        {
            "respondent": [0, 0, 1, 1],
            "round": [1, 2, 1, 2],
            "treatment": [1, 0, 1, 0],
            "outcome": [3.0, 1.0, 1.0, 3.0],
        }
    )
    # Y1_bar = 2, Y0_bar = 2 => e = [+1, -1, -1, +1]
    # u = [+0.5, +0.5, -0.5, -0.5] => U0 = +1, U1 = -1, sum_u2 = 0.5 each => c0 = c1 = 0.5 > 0!
    # Therefore c_bar = 0.5 != 0, while s_c == 0.0!
    res = estimate_two_arm(df)
    assert res.c_bar == pytest.approx(0.5, abs=1e-14)
    assert res.s_c == 0.0
    assert "zero_se" in res.warnings
    assert np.isnan(res.T)
    assert not np.isinf(res.T)
    assert np.isnan(res.p_value)
    assert np.isnan(res.T_if)
    assert not np.isinf(res.T_if)
    assert np.isnan(res.p_value_if)


def test_cr2_singular_cluster_and_rt_insufficient_arm_size() -> None:
    # Respondent 0 holds all N1 = 2 treated observations => K_0 == N1 violates E_CR2
    df_sing = pd.DataFrame(
        {
            "respondent": [0, 0, 1, 1, 2, 2],
            "round": [1, 2, 1, 2, 1, 2],
            "treatment": [1, 1, 0, 0, 0, 0],
            "outcome": [3.0, 4.0, 1.0, 2.0, 1.5, 0.5],
        }
    )
    r_cr2 = estimate_cr2(df_sing)
    assert "cr2_singular_cluster" in r_cr2.warnings
    assert np.isnan(r_cr2.V_cr2)
    assert np.isnan(r_cr2.C_cr2)

    # Round 1 has only 1 treated observation => RT requires N_1j >= 2
    r_rt = estimate_round_by_treatment(df_sing)
    assert "insufficient_round_arm_size" in r_rt.warnings
    assert np.isnan(r_rt.tau_hat)


def test_singular_design_in_factorial_returns_nan_with_flag() -> None:
    df = _valid_df()
    df["dup_col"] = df["treatment"]
    res = estimate_factorial(df, attributes=["treatment", "dup_col"], pre_encoded=True)
    assert "singular_design" in res.warnings
    assert np.all(np.isnan(res.beta_hat))
    assert np.all(np.isnan(res.table["estimate"].to_numpy()))


def test_rfe_zero_within_round_variation() -> None:
    df = _valid_df()
    # Every respondent treated in round 1, control in round 2 => D_tilde == 0
    df["treatment"] = [1, 0, 1, 0, 1, 0, 1, 0]
    res = estimate_round_fe(df)
    assert "zero_within_round_variation" in res.warnings
    assert np.isnan(res.tau_hat)


def test_respondent_fe_zero_within_variation() -> None:
    df = _valid_df()
    # Every respondent is mono-arm (all 0 or all 1) => sum A_i == 0
    df["treatment"] = [1, 1, 0, 0, 1, 1, 0, 0]
    res = estimate_respondent_fe(df)
    assert res.status == "zero_within_variation"
    assert res.N_drop == 4
    assert res.pi_0_hat == 1.0
    assert np.isnan(res.tau_hat_fe)
