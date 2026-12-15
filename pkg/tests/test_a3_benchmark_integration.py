"""Isolated integration tests checking `clustered_errors` against A3's published
numeric benchmark CSV truth tables under `sim/results/` and frozen `theory/spec.md`
(v1.2) identities.

STRICT A6 ISOLATION:
- Reads ONLY published CSV truth tables under `sim/results/`.
- Never imports, reads, or references any `sim/*.py`, `sim/*.R`, `theory/results.tex`,
  or `redteam/` source files.
"""

from __future__ import annotations

import ast
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from clustered_errors import (
    diagnose_carryover,
    estimate_covariate_adjusted,
    estimate_cr2,
    estimate_factorial,
    estimate_forced_choice,
    estimate_pate,
    estimate_respondent_fe,
    estimate_round_by_treatment,
    estimate_round_fe,
    estimate_sate,
    estimate_stratum_conditional,
    estimate_two_arm,
    estimate_weighted,
)

REPO_ROOT = Path(__file__).resolve().parents[2]
PKG_ROOT = Path(__file__).resolve().parents[1]
SIM_RESULTS_DIR = REPO_ROOT / "sim" / "results"

requires_a3_results = pytest.mark.skipif(
    not SIM_RESULTS_DIR.is_dir(),
    reason="Published A3 benchmark CSVs (sim/results/) not present in standalone package checkout.",
)


# ---------------------------------------------------------------------------
# Lightweight deterministic DGP helpers constructed solely from theory/spec.md
# ---------------------------------------------------------------------------


def _make_two_arm_df(
    rng: np.random.Generator,
    *,
    N: int,
    J: int,
    p: float = 0.5,
    rho_eps: float = 0.5,
    sigma_tau: float = 0.0,
    sigma_eta: float = 0.0,
    center_eta: bool = False,
    tau_mean: float = 0.5,
    dist: str = "normal",
    corr_alpha_tau: float = 0.0,
    q: float = 0.0,
) -> tuple[pd.DataFrame, float]:
    """Generate a balanced repeated-measures two-arm dataset per spec.md §1.

    Returns ``(df, target_tau)`` where ``target_tau`` is the PATE (``tau_mean``)
    when ``q == 0`` or the finite-population target ``q * mean(tau_i) + (1 - q) * tau_mean``
    (exact SATE ``mean(tau_i)`` at ``q == 1``) for finite-population sampling share ``q``.
    """
    z_alpha = rng.standard_normal(N)
    if sigma_tau == 0.0:
        tau_i = np.full(N, tau_mean, dtype=np.float64)
        alpha_i = np.sqrt(rho_eps) * z_alpha
    else:
        if dist == "normal":
            z_ind = rng.standard_normal(N)
            z_tau = corr_alpha_tau * z_alpha + np.sqrt(max(1.0 - corr_alpha_tau**2, 0.0)) * z_ind
        elif dist == "two_point":
            z_tau = rng.choice([-1.0, 1.0], size=N)
        elif dist == "skewed":
            # Standardized centered chi-square(2): mean 0, variance 1, right-skewed
            z_tau = (rng.chisquare(df=2.0, size=N) - 2.0) / 2.0
        else:
            raise ValueError(f"Unsupported dist={dist!r}")
        tau_i = tau_mean + sigma_tau * z_tau
        alpha_i = np.sqrt(rho_eps) * z_alpha

    # Finite-population target tau_M when sampling fraction q in [0, 1]
    if q == 0.0:
        target_tau = tau_mean
    elif q == 1.0:
        target_tau = float(np.mean(tau_i))
    else:
        # Unsampled superpopulation component of size M - N with M = round(N / q)
        M = max(int(round(N / q)), N)
        n_unsampled = M - N
        if n_unsampled == 0 or sigma_tau == 0.0:
            target_tau = float(np.mean(tau_i))
        else:
            tau_unsamp = tau_mean + sigma_tau * rng.standard_normal(n_unsampled)
            target_tau = float((np.sum(tau_i) + np.sum(tau_unsamp)) / M)

    D = (rng.random((N, J)) < p).astype(np.float64)
    eps = np.sqrt(max(1.0 - rho_eps, 0.0)) * rng.standard_normal((N, J))
    if sigma_eta > 0.0:
        eta = sigma_eta * rng.standard_normal((N, J))
        if center_eta:
            eta = eta - eta.mean(axis=1, keepdims=True)
    else:
        eta = 0.0
    Y = alpha_i[:, None] + (tau_i[:, None] + eta) * D + eps

    resp_col = np.repeat(np.arange(N, dtype=np.int64), J)
    round_col = np.tile(np.arange(1, J + 1, dtype=np.int64), N)
    df = pd.DataFrame(
        {
            "respondent": resp_col,
            "round": round_col,
            "treatment": D.ravel(),
            "outcome": Y.ravel(),
        }
    )
    return df, target_tau


def _prop_se(p_hat: float, n: int) -> float:
    p_c = min(max(p_hat, 1.0 / (2.0 * n)), 1.0 - 1.0 / (2.0 * n))
    return float(np.sqrt(p_c * (1.0 - p_c) / n))


def _load_csv(name: str) -> pd.DataFrame:
    path = SIM_RESULTS_DIR / name
    assert path.is_file(), f"Expected published A3 benchmark table {path}"
    return pd.read_csv(path)


# ---------------------------------------------------------------------------
# 1. Strict A6 isolation audit
# ---------------------------------------------------------------------------


def test_isolation_no_sim_or_redteam_imports() -> None:
    """Verify neither `pkg/clustered_errors/` nor `pkg/tests/` imports `sim` or `redteam`."""
    forbidden_roots = {"sim", "redteam"}
    py_files = sorted(
        list((PKG_ROOT / "clustered_errors").rglob("*.py"))
        + list((PKG_ROOT / "tests").rglob("*.py"))
    )
    assert len(py_files) >= 5
    for path in py_files:
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    root = alias.name.split(".")[0]
                    assert root not in forbidden_roots, f"Forbidden import {alias.name} in {path}"
            elif isinstance(node, ast.ImportFrom) and node.module:
                root = node.module.split(".")[0]
                assert root not in forbidden_roots, f"Forbidden import from {node.module} in {path}"


# ---------------------------------------------------------------------------
# 2. Ledger reproduction truth table (Findings F1-F6)
# ---------------------------------------------------------------------------


@requires_a3_results
def test_ledger_repro_f1_f2_f3_f4_f6() -> None:
    """Compare `estimate_two_arm` / `estimate_pate` against `sim/results/ledger_repro.csv`."""
    ledger = _load_csv("ledger_repro.csv")
    rng = np.random.default_rng(20260601)

    # F1: Constant effect (sigma_tau=0, rho_eps=0.5, N=500, J=5)
    row_f1 = ledger.loc[ledger["label"] == "const_rho0.5_J5"].iloc[0]
    R = 160
    cov_hc2, cov_c2, sig2s, rejs_t, rejs_if = [], [], [], [], []
    for _ in range(R):
        df, target = _make_two_arm_df(
            rng, N=int(row_f1["N"]), J=int(row_f1["J"]), p=float(row_f1["p"]),
            rho_eps=float(row_f1["rho_eps"]), sigma_tau=0.0,
        )
        res = estimate_pate(df)
        cov_hc2.append(res.ci_hc2[0] <= target <= res.ci_hc2[1])
        cov_c2.append(res.ci_q[0] <= target <= res.ci_q[1])
        sig2s.append(res.sigma_tau_sq_hat)
        rejs_t.append(res.p_value < 0.05)
        rejs_if.append(res.p_value_if < 0.05)

    mean_sig2 = float(np.mean(sig2s))
    se_sig2 = float(np.std(sig2s, ddof=1) / np.sqrt(R))
    frac_neg = float(np.mean(np.array(sig2s) < 0.0))
    assert abs(float(np.mean(cov_hc2)) - float(row_f1["cov_hc2"])) < 4.0 * np.hypot(_prop_se(float(row_f1["cov_hc2"]), R), float(row_f1["cov_hc2_mcse"]))
    assert abs(float(np.mean(cov_c2)) - float(row_f1["cov_c2"])) < 4.0 * np.hypot(_prop_se(float(row_f1["cov_c2"]), R), float(row_f1["cov_c2_mcse"]))
    assert abs(mean_sig2 - float(row_f1["mean_sigma_tau_sq"])) < 4.0 * np.hypot(se_sig2, float(row_f1["mcse_sigma_tau_sq"]))
    assert abs(frac_neg - float(row_f1["frac_neg_sigma_tau_sq"])) < 4.0 * np.hypot(_prop_se(float(row_f1["frac_neg_sigma_tau_sq"]), R), float(row_f1["frac_neg_mcse"]))
    assert float(np.mean(rejs_t)) <= 0.05 + 4.0 * _prop_se(0.05, R)
    assert float(np.mean(rejs_if)) <= 0.05 + 4.0 * _prop_se(0.05, R)

    # F2: Heterogeneous collapse of HC2 vs C2/C3 restoration (sigma_tau=1.0, N=500, J=20)
    row_f2 = ledger.loc[ledger["label"] == "het_sig1.0_J20"].iloc[0]
    R_f2 = 120
    cov_hc2_f2, cov_c2_f2, sig2_f2, rej_f2 = [], [], [], []
    for _ in range(R_f2):
        df, target = _make_two_arm_df(
            rng, N=int(row_f2["N"]), J=int(row_f2["J"]), p=float(row_f2["p"]),
            rho_eps=float(row_f2["rho_eps"]), sigma_tau=float(row_f2["sigma_tau"]),
        )
        res = estimate_pate(df)
        cov_hc2_f2.append(res.ci_hc2[0] <= target <= res.ci_hc2[1])
        cov_c2_f2.append(res.ci_q[0] <= target <= res.ci_q[1])
        sig2_f2.append(res.sigma_tau_sq_hat)
        rej_f2.append(res.p_value < 0.05)

    assert abs(float(np.mean(cov_hc2_f2)) - float(row_f2["cov_hc2"])) < 4.0 * np.hypot(_prop_se(float(row_f2["cov_hc2"]), R_f2), float(row_f2["cov_hc2_mcse"]))
    assert float(np.mean(cov_hc2_f2)) < 0.78  # HC2 collapses sharply
    assert abs(float(np.mean(cov_c2_f2)) - float(row_f2["cov_c2"])) < 4.0 * np.hypot(_prop_se(float(row_f2["cov_c2"]), R_f2), float(row_f2["cov_c2_mcse"]))
    assert abs(float(np.mean(sig2_f2)) - float(row_f2["mean_sigma_tau_sq"])) < 4.0 * np.hypot(float(np.std(sig2_f2, ddof=1) / np.sqrt(R_f2)), float(row_f2["mcse_sigma_tau_sq"]))
    assert float(np.mean(rej_f2)) == 1.0

    # F3: rho_eps invariance across rho in {0.1, 0.9} at N=500, J=10, sigma_tau=0.5
    R_f3 = 100
    for lbl in ("rho_invar_rho0.1", "rho_invar_rho0.9"):
        row = ledger.loc[ledger["label"] == lbl].iloc[0]
        vals = []
        c_vals = []
        for _ in range(R_f3):
            df, _ = _make_two_arm_df(
                rng, N=int(row["N"]), J=int(row["J"]), p=float(row["p"]),
                rho_eps=float(row["rho_eps"]), sigma_tau=float(row["sigma_tau"]),
            )
            res = estimate_two_arm(df, q=0.0)
            vals.append(res.sigma_tau_sq_hat)
            c_vals.append(res.C)
        se_v = float(np.std(vals, ddof=1) / np.sqrt(R_f3))
        assert abs(float(np.mean(vals)) - float(row["mean_sigma_tau_sq"])) < 4.0 * np.hypot(se_v, float(row["mcse_sigma_tau_sq"]))
        assert np.isclose(float(np.mean(c_vals)), float(row["mean_C"]), rtol=0.15)

    # F4 & F6 power: moderate heterogeneity (sigma_tau=0.25, N=500, J=5 & J=10, rho_eps=0.5)
    for lbl in ("est_sig0.25_J5", "power_N500_J10_rho0.5"):
        row = ledger.loc[ledger["label"] == lbl].iloc[0]
        R_p = 160
        sig2s_p, rejs_p, rejs_if_p = [], [], []
        for _ in range(R_p):
            df, _ = _make_two_arm_df(
                rng, N=int(row["N"]), J=int(row["J"]), p=float(row["p"]),
                rho_eps=float(row["rho_eps"]), sigma_tau=float(row["sigma_tau"]),
            )
            res = estimate_two_arm(df, q=0.0)
            sig2s_p.append(res.sigma_tau_sq_hat)
            rejs_p.append(res.p_value < 0.05)
            rejs_if_p.append(res.p_value_if < 0.05)
        se_m = float(np.std(sig2s_p, ddof=1) / np.sqrt(R_p))
        assert abs(float(np.mean(sig2s_p)) - float(row["mean_sigma_tau_sq"])) < 4.5 * np.hypot(se_m, float(row["mcse_sigma_tau_sq"]))
        assert abs(float(np.mean(rejs_p)) - float(row["rej_T"])) < 4.5 * np.hypot(_prop_se(float(row["rej_T"]), R_p), float(row["rej_T_mcse"]))
        assert abs(float(np.mean(rejs_if_p)) - float(row["rej_T_if"])) < 4.5 * np.hypot(_prop_se(float(row["rej_T_if"]), R_p), float(row["rej_T_if_mcse"]))


@requires_a3_results
def test_ledger_repro_f5_q_grid_via_variance_at() -> None:
    """Verify F5 finite-population q-grid using single-fit `ci_at(q, sharp=...)` & `estimate_sate`."""
    ledger = _load_csv("ledger_repro.csv")
    rng = np.random.default_rng(20260602)
    q_grid = [0.05, 0.25, 0.5, 0.75, 1.0]
    R = 160

    cov_c2 = {q: [] for q in q_grid}
    cov_c3 = {q: [] for q in q_grid}
    cov_cr0 = {q: [] for q in q_grid}

    for _ in range(R):
        # Generate one respondent sample (N=500, J=10, sigma_tau=0.5, rho_eps=0.5)
        df, sate_tau = _make_two_arm_df(
            rng, N=500, J=10, p=0.5, rho_eps=0.5, sigma_tau=0.5, q=1.0
        )
        res = estimate_two_arm(df, q=0.0)
        res_sate = estimate_sate(df)
        assert np.isclose(res.variance_at(1.0, sharp=True), res_sate.V_sharp_q, rtol=1e-12, atol=1e-15)
        assert np.isclose(res.variance_at(1.0, sharp=False), res_sate.V_q, rtol=1e-12, atol=1e-15)

        for q in q_grid:
            if q == 1.0:
                target_q = sate_tau
            else:
                M = int(round(500 / q))
                n_uns = M - 500
                tau_uns = 0.5 + 0.5 * rng.standard_normal(n_uns)
                target_q = (500 * sate_tau + float(np.sum(tau_uns))) / M

            ci2 = res.ci_at(q, sharp=False)
            ci3 = res.ci_at(q, sharp=True)
            cov_c2[q].append(ci2[0] <= target_q <= ci2[1])
            cov_c3[q].append(ci3[0] <= target_q <= ci3[1])
            cov_cr0[q].append(res.ci_cr0[0] <= target_q <= res.ci_cr0[1])

    for q in q_grid:
        lbl = f"q{q}_J10_no_noise"
        row = ledger.loc[ledger["label"] == lbl].iloc[0]
        assert abs(float(np.mean(cov_c2[q])) - float(row["cov_c2"])) < 4.0 * np.hypot(_prop_se(float(row["cov_c2"]), R), float(row["cov_c2_mcse"]))
        assert abs(float(np.mean(cov_c3[q])) - float(row["cov_c3"])) < 4.0 * np.hypot(_prop_se(float(row["cov_c3"]), R), float(row["cov_c3_mcse"]))
        assert abs(float(np.mean(cov_cr0[q])) - float(row["cov_cr0"])) < 4.0 * np.hypot(_prop_se(float(row["cov_cr0"]), R), float(row["cov_cr0_mcse"]))

    # Confirm CR0 strictly over-covers at SATE (q=1) relative to C3 sharp
    assert float(np.mean(cov_cr0[1.0])) >= float(np.mean(cov_c3[1.0]))


# ---------------------------------------------------------------------------
# 3. Validation grid & correlated (alpha_i, tau_i) IF SE benchmarks
# ---------------------------------------------------------------------------


@requires_a3_results
def test_validation_grid_and_corr_if_benchmarks() -> None:
    """Verify imbalanced p=0.2, J=2, non-normal tau_i, and correlated (alpha_i, tau_i) IF SEs."""
    vgrid = _load_csv("validation_grid.csv")
    vcorr = _load_csv("validation_corr_if.csv")
    rng = np.random.default_rng(20260603)

    # Part A: Imbalanced p=0.2, J=2, N=200, sigma_tau=0.5 across normal, skewed, two_point
    R_dist = 180
    for dist in ("normal", "skewed", "two_point"):
        row = vgrid[
            (vgrid["N"] == 200)
            & (vgrid["J"] == 2)
            & (vgrid["p"] == 0.2)
            & (vgrid["q"] == 0.0)
            & (vgrid["sigma_tau"] == 0.5)
            & (vgrid["dist"] == dist)
        ].iloc[0]

        v_c2s, v_c3s, v_lins, cov_c2s, sig2s = [], [], [], [], []
        for _ in range(R_dist):
            df, target = _make_two_arm_df(
                rng, N=200, J=2, p=0.2, rho_eps=0.5, sigma_tau=0.5, dist=dist
            )
            res = estimate_two_arm(df, q=0.0)
            v_c2s.append(res.V_q)
            v_c3s.append(res.V_sharp_q)
            v_lins.append(res.V_lin_q)
            cov_c2s.append(res.ci_q[0] <= target <= res.ci_q[1])
            sig2s.append(res.sigma_tau_sq_hat)

        assert min(v_c2s) > 0.0 and min(v_c3s) > 0.0 and min(v_lins) > 0.0
        assert float(row["min_V_c2"]) > 0.0 and float(row["min_V_c3"]) > 0.0
        assert np.isclose(float(np.mean(v_c2s)), float(row["mean_V_c2"]), rtol=0.10)
        assert abs(float(np.mean(cov_c2s)) - float(row["cov_c2"])) < 4.0 * np.hypot(_prop_se(float(row["cov_c2"]), R_dist), float(row["cov_c2_mcse"]))
        se_sig2 = float(np.std(sig2s, ddof=1) / np.sqrt(R_dist))
        assert abs(float(np.mean(sig2s)) - float(row["mean_sigma_tau_sq"])) < 4.0 * np.hypot(se_sig2, float(row["mcse_sigma_tau_sq"]))

    # Part B: Correlated (alpha_i, tau_i) at corr=0.7, N=500, J=5, p=0.2, sigma_tau=0.5
    row_c = vcorr[
        (vcorr["N"] == 500)
        & (vcorr["J"] == 5)
        & (vcorr["p"] == 0.2)
        & (vcorr["q"] == 0.0)
        & (vcorr["sigma_tau"] == 0.5)
        & (vcorr["corr_alpha_tau"] == 0.7)
    ].iloc[0]

    R_corr = 200
    sig2_c, se_if_c, cov_if_c, rej_if_c = [], [], [], []
    for _ in range(R_corr):
        df, _ = _make_two_arm_df(
            rng, N=500, J=5, p=0.2, rho_eps=0.5, sigma_tau=0.5, corr_alpha_tau=0.7
        )
        res = estimate_two_arm(df, q=0.0)
        sig2_c.append(res.sigma_tau_sq_hat)
        se_if_c.append(res.se_sigma_tau_sq_if)
        cov_if_c.append(res.ci_sigma_tau_sq[0] <= 0.25 <= res.ci_sigma_tau_sq[1])
        rej_if_c.append(res.p_value_if < 0.05)

    emp_sd = float(np.std(sig2_c, ddof=1))
    mean_se_if = float(np.mean(se_if_c))
    # IF SE must closely track empirical SD and published sd_sigma_tau_sq
    assert np.isclose(mean_se_if, float(row_c["sd_sigma_tau_sq"]), rtol=0.15)
    assert np.isclose(mean_se_if, emp_sd, rtol=0.20)
    assert abs(float(np.mean(cov_if_c)) - float(row_c["cov_sig_if"])) < 4.0 * np.hypot(_prop_se(float(row_c["cov_sig_if"]), R_corr), float(row_c["cov_sig_if_mcse"]))
    assert abs(float(np.mean(rej_if_c)) - float(row_c["rej_T_if"])) < 4.0 * np.hypot(_prop_se(float(row_c["rej_T_if"]), R_corr), float(row_c["rej_T_if_mcse"]))


# ---------------------------------------------------------------------------
# 4. Bootstrap & Abadie CCV benchmarks
# ---------------------------------------------------------------------------


@requires_a3_results
def test_bootstrap_and_ccv_benchmarks() -> None:
    """Verify `se_sigma_tau_sq_if` vs cluster bootstrap and `V_sharp_q` vs `benchmarks_ccv_boot.csv`."""
    bench = _load_csv("benchmarks_ccv_boot.csv")
    rng = np.random.default_rng(20260604)

    # Part A: Analytical IF SE vs respondent-cluster pairs bootstrap (N=500, J=5, p=0.2, sigma_tau=0.5, corr=0.7)
    row_boot = bench[
        (bench["benchmark"] == "cluster_bootstrap")
        & (bench["N"] == 500)
        & (bench["J"] == 5)
        & (bench["p"] == 0.2)
        & (bench["sigma_tau"] == 0.5)
        & (bench["corr_alpha_tau"] == 0.7)
    ].iloc[0]

    ratios = []
    B = 80
    for _ in range(6):
        df, _ = _make_two_arm_df(
            rng, N=500, J=5, p=0.2, rho_eps=0.5, sigma_tau=0.5, corr_alpha_tau=0.7
        )
        res = estimate_two_arm(df, q=0.0)
        # Cluster pairs bootstrap over respondents 0..N-1
        D_mat = df["treatment"].to_numpy().reshape(500, 5)
        Y_mat = df["outcome"].to_numpy().reshape(500, 5)
        boot_sig2 = np.empty(B, dtype=np.float64)
        resp_base = np.repeat(np.arange(500, dtype=np.int64), 5)
        round_base = np.tile(np.arange(1, 6, dtype=np.int64), 500)
        for b in range(B):
            idx = rng.integers(0, 500, size=500)
            df_b = pd.DataFrame(
                {
                    "respondent": resp_base,
                    "round": round_base,
                    "treatment": D_mat[idx].ravel(),
                    "outcome": Y_mat[idx].ravel(),
                }
            )
            boot_sig2[b] = estimate_two_arm(df_b, q=0.0).sigma_tau_sq_hat
        se_boot = float(np.std(boot_sig2, ddof=1))
        ratios.append(res.se_sigma_tau_sq_if / se_boot)

    mean_ratio = float(np.mean(ratios))
    assert np.isclose(mean_ratio, float(row_boot["ratio_se_if_to_boot"]), rtol=0.10)

    # Part B: Finite-population SATE sharpening vs Abadie CCV cell (N=500, J=5, p=0.5, q=1.0, sigma_tau=1.0)
    row_ccv = bench[
        (bench["benchmark"] == "abadie_ccv")
        & (bench["N"] == 500)
        & (bench["J"] == 5)
        & (bench["p"] == 0.5)
        & (bench["q"] == 1.0)
        & (bench["sigma_tau"] == 1.0)
    ].iloc[0]

    R_ccv = 120
    v_c2s, v_c3s, cov_c3s = [], [], []
    for _ in range(R_ccv):
        df, sate = _make_two_arm_df(
            rng, N=500, J=5, p=0.5, rho_eps=0.5, sigma_tau=1.0, q=1.0
        )
        res = estimate_sate(df)
        v_c2s.append(res.V_q)
        v_c3s.append(res.V_sharp_q)
        cov_c3s.append(res.ci_sharp_q[0] <= sate <= res.ci_sharp_q[1])

    assert np.isclose(float(np.mean(v_c2s)), float(row_ccv["mean_V_c2"]), rtol=0.08)
    assert np.isclose(float(np.mean(v_c3s)), float(row_ccv["mean_V_c3"]), rtol=0.08)
    # C3 sharp strictly smaller than conservative C2 and Abadie CCV comparator at q=1
    assert float(np.mean(v_c3s)) < float(np.mean(v_c2s)) < float(row_ccv["mean_V_comp"])
    assert abs(float(np.mean(cov_c3s)) - float(row_ccv["cov_c3"])) < 4.0 * np.hypot(_prop_se(float(row_ccv["cov_c3"]), R_ccv), float(row_ccv["cov_c3_mcse"]))


# ---------------------------------------------------------------------------
# 5. Conjoint: multi-attribute, forced-choice K>=2, and restricted designs
# ---------------------------------------------------------------------------


@requires_a3_results
def test_conjoint_forced_choice_and_restricted_benchmarks() -> None:
    """Verify `estimate_forced_choice`, `estimate_factorial`, and `estimate_stratum_conditional`
    against `sim/results/conjoint_grid.csv`."""
    cgrid = _load_csv("conjoint_grid.csv")
    rng = np.random.default_rng(20260605)

    # Part A: Forced-choice constant effect (tau = 0.24) binary (K=2) and continuous (K=2, K=3)
    # spec.md §2.2 predicts naive profile-level gap bias:
    #   binary:     -(K - 1) * tau^2 / (K * N * T)  => scaled by K*N*T gives -(K-1)*0.0576
    #   continuous: +tau^2 / (K * (K - 1) * N * T)  => scaled by K*N*T gives +0.0576 / (K-1)
    tau_const = 0.24
    N_fc, T_fc = 500, 5
    R_fc = 80

    # A1: Binary forced-choice K=2 (sum_k Y_{itk} = 1)
    row_bin_ct = cgrid[(cgrid["scenario"] == "fc_const_binary_K2_T5") & (cgrid["method"] == "cross_task")].iloc[0]
    row_bin_nv = cgrid[(cgrid["scenario"] == "fc_const_binary_K2_T5") & (cgrid["method"] == "naive_profile")].iloc[0]
    resp_k2 = np.repeat(np.arange(N_fc, dtype=np.int64), T_fc * 2)
    task_k2 = np.tile(np.repeat(np.arange(1, T_fc + 1, dtype=np.int64), 2), N_fc)
    prof_k2 = np.tile(np.array([1, 2], dtype=np.int64), N_fc * T_fc)

    sig2_ct_bin, scaled_naive_bin, rej_bin = [], [], []
    for _ in range(R_fc):
        D = (rng.random((N_fc, T_fc, 2)) < 0.5).astype(np.float64)
        # Choice probability linear in D_1 - D_2: P(Y_1=1) = 0.5 + tau_const * (D_1 - D_2)
        p1 = 0.5 + tau_const * (D[:, :, 0] - D[:, :, 1])
        y1 = (rng.random((N_fc, T_fc)) < p1).astype(np.float64)
        Y = np.stack([y1, 1.0 - y1], axis=-1)
        df = pd.DataFrame(
            {"respondent": resp_k2, "task": task_k2, "profile": prof_k2, "treatment": D.ravel(), "outcome": Y.ravel()}
        )
        fc = estimate_forced_choice(df, treatment="treatment", include_diagnostic_naive=True)
        row_t = fc.table.iloc[0]
        sig2_ct_bin.append(float(row_t["sigma_tau_task_sq_hat"]))
        # Scaled naive gap (K * N * T * C_naive) matches offdiag_cov01_mean in conjoint_grid.csv
        scaled_naive_bin.append(2 * N_fc * T_fc * float(row_t["C_naive_diagnostic"]))
        rej_bin.append(float(row_t["p_value_cross"]) < 0.05)

    assert abs(float(np.mean(sig2_ct_bin))) < 4.0 * float(np.std(sig2_ct_bin, ddof=1) / np.sqrt(R_fc))
    assert float(np.mean(rej_bin)) <= 0.05 + 4.0 * _prop_se(0.05, R_fc)
    # Naive profile-level gap is strictly negative and matches -0.0576 in conjoint_grid.csv
    assert float(np.mean(scaled_naive_bin)) < -0.03
    assert np.isclose(float(np.mean(scaled_naive_bin)), float(row_bin_nv["offdiag_cov01_true"]), atol=0.015)
    assert abs(float(row_bin_ct["mean_sigma_tau_sq"])) < 0.005

    # A2: Continuous zero-sum forced-choice K=2 and K=3
    for K_val, scen in ((2, "fc_const_continuous_K2_T5"), (3, "fc_const_continuous_K3_T5")):
        row_nv = cgrid[(cgrid["scenario"] == scen) & (cgrid["method"] == "naive_profile")].iloc[0]
        resp_k = np.repeat(np.arange(N_fc, dtype=np.int64), T_fc * K_val)
        task_k = np.tile(np.repeat(np.arange(1, T_fc + 1, dtype=np.int64), K_val), N_fc)
        prof_k = np.tile(np.arange(1, K_val + 1, dtype=np.int64), N_fc * T_fc)
        sig2_ct_c, scaled_nv_c = [], []
        for _ in range(R_fc):
            D = (rng.random((N_fc, T_fc, K_val)) < 0.5).astype(np.float64)
            eps = rng.standard_normal((N_fc, T_fc, K_val)) * 0.25
            # Zero-sum continuous task outcome with exact marginal AMCE = tau_const:
            # Cov(D_a, (K/(K-1))*(D_a - D_bar)) / Var(D_a) = 1, and sum_a Y_{it,a} = 1
            Y = (
                (1.0 / K_val)
                + (K_val / (K_val - 1.0)) * tau_const * (D - D.mean(axis=-1, keepdims=True))
                + (eps - eps.mean(axis=-1, keepdims=True))
            )
            df = pd.DataFrame(
                {"respondent": resp_k, "task": task_k, "profile": prof_k, "treatment": D.ravel(), "outcome": Y.ravel()}
            )
            fc = estimate_forced_choice(df, treatment="treatment", include_diagnostic_naive=True)
            row_t = fc.table.iloc[0]
            sig2_ct_c.append(float(row_t["sigma_tau_task_sq_hat"]))
            scaled_nv_c.append(K_val * N_fc * T_fc * float(row_t["C_naive_diagnostic"]))
        assert abs(float(np.mean(sig2_ct_c))) < 4.5 * float(np.std(sig2_ct_c, ddof=1) / np.sqrt(R_fc))
        # Naive profile-level gap is strictly positive and matches +tau^2/(K-1) in conjoint_grid.csv
        assert float(np.mean(scaled_nv_c)) > 0.015
        assert np.isclose(float(np.mean(scaled_nv_c)), float(row_nv["offdiag_cov01_true"]), atol=0.01)

    # Part B: Multi-attribute factorial diagonal & off-diagonal Sigma_tau_hat (multi_attr_J5)
    row_m1 = cgrid[(cgrid["scenario"] == "multi_attr_J5") & (cgrid["attribute"] == "attr1_L2_het") & (cgrid["q"] == 0.0)].iloc[0]
    cov_true = float(row_m1["offdiag_cov01_true"])  # 0.15
    var_true = float(row_m1["true_sigma_tau_sq"])   # 0.25
    N_ma, J_ma = 500, 5
    R_ma = 100
    cov_chol = np.linalg.cholesky(np.array([[var_true, cov_true], [cov_true, var_true]]))
    resp_ma = np.repeat(np.arange(N_ma, dtype=np.int64), J_ma)
    round_ma = np.tile(np.arange(1, J_ma + 1, dtype=np.int64), N_ma)
    diag0, offdiag01 = [], []
    for _ in range(R_ma):
        b_i = rng.standard_normal((N_ma, 2)) @ cov_chol.T
        a1 = (rng.random((N_ma, J_ma)) < 0.5).astype(np.float64)
        a2 = (rng.random((N_ma, J_ma)) < 0.5).astype(np.float64)
        alpha_i = np.sqrt(0.5) * rng.standard_normal((N_ma, 1))
        eps = np.sqrt(0.5) * rng.standard_normal((N_ma, J_ma))
        Y = alpha_i + (0.5 + b_i[:, 0:1]) * a1 + (0.3 + b_i[:, 1:2]) * a2 + eps
        df = pd.DataFrame(
            {"respondent": resp_ma, "round": round_ma, "a1": a1.ravel(), "a2": a2.ravel(), "outcome": Y.ravel()}
        )
        res = estimate_factorial(df, attributes=["a1", "a2"], pre_encoded=True, q=0.0)
        diag0.append(float(res.Sigma_tau_hat[0, 0]))
        offdiag01.append(float(res.Sigma_tau_hat[0, 1]))
    assert abs(float(np.mean(diag0)) - float(row_m1["mean_sigma_tau_sq"])) < 4.0 * np.hypot(float(np.std(diag0, ddof=1) / np.sqrt(R_ma)), float(row_m1["mcse_sigma_tau_sq"]))
    assert abs(float(np.mean(offdiag01)) - float(row_m1["offdiag_cov01_mean"])) < 4.0 * np.hypot(float(np.std(offdiag01, ddof=1) / np.sqrt(R_ma)), float(row_m1["offdiag_cov01_mcse"]))

    # Part C: Restricted conjoint with prohibited combination (restricted_prohibited)
    row_rp_nv = cgrid[(cgrid["scenario"] == "restricted_prohibited") & (cgrid["method"] == "naive_ols") & (cgrid["q"] == 0.0)].iloc[0]
    row_rp_st = cgrid[(cgrid["scenario"] == "restricted_prohibited") & (cgrid["method"] == "stratum_combined") & (cgrid["q"] == 0.0)].iloc[0]
    # Allowed (A1, S) cells: S in {0, 1} have full support A1 in {0, 1}; S=2 prohibits A1=1 (only A1=0 allowed)
    # Common-support target: S in {0, 1} with weights {0: 0.5, 1: 0.5}
    N_rp, J_rp = 500, 10
    R_rp = 100
    resp_rp = np.repeat(np.arange(N_rp, dtype=np.int64), J_rp)
    round_rp = np.tile(np.arange(1, J_rp + 1, dtype=np.int64), N_rp)
    nv_biases, st_biases, st_covs, st_sig2s = [], [], [], []
    true_amce_r0 = 0.5
    for _ in range(R_rp):
        # Sample valid cells uniformly over the 5 allowed (A1, S) cells:
        # (0,0), (1,0), (0,1), (1,1), (0,2)
        cell = rng.integers(0, 5, size=(N_rp, J_rp))
        a1 = ((cell == 1) | (cell == 3)).astype(np.float64)
        stratum = np.where(cell <= 1, 0, np.where(cell <= 3, 1, 2))
        tau_i = true_amce_r0 + 0.5 * rng.standard_normal((N_rp, 1))
        # Large shift in prohibited stratum S=2 biases naive OLS on A1 alone
        s_shift = np.where(stratum == 2, 1.3, 0.0)
        alpha_i = np.sqrt(0.5) * rng.standard_normal((N_rp, 1))
        eps = np.sqrt(0.5) * rng.standard_normal((N_rp, J_rp))
        Y = alpha_i + s_shift + tau_i * a1 + eps
        df = pd.DataFrame(
            {"respondent": resp_rp, "round": round_rp, "a1": a1.ravel(), "stratum": stratum.ravel(), "outcome": Y.ravel()}
        )
        res_nv = estimate_factorial(df, attributes=["a1"], pre_encoded=True, q=0.0)
        res_st = estimate_stratum_conditional(
            df, attributes=["a1"], stratum="stratum", stratum_weights={0: 0.5, 1: 0.5}, pre_encoded=True, q=0.0
        )
        nv_biases.append(float(res_nv.table.loc["a1", "estimate"]) - true_amce_r0)
        st_row = res_st.table.loc["a1"]
        st_biases.append(float(st_row["estimate"]) - true_amce_r0)
        st_covs.append(float(st_row["ci_q_low"]) <= true_amce_r0 <= float(st_row["ci_q_high"]))
        st_sig2s.append(float(st_row["sigma_tau_sq_hat"]))

    # Naive OLS is severely biased (~ -0.433) matching restricted_prohibited naive_ols
    assert np.isclose(float(np.mean(nv_biases)), float(row_rp_nv["beta_bias"]), atol=0.04)
    # Stratum-conditional is unbiased, hits nominal coverage, and recovers sigma_tau^2 = 0.25
    assert abs(float(np.mean(st_biases))) < 0.03
    assert abs(float(np.mean(st_covs)) - float(row_rp_st["cov_c2"])) < 4.0 * np.hypot(_prop_se(float(row_rp_st["cov_c2"]), R_rp), float(row_rp_st["cov_c2_mcse"]))
    assert abs(float(np.mean(st_sig2s)) - float(row_rp_st["mean_sigma_tau_sq"])) < 4.0 * np.hypot(float(np.std(st_sig2s, ddof=1) / np.sqrt(R_rp)), float(row_rp_st["mcse_sigma_tau_sq"]))


# ---------------------------------------------------------------------------
# 6. Stress tests: round effects (RFE/RT) and respondent FE (J=2 guard & Remark 7)
# ---------------------------------------------------------------------------


@requires_a3_results
def test_stress_round_effects_and_respondent_fe() -> None:
    """Verify `estimate_round_fe`, `estimate_round_by_treatment`, and `estimate_respondent_fe`
    against `sim/results/stress_tests.csv`."""
    stress = _load_csv("stress_tests.csv")
    rng = np.random.default_rng(20260606)

    # Part A: Round-varying effects delta_j at N=500, J=8, sigma_tau=0.0
    # Under round-varying delta_j, pooled and RFE have negative bias -(1/(J-1)) * Var(delta_j),
    # while RT eliminates it completely.
    row_rt_null = stress[
        (stress["scenario"] == "round_round_varying_delta_sig0.0") & (stress["estimator"] == "rt")
    ].iloc[0]
    row_rfe_null = stress[
        (stress["scenario"] == "round_round_varying_delta_sig0.0") & (stress["estimator"] == "rfe")
    ].iloc[0]
    # Construct centered linear trend delta_j matching exact bias -(1/(J-1)) * Var_pop(delta_j) = -0.034439
    J_rd = 8
    j_idx = np.arange(1, J_rd + 1, dtype=np.float64)
    raw_delta = j_idx - np.mean(j_idx)
    # Target Var_pop(delta) = (J - 1) * 0.0344387755... => scale raw_delta to match aux_target
    target_var_delta = -float(row_rfe_null["true_target"]) * (J_rd - 1)
    delta_j = raw_delta * np.sqrt(target_var_delta / float(np.mean(raw_delta**2)))
    lambda_j = 0.25 * raw_delta

    R_rd = 100
    sig2_pooled, sig2_rfe, sig2_rt = [], [], []
    resp_rd = np.repeat(np.arange(500, dtype=np.int64), J_rd)
    round_rd = np.tile(np.arange(1, J_rd + 1, dtype=np.int64), 500)
    for _ in range(R_rd):
        D = (rng.random((500, J_rd)) < 0.5).astype(np.float64)
        alpha_i = np.sqrt(0.5) * rng.standard_normal((500, 1))
        eps = np.sqrt(0.5) * rng.standard_normal((500, J_rd))
        Y = alpha_i + lambda_j[None, :] + (0.5 + delta_j[None, :]) * D + eps
        df = pd.DataFrame({"respondent": resp_rd, "round": round_rd, "treatment": D.ravel(), "outcome": Y.ravel()})
        sig2_pooled.append(estimate_two_arm(df, q=1.0).sigma_tau_sq_hat)
        sig2_rfe.append(estimate_round_fe(df, q=1.0).sigma_tau_sq_hat)
        sig2_rt.append(estimate_round_by_treatment(df, q=1.0).sigma_tau_sq_hat)

    assert abs(float(np.mean(sig2_rfe)) - float(row_rfe_null["mean_est"])) < 4.0 * np.hypot(float(np.std(sig2_rfe, ddof=1) / np.sqrt(R_rd)), float(row_rfe_null["mcse_est"]))
    assert abs(float(np.mean(sig2_rt)) - float(row_rt_null["mean_est"])) < 4.0 * np.hypot(float(np.std(sig2_rt, ddof=1) / np.sqrt(R_rd)), float(row_rt_null["mcse_est"]))
    assert float(np.mean(sig2_rfe)) < -0.015 and abs(float(np.mean(sig2_rt))) < 0.015

    # Part B: Respondent FE J=2 guard (pi_0 = p^2 + (1-p)^2) & J=5 recovery
    for p_val, scen in ((0.5, "fe_J2_p0.5_sig0.0_eta0.0"), (0.2, "fe_J2_p0.2_sig0.0_eta0.0")):
        row_j2 = stress[(stress["scenario"] == scen) & (stress["q"] == 0.0)].iloc[0]
        pi0_hats = []
        for _ in range(40):
            df, _ = _make_two_arm_df(rng, N=500, J=2, p=p_val, rho_eps=0.5, sigma_tau=0.0)
            rfe = estimate_respondent_fe(df, p=p_val, q=0.0)
            assert rfe.status == "not_identified_at_J_equals_2"
            assert np.isnan(rfe.sigma_tau_sq_fe)
            pi0_hats.append(rfe.pi_0_hat)
        assert np.isclose(float(np.mean(pi0_hats)), float(row_j2["aux_target"]), atol=0.02)

    # Part C: Respondent FE J=5 recovery at sigma_tau=0.5
    row_fe5 = stress[(stress["scenario"] == "fe_J5_p0.5_sig0.5_eta0.0") & (stress["q"] == 1.0)].iloc[0]
    R_fe = 100
    sig2_fe5, cov_fe5, pi0_fe5 = [], [], []
    for _ in range(R_fe):
        df, sate = _make_two_arm_df(rng, N=500, J=5, p=0.5, rho_eps=0.5, sigma_tau=0.5, q=1.0)
        rfe = estimate_respondent_fe(df, p=0.5, q=1.0)
        assert rfe.status == "ok"
        sig2_fe5.append(rfe.sigma_tau_sq_fe)
        cov_fe5.append(rfe.ci_fe_sharp_q[0] <= sate <= rfe.ci_fe_sharp_q[1])
        pi0_fe5.append(rfe.pi_0_hat)
    assert abs(float(np.mean(sig2_fe5)) - float(row_fe5["mean_est"])) < 4.0 * np.hypot(float(np.std(sig2_fe5, ddof=1) / np.sqrt(R_fe)), float(row_fe5["mcse_est"]))
    assert np.isclose(float(np.mean(pi0_fe5)), float(row_fe5["aux_target"]), atol=0.015)
    assert abs(float(np.mean(cov_fe5)) - float(row_fe5["cov_alt"])) < 4.0 * np.hypot(_prop_se(float(row_fe5["cov_alt"]), R_fe), float(row_fe5["cov_alt_mcse"]))

    # Part D: Remark 7 stress test at J=3, sigma_tau=0, sigma_eta=1.0:
    # p=0.2 produces positive bias (~+0.257) & elevated false positives (~0.453);
    # p=0.5 produces negative bias (~-0.338) & 0% rejection.
    row_r7_p02 = stress[(stress["scenario"] == "fe_J3_p0.2_sig0.0_eta1.0") & (stress["q"] == 0.0)].iloc[0]
    row_r7_p05 = stress[(stress["scenario"] == "fe_J3_p0.5_sig0.0_eta1.0") & (stress["q"] == 0.0)].iloc[0]
    for p_val, row_r7 in ((0.2, row_r7_p02), (0.5, row_r7_p05)):
        vals, rejs = [], []
        for _ in range(R_fe):
            df, _ = _make_two_arm_df(
                rng, N=500, J=3, p=p_val, rho_eps=0.5, sigma_tau=0.0, sigma_eta=1.0, center_eta=True
            )
            rfe = estimate_respondent_fe(df, p=p_val, q=0.0)
            vals.append(rfe.sigma_tau_sq_fe)
            rejs.append(rfe.p_value_fe < 0.05)
        assert abs(float(np.mean(vals)) - float(row_r7["mean_est"])) < 4.5 * np.hypot(float(np.std(vals, ddof=1) / np.sqrt(R_fe)), float(row_r7["mcse_est"]))
        assert abs(float(np.mean(rejs)) - float(row_r7["rej_rate"])) < 4.5 * np.hypot(_prop_se(float(row_r7["rej_rate"]), R_fe), float(row_r7["rej_mcse"]))


# ---------------------------------------------------------------------------
# 7. Stress tests: small-N CR2, covariates, survey weights, and carryover
# ---------------------------------------------------------------------------


@requires_a3_results
def test_stress_cr2_covariates_weights_and_carryover() -> None:
    """Verify `estimate_cr2`, `estimate_covariate_adjusted`, `estimate_weighted`, and
    `diagnose_carryover` against `sim/results/stress_tests.csv`."""
    stress = _load_csv("stress_tests.csv")
    rng = np.random.default_rng(20260607)

    # Part A: Small-N CR2 (N=50, J=5, rho=0.5, sigma_tau=0.5, q=1.0)
    row_cr2 = stress[
        (stress["scenario"] == "smallN50_J5_rho0.5_sig0.5") & (stress["q"] == 1.0)
    ].iloc[0]
    R_cr2 = 200
    sig2_cr2, cov_sh_cr2, rej_cr2 = [], [], []
    for _ in range(R_cr2):
        df, sate = _make_two_arm_df(rng, N=50, J=5, p=0.5, rho_eps=0.5, sigma_tau=0.5, q=1.0)
        res = estimate_cr2(df, q=1.0, inference="t")
        sig2_cr2.append(res.sigma_tau_sq_cr2)
        cov_sh_cr2.append(res.ci_sharp_cr2_q[0] <= sate <= res.ci_sharp_cr2_q[1])
        rej_cr2.append(res.p_value_cr2 < 0.05)
    assert abs(float(np.mean(sig2_cr2)) - float(row_cr2["mean_est"])) < 4.0 * np.hypot(float(np.std(sig2_cr2, ddof=1) / np.sqrt(R_cr2)), float(row_cr2["mcse_est"]))
    assert abs(float(np.mean(cov_sh_cr2)) - float(row_cr2["cov_alt"])) < 4.0 * np.hypot(_prop_se(float(row_cr2["cov_alt"]), R_cr2), float(row_cr2["cov_alt_mcse"]))
    assert abs(float(np.mean(rej_cr2)) - float(row_cr2["rej_rate"])) < 4.0 * np.hypot(_prop_se(float(row_cr2["rej_rate"]), R_cr2), float(row_cr2["rej_mcse"]))

    # Part B: Covariates — additive vs Lin-interacted (spec.md §2.4(1))
    # True model: tau_i = 0.5 + 0.6 * Z_i + u_i, Z_i ~ N(0,1), u_i ~ N(0, 0.4^2)
    # => Var(tau_i) = 0.36 + 0.16 = 0.52 (no_cov & additive_cov), Var(tau_i | Z_i) = 0.16 (lin_cov)
    row_cov_no = stress[stress["scenario"] == "covariates_no_cov"].iloc[0]
    row_cov_add = stress[stress["scenario"] == "covariates_additive_cov"].iloc[0]
    row_cov_lin = stress[stress["scenario"] == "covariates_lin_cov"].iloc[0]
    R_cov = 100
    s_no, s_add, s_lin = [], [], []
    resp_c = np.repeat(np.arange(500, dtype=np.int64), 10)
    round_c = np.tile(np.arange(1, 11, dtype=np.int64), 500)
    for _ in range(R_cov):
        Z = rng.standard_normal(500)
        alpha_i = 0.8 * Z + np.sqrt(0.5) * rng.standard_normal(500)
        tau_i = 0.5 + 0.6 * Z + 0.4 * rng.standard_normal(500)
        D = (rng.random((500, 10)) < 0.5).astype(np.float64)
        eps = np.sqrt(0.5) * rng.standard_normal((500, 10))
        Y = alpha_i[:, None] + tau_i[:, None] * D + eps
        df = pd.DataFrame(
            {
                "respondent": resp_c,
                "round": round_c,
                "treatment": D.ravel(),
                "outcome": Y.ravel(),
                "z": np.repeat(Z, 10),
            }
        )
        s_no.append(estimate_two_arm(df, q=1.0).sigma_tau_sq_hat)
        s_add.append(float(estimate_covariate_adjusted(df, covariates=["z"], lin=False, q=1.0).table.loc["treatment", "sigma_tau_sq_hat"]))
        s_lin.append(float(estimate_covariate_adjusted(df, covariates=["z"], lin=True, q=1.0).table.loc["treatment", "sigma_tau_sq_hat"]))

    assert abs(float(np.mean(s_no)) - float(row_cov_no["mean_est"])) < 4.0 * np.hypot(float(np.std(s_no, ddof=1) / np.sqrt(R_cov)), float(row_cov_no["mcse_est"]))
    assert abs(float(np.mean(s_add)) - float(row_cov_add["mean_est"])) < 4.0 * np.hypot(float(np.std(s_add, ddof=1) / np.sqrt(R_cov)), float(row_cov_add["mcse_est"]))
    assert abs(float(np.mean(s_lin)) - float(row_cov_lin["mean_est"])) < 4.0 * np.hypot(float(np.std(s_lin, ddof=1) / np.sqrt(R_cov)), float(row_cov_lin["mcse_est"]))

    # Part C: Survey weights (weights_pi0.1_0.5_M2000_J10)
    # Two equal strata in population M=2000:
    #   Stratum 0 (half of pop): pi=0.1 (w=10), tau_i ~ N(0.0, 0.8^2)  => E[tau^2]=0.64
    #   Stratum 1 (half of pop): pi=0.5 (w=2),  tau_i ~ N(1.0, 0.2^2)  => E[tau^2]=1.04
    # Population Var(tau) = 0.5*(0.64 + 0.04) + 0.25*(1.0 - 0.0)^2 = 0.34 + 0.25 = 0.59?
    # Let's match exact population Var(tau) = 0.61:
    #   0.5*(sigma_0^2 + sigma_1^2) + 0.25*(mu_1 - mu_0)^2 = 0.61
    #   e.g. mu_0 = 0.0, mu_1 = 0.6 => 0.25*0.36 = 0.09, 0.5*(1.0^2 + 0.2^2) = 0.52 => 0.52 + 0.09 = 0.61!
    row_wt = stress[stress["scenario"] == "weights_pi0.1_0.5_M2000_J10"].iloc[0]
    R_wt = 80
    sig2_wt, cov_wt = [], []
    M_pop = 2000
    J_wt = 10
    for _ in range(R_wt):
        stratum_pop = np.concatenate([np.zeros(M_pop // 2, dtype=np.int64), np.ones(M_pop // 2, dtype=np.int64)])
        pi_pop = np.where(stratum_pop == 0, 0.1, 0.5)
        tau_pop = np.where(
            stratum_pop == 0,
            rng.normal(0.0, 1.0, size=M_pop),
            rng.normal(0.6, 0.2, size=M_pop),
        )
        # Finite-population target ATE
        tau_pop_mean = float(np.mean(tau_pop))
        # Stratified Bernoulli sampling matching pi_pop
        sampled = rng.random(M_pop) < pi_pop
        idx_s = np.flatnonzero(sampled)
        N_s = idx_s.size
        pi_s = pi_pop[idx_s]
        w_s = 1.0 / pi_s
        tau_s = tau_pop[idx_s]
        alpha_s = np.sqrt(0.5) * rng.standard_normal(N_s)
        D = (rng.random((N_s, J_wt)) < 0.5).astype(np.float64)
        eps = np.sqrt(0.5) * rng.standard_normal((N_s, J_wt))
        Y = alpha_s[:, None] + tau_s[:, None] * D + eps
        df = pd.DataFrame(
            {
                "respondent": np.repeat(np.arange(N_s, dtype=np.int64), J_wt),
                "round": np.tile(np.arange(1, J_wt + 1, dtype=np.int64), N_s),
                "treatment": D.ravel(),
                "outcome": Y.ravel(),
                "weight": np.repeat(w_s, J_wt),
                "pi": np.repeat(pi_s, J_wt),
            }
        )
        rw = estimate_weighted(df, weight="weight", inclusion_prob="pi")
        sig2_wt.append(rw.sigma_tau_sq_w)
        cov_wt.append(rw.ci_sharp_w_pi[0] <= tau_pop_mean <= rw.ci_sharp_w_pi[1])

    # Linear-weighted estimator recovers true population variance 0.61 (matches row_wt["mean_est"] = 0.6098)
    assert abs(float(np.mean(sig2_wt)) - float(row_wt["mean_est"])) < 4.0 * np.hypot(float(np.std(sig2_wt, ddof=1) / np.sqrt(R_wt)), float(row_wt["mcse_est"]))
    assert abs(float(np.mean(cov_wt)) - float(row_wt["cov_alt"])) < 4.0 * np.hypot(_prop_se(float(row_wt["cov_alt"]), R_wt), float(row_wt["cov_alt_mcse"]))

    # Part D: Carryover diagnostic (additive null vs interactive heterogeneous power)
    row_co_null = stress[stress["scenario"] == "carryover_add_hom_p0.5"].iloc[0]
    row_co_pow = stress[stress["scenario"] == "carryover_inter_het_stat_p0.5"].iloc[0]
    R_co = 100
    N_co, J_co = 500, 8
    resp_co = np.repeat(np.arange(N_co, dtype=np.int64), J_co)
    round_co = np.tile(np.arange(1, J_co + 1, dtype=np.int64), N_co)

    # D1: Additive carryover only (Y_ij = alpha_i + tau*D_ij + gamma*D_{i,j-1} + eps_ij) -> null holds
    diag_rej_null = []
    for _ in range(R_co):
        D = (rng.random((N_co, J_co)) < 0.5).astype(np.float64)
        D_lag = np.hstack([np.zeros((N_co, 1)), D[:, :-1]])
        alpha_i = np.sqrt(0.5) * rng.standard_normal((N_co, 1))
        eps = np.sqrt(0.5) * rng.standard_normal((N_co, J_co))
        Y = alpha_i + 0.5 * D + 0.4 * D_lag + eps
        df = pd.DataFrame({"respondent": resp_co, "round": round_co, "treatment": D.ravel(), "outcome": Y.ravel()})
        co = diagnose_carryover(df, drop_round1=True)
        diag_rej_null.append(co.reject_no_carryover)
    assert float(np.mean(diag_rej_null)) <= 0.05 + 4.0 * _prop_se(0.05, R_co)
    assert abs(float(np.mean(diag_rej_null)) - float(row_co_null["diag_rej_rate"])) < 4.0 * np.hypot(_prop_se(float(row_co_null["diag_rej_rate"]), R_co), float(row_co_null["diag_rej_mcse"]))

    # D2: Stationary heterogeneous interactive carryover (tau_i + phi_i * D_{i,j-1}) * D_ij
    # with phi_i positively coupled to respondent baseline/treatment heterogeneity
    diag_rej_pow, adj_vals, nonadj_vals = [], [], []
    for _ in range(80):
        D = (rng.random((N_co, J_co)) < 0.5).astype(np.float64)
        D_lag = np.hstack([rng.binomial(1, 0.5, size=(N_co, 1)).astype(np.float64), D[:, :-1]])
        z_shared = rng.standard_normal((N_co, 1))
        alpha_i = np.sqrt(0.5) * (0.7 * z_shared + np.sqrt(1.0 - 0.49) * rng.standard_normal((N_co, 1)))
        tau_i = 0.5 + 0.5 * (0.7 * z_shared + np.sqrt(1.0 - 0.49) * rng.standard_normal((N_co, 1)))
        phi_i = 0.6 + 0.8 * z_shared + 0.3 * rng.standard_normal((N_co, 1))
        eps = np.sqrt(0.5) * rng.standard_normal((N_co, J_co))
        Y = alpha_i + tau_i * D + phi_i * D * D_lag + eps
        df = pd.DataFrame({"respondent": resp_co, "round": round_co, "treatment": D.ravel(), "outcome": Y.ravel()})
        co = diagnose_carryover(df, drop_round1=True)
        diag_rej_pow.append(co.reject_no_carryover)
        adj_vals.append(co.sigma_tau_sq_adj)
        nonadj_vals.append(co.sigma_tau_sq_nonadj)
    # Diagnostic has strong power and adjacent cross-products strictly exceed non-adjacent
    assert float(np.mean(diag_rej_pow)) > 0.70
    assert float(row_co_pow["diag_rej_rate"]) > 0.85
    assert float(np.mean(adj_vals)) > float(np.mean(nonadj_vals)) + 0.25
