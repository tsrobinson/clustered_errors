"""Task 1: Clean reproduction of scoping ledger findings 1-6 from research_schema.md.

Uses the baseline DGP from research_schema.md:
    Y_ij = alpha_i + tau_i * D_ij + gamma_ij
    D_ij ~ Bernoulli(0.5) i.i.d.
    Var(alpha_i) = rho_eps, Var(gamma_ij) = 1 - rho_eps (total residual variance = 1)
    tau_i ~ Normal(0, sigma_tau^2) (plus optional within-respondent noise eta_ij for Finding 5)

Runs R = 5,000 replications per cell (>= 5,000 pre-specified tolerance) with
deterministic per-cell SHA-256 seeds.
"""

from __future__ import annotations

import argparse
import os
import time
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from sim.estimators import core_two_arm_balanced_batch
from sim.seeds import cell_rng

Z975 = float(stats.norm.ppf(0.975))
Z95 = float(stats.norm.ppf(0.95))


def simulate_ledger_cell(
    finding: str,
    label: str,
    N: int,
    J: int,
    rho_eps: float,
    sigma_tau: float,
    q: float,
    sigma_eta: float = 0.0,
    p: float = 0.5,
    n_reps: int = 5000,
    batch_size: int = 200,
) -> dict[str, Any]:
    """Run one ledger reproduction cell and return summary metrics + MCSEs."""
    params = {
        "finding": finding,
        "label": label,
        "N": N,
        "J": J,
        "rho_eps": rho_eps,
        "sigma_tau": sigma_tau,
        "q": q,
        "sigma_eta": sigma_eta,
        "p": p,
        "n_reps": n_reps,
    }
    rng = cell_rng("ledger_repro", params)
    sd_alpha = np.sqrt(rho_eps)
    sd_gamma = np.sqrt(1.0 - rho_eps)
    M = int(round(N / q)) if q > 0.0 else 0
    M_c = M - N if q > 0.0 else 0

    tau_hats = np.empty(n_reps, dtype=np.float64)
    tau_targets = np.empty(n_reps, dtype=np.float64)
    cov_ols = np.empty(n_reps, dtype=np.float64)
    cov_hc2 = np.empty(n_reps, dtype=np.float64)
    cov_cr0 = np.empty(n_reps, dtype=np.float64)
    cov_c2 = np.empty(n_reps, dtype=np.float64)
    cov_c3 = np.empty(n_reps, dtype=np.float64)
    cov_lin = np.empty(n_reps, dtype=np.float64)
    sig_sq = np.empty(n_reps, dtype=np.float64)
    C_vals = np.empty(n_reps, dtype=np.float64)
    rej_T = np.empty(n_reps, dtype=np.float64)
    rej_T_if = np.empty(n_reps, dtype=np.float64)

    done = 0
    while done < n_reps:
        b = min(batch_size, n_reps - done)
        alpha = rng.normal(0.0, sd_alpha, size=(b, N, 1)) if sd_alpha > 0 else np.zeros((b, N, 1))
        gamma = rng.normal(0.0, sd_gamma, size=(b, N, J)) if sd_gamma > 0 else np.zeros((b, N, J))
        tau_i = rng.normal(0.0, sigma_tau, size=(b, N, 1)) if sigma_tau > 0 else np.zeros((b, N, 1))
        if sigma_eta > 0.0:
            eta = rng.normal(0.0, sigma_eta, size=(b, N, J))
            tau_ij = tau_i + eta
        else:
            tau_ij = np.broadcast_to(tau_i, (b, N, J))

        D = rng.binomial(1, p, size=(b, N, J)).astype(np.float64)
        Y = alpha + tau_ij * D + gamma

        tau_sate = tau_ij.mean(axis=(1, 2))
        if q == 0.0:
            tau_true = np.zeros(b, dtype=np.float64)
        elif q == 1.0:
            tau_true = tau_sate
        else:
            # Exact unsampled population complement mean of tau_ij over M_c respondents x J rounds
            var_bar_tau_i = (sigma_tau ** 2) + (sigma_eta ** 2) / J
            tau_unsamp = rng.normal(0.0, np.sqrt(var_bar_tau_i / M_c), size=b) if var_bar_tau_i > 0 else np.zeros(b)
            tau_true = (N * tau_sate + M_c * tau_unsamp) / M

        res = core_two_arm_balanced_batch(Y, D, q_grid=[q])
        th = res["tau_hat"]
        err = np.abs(th - tau_true)

        sl = slice(done, done + b)
        tau_hats[sl] = th
        tau_targets[sl] = tau_true
        cov_ols[sl] = (err <= Z975 * np.sqrt(res["V_OLS"])).astype(np.float64)
        cov_hc2[sl] = (err <= Z975 * np.sqrt(res["V_HC2"])).astype(np.float64)
        cov_cr0[sl] = (err <= Z975 * np.sqrt(res["V_CR0"])).astype(np.float64)
        cov_c2[sl] = (err <= Z975 * np.sqrt(res["V_q"][:, 0])).astype(np.float64)
        cov_c3[sl] = (err <= Z975 * np.sqrt(res["V_sharp_q"][:, 0])).astype(np.float64)
        cov_lin[sl] = (err <= Z975 * np.sqrt(res["V_lin_q"][:, 0])).astype(np.float64)
        sig_sq[sl] = res["sigma_tau_sq_hat"]
        C_vals[sl] = res["C"]
        rej_T[sl] = (res["T_simple"] > Z95).astype(np.float64)
        rej_T_if[sl] = (res["T_if"] > Z95).astype(np.float64)
        done += b

    def prop_mcse(arr: np.ndarray) -> tuple[float, float]:
        m = float(np.nanmean(arr))
        n_eff = int(np.sum(~np.isnan(arr)))
        return m, float(np.sqrt(max(m * (1.0 - m), 0.0) / n_eff))

    m_ols, se_ols = prop_mcse(cov_ols)
    m_hc2, se_hc2 = prop_mcse(cov_hc2)
    m_cr0, se_cr0 = prop_mcse(cov_cr0)
    m_c2, se_c2 = prop_mcse(cov_c2)
    m_c3, se_c3 = prop_mcse(cov_c3)
    m_lin, se_lin = prop_mcse(cov_lin)
    m_rejT, se_rejT = prop_mcse(rej_T)
    m_rejTif, se_rejTif = prop_mcse(rej_T_if)

    true_sig_sq = sigma_tau ** 2
    sig_mean = float(np.nanmean(sig_sq))
    sig_sd = float(np.nanstd(sig_sq, ddof=1))
    sig_bias = sig_mean - true_sig_sq
    sig_rmse = float(np.sqrt(np.nanmean((sig_sq - true_sig_sq) ** 2)))
    sig_mcse = sig_sd / np.sqrt(n_reps)
    frac_neg, frac_neg_mcse = prop_mcse((sig_sq < 0.0).astype(np.float64))

    return {
        "finding": finding,
        "label": label,
        "N": N,
        "J": J,
        "p": p,
        "q": q,
        "rho_eps": rho_eps,
        "sigma_tau": sigma_tau,
        "sigma_eta": sigma_eta,
        "n_reps": n_reps,
        "cov_ols": m_ols,
        "cov_ols_mcse": se_ols,
        "cov_hc2": m_hc2,
        "cov_hc2_mcse": se_hc2,
        "cov_cr0": m_cr0,
        "cov_cr0_mcse": se_cr0,
        "cov_c2": m_c2,
        "cov_c2_mcse": se_c2,
        "cov_c3": m_c3,
        "cov_c3_mcse": se_c3,
        "cov_lin": m_lin,
        "cov_lin_mcse": se_lin,
        "true_sigma_tau_sq": true_sig_sq,
        "mean_sigma_tau_sq": sig_mean,
        "bias_sigma_tau_sq": sig_bias,
        "sd_sigma_tau_sq": sig_sd,
        "rmse_sigma_tau_sq": sig_rmse,
        "mcse_sigma_tau_sq": sig_mcse,
        "frac_neg_sigma_tau_sq": frac_neg,
        "frac_neg_mcse": frac_neg_mcse,
        "mean_C": float(np.nanmean(C_vals)),
        "rej_T": m_rejT,
        "rej_T_mcse": se_rejT,
        "rej_T_if": m_rejTif,
        "rej_T_if_mcse": se_rejTif,
        "pass_c2_cov": bool(m_c2 >= 0.95 - 3.0 * se_c2),
        "pass_c3_cov": bool(m_c3 >= 0.95 - 3.0 * se_c3),
        "pass_T_size": bool(m_rejT <= 0.05 + 3.0 * se_rejT) if sigma_tau == 0.0 else None,
    }


def build_ledger_cells() -> list[dict[str, Any]]:
    cells: list[dict[str, Any]] = []

    # Finding 1: Constant effect, rho_eps in {0.1, 0.5, 0.9}, J in {2, 5, 10, 20}, N=500, q=0
    for rho in [0.1, 0.5, 0.9]:
        for J in [2, 5, 10, 20]:
            cells.append(dict(finding="F1", label=f"const_rho{rho}_J{J}", N=500, J=J, rho_eps=rho, sigma_tau=0.0, q=0.0))

    # Finding 2: Heterogeneous effects, population target (q=0), N=500, rho=0.5
    cells.append(dict(finding="F2", label="het_sig0.5_J10", N=500, J=10, rho_eps=0.5, sigma_tau=0.5, q=0.0))
    cells.append(dict(finding="F2", label="het_sig1.0_J20", N=500, J=20, rho_eps=0.5, sigma_tau=1.0, q=0.0))

    # Finding 3: Error correlation invariance, sigma_tau=0.5, J=10, N=500, q=0
    for rho in [0.1, 0.5, 0.9]:
        cells.append(dict(finding="F3", label=f"rho_invar_rho{rho}", N=500, J=10, rho_eps=rho, sigma_tau=0.5, q=0.0))

    # Finding 4: sigma_tau^2 estimation accuracy
    cells.append(dict(finding="F4", label="est_sig0.5_J10", N=500, J=10, rho_eps=0.5, sigma_tau=0.5, q=0.0))
    cells.append(dict(finding="F4", label="est_sig0.25_J5", N=500, J=5, rho_eps=0.5, sigma_tau=0.25, q=0.0))

    # Finding 5: Sampled share q in {0.05, 0.25, 0.5, 0.75, 1.0}, J in {5, 10}, sigma_tau=0.5, with/without eta noise
    for sigma_eta in [0.0, 0.5]:
        tag = "no_noise" if sigma_eta == 0.0 else "with_eta0.5"
        for J in [5, 10]:
            for q in [0.05, 0.25, 0.5, 0.75, 1.0]:
                cells.append(
                    dict(
                        finding="F5",
                        label=f"q{q}_J{J}_{tag}",
                        N=500,
                        J=J,
                        rho_eps=0.5,
                        sigma_tau=0.5,
                        q=q,
                        sigma_eta=sigma_eta,
                    )
                )

    # Finding 6: Test size (sigma_tau=0) and power (sigma_tau=0.25)
    for rho in [0.1, 0.5, 0.9]:
        for N, J in [(500, 5), (500, 10), (1500, 5), (1500, 10)]:
            cells.append(dict(finding="F6_size", label=f"size_N{N}_J{J}_rho{rho}", N=N, J=J, rho_eps=rho, sigma_tau=0.0, q=0.0))
    for rho in [0.1, 0.5, 0.9]:
        for N, J in [(500, 5), (500, 10), (1500, 5), (1500, 10)]:
            cells.append(dict(finding="F6_power", label=f"power_N{N}_J{J}_rho{rho}", N=N, J=J, rho_eps=rho, sigma_tau=0.25, q=0.0))

    return cells


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--reps", type=int, default=5000)
    parser.add_argument("--out", type=str, default="sim/results/ledger_repro.csv")
    args = parser.parse_args()

    t0 = time.time()
    cells = build_ledger_cells()
    rows = [simulate_ledger_cell(**c, n_reps=args.reps) for c in cells]
    df = pd.DataFrame(rows)
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    df.to_csv(args.out, index=False)
    print(f"Ledger reproduction completed: {len(df)} cells x {args.reps} reps in {time.time() - t0:.1f}s -> {args.out}")


if __name__ == "__main__":
    main()
