"""Task 2: Full validation grid, correlated (alpha_i, tau_i) IF check, and dense power map.

Full validation grid:
  N in {200, 500, 1000, 2000}
  J in {2, 3, 5, 10, 20}
  p in {0.5, 0.2}
  q in {0, 0.05, 0.25, 0.5, 0.75, 1}
  sigma_tau in {0, 0.1, 0.25, 0.5, 1}
  tau_i distributions: constant (at sigma_tau=0), normal, two_point, skewed (Exp(1)-1)
  R = 5,000 replications per cell, deterministic SHA-256 per-cell seeds.

Supports parallel worker execution via VMPARALLEL_* environment variables (or
explicit --worker-idx / --num-workers flags) and standalone single-command execution.
"""

from __future__ import annotations

import argparse
import glob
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
Q_GRID = [0.0, 0.05, 0.25, 0.5, 0.75, 1.0]


def draw_tau_sample(
    rng: np.random.Generator,
    dist: str,
    sigma_tau: float,
    tau0: float,
    shape: tuple[int, int],
) -> np.ndarray:
    """Draw respondent-level treatment effects with mean tau0 and variance sigma_tau^2."""
    if sigma_tau == 0.0 or dist == "constant":
        return np.full(shape, tau0, dtype=np.float64)
    if dist == "normal":
        return tau0 + rng.normal(0.0, sigma_tau, size=shape)
    if dist == "two_point":
        signs = rng.choice([-1.0, 1.0], size=shape)
        return tau0 + sigma_tau * signs
    if dist == "skewed":
        # Exp(1) - 1 has mean 0, variance 1, skewness +2
        return tau0 + sigma_tau * (rng.exponential(1.0, size=shape) - 1.0)
    raise ValueError(f"Unknown tau distribution: {dist}")


def draw_unsampled_moments(
    rng: np.random.Generator,
    dist: str,
    sigma_tau: float,
    tau0: float,
    M_c: int,
    b: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Return exact (mean, centered SS) of M_c i.i.d. unsampled respondent effects."""
    if sigma_tau == 0.0 or dist == "constant":
        return np.full(b, tau0, dtype=np.float64), np.zeros(b, dtype=np.float64)
    if dist == "normal":
        mean_c = tau0 + rng.normal(0.0, sigma_tau / np.sqrt(M_c), size=b)
        ss_c = (sigma_tau ** 2) * rng.chisquare(df=max(M_c - 1, 1), size=b)
        if M_c == 1:
            ss_c = np.zeros(b, dtype=np.float64)
        return mean_c, ss_c
    if dist == "two_point":
        k_plus = rng.binomial(M_c, 0.5, size=b).astype(np.float64)
        centered_mean = sigma_tau * (2.0 * k_plus / M_c - 1.0)
        mean_c = tau0 + centered_mean
        # Since (tau_i - tau0)^2 == sigma_tau^2 identically:
        ss_c = M_c * (sigma_tau ** 2) - M_c * (centered_mean ** 2)
        return mean_c, np.maximum(ss_c, 0.0)
    if dist == "skewed":
        # Exact sum of Exp(1) is Gamma(M_c, 1) -> exact mean_c in O(1)
        if M_c <= 2000:
            # Draw directly for exact sum of squares when M_c is small
            e_draws = rng.exponential(1.0, size=(b, M_c)) - 1.0
            mean_z = e_draws.mean(axis=1)
            ss_z = np.sum((e_draws - mean_z[:, None]) ** 2, axis=1)
            return tau0 + sigma_tau * mean_z, (sigma_tau ** 2) * ss_z
        # Exact mean via Gamma(M_c, 1); conditional SS via bivariate moment-matched CLT for large M_c > 2000
        # For E ~ Exp(1): E[E]=1, Var(E)=1, E[E^2]=2, Var(E^2)=20, Cov(E, E^2)=4
        sum_e = rng.gamma(shape=float(M_c), scale=1.0, size=b)
        bar_e = sum_e / M_c
        # Conditional mean and variance of bar_e2 given bar_e: E[bar_e2|bar_e] = 2 + 4*(bar_e - 1), Var = (20 - 16)/M_c = 4/M_c
        bar_e2 = 2.0 + 4.0 * (bar_e - 1.0) + rng.normal(0.0, np.sqrt(4.0 / M_c), size=b)
        var_e = np.maximum(bar_e2 - bar_e * bar_e, 1e-8)
        return tau0 + sigma_tau * (bar_e - 1.0), (sigma_tau ** 2) * M_c * var_e
    raise ValueError(f"Unknown tau distribution: {dist}")


def run_base_cell(
    N: int,
    J: int,
    p: float,
    sigma_tau: float,
    dist: str,
    q_list: list[float],
    rho_eps: float = 0.5,
    corr_alpha_tau: float = 0.0,
    tau0: float = 0.5,
    n_reps: int = 5000,
    grid_name: str = "validation_grid",
) -> list[dict[str, Any]]:
    """Run all q values for one (N, J, p, sigma_tau, dist) base cell."""
    base_params = {
        "N": N,
        "J": J,
        "p": p,
        "sigma_tau": sigma_tau,
        "dist": dist,
        "rho_eps": rho_eps,
        "corr_alpha_tau": corr_alpha_tau,
        "tau0": tau0,
        "n_reps": n_reps,
    }
    rng_main = cell_rng(grid_name, base_params)
    # Dedicated per-q RNGs for exact independent unsampled finite-population complements
    rng_q = {
        q: cell_rng(f"{grid_name}_qcomp", {**base_params, "q": q})
        for q in q_list
    }

    Q = len(q_list)
    q_arr = np.asarray(q_list, dtype=np.float64)
    sd_alpha = np.sqrt(rho_eps)
    sd_gamma = np.sqrt(1.0 - rho_eps)

    # Adaptive batch size to keep peak memory < 64 MB per worker
    target_elems = 2_000_000
    batch_size = max(10, min(500, target_elems // (N * J)))

    tau_hat_all = np.empty(n_reps, dtype=np.float64)
    C_all = np.empty(n_reps, dtype=np.float64)
    sig_sq_all = np.empty(n_reps, dtype=np.float64)
    se_naive_all = np.empty(n_reps, dtype=np.float64)
    se_if_all = np.empty(n_reps, dtype=np.float64)
    T_simple_all = np.empty(n_reps, dtype=np.float64)
    T_if_all = np.empty(n_reps, dtype=np.float64)
    V_HC2_all = np.empty(n_reps, dtype=np.float64)
    V_CR0_all = np.empty(n_reps, dtype=np.float64)

    V_q_all = np.empty((n_reps, Q), dtype=np.float64)
    V_sharp_all = np.empty((n_reps, Q), dtype=np.float64)
    V_lin_all = np.empty((n_reps, Q), dtype=np.float64)
    tau_true_all = np.empty((n_reps, Q), dtype=np.float64)
    sig_true_all = np.empty((n_reps, Q), dtype=np.float64)

    done = 0
    while done < n_reps:
        b = min(batch_size, n_reps - done)
        tau_i = draw_tau_sample(rng_main, dist, sigma_tau, tau0, (b, N))
        if corr_alpha_tau != 0.0 and sigma_tau > 0.0:
            z_tau = (tau_i - tau0) / sigma_tau
            z_ind = rng_main.normal(0.0, 1.0, size=(b, N))
            alpha = sd_alpha * (corr_alpha_tau * z_tau + np.sqrt(1.0 - corr_alpha_tau ** 2) * z_ind)
        else:
            alpha = rng_main.normal(0.0, sd_alpha, size=(b, N)) if sd_alpha > 0 else np.zeros((b, N))
        gamma = rng_main.normal(0.0, sd_gamma, size=(b, N, J)) if sd_gamma > 0 else np.zeros((b, N, J))
        D = rng_main.binomial(1, p, size=(b, N, J)).astype(np.float64)
        Y = alpha[:, :, None] + tau_i[:, :, None] * D + gamma

        res = core_two_arm_balanced_batch(Y, D, q_grid=q_arr)

        sl = slice(done, done + b)
        tau_hat_all[sl] = res["tau_hat"]
        C_all[sl] = res["C"]
        sig_sq_all[sl] = res["sigma_tau_sq_hat"]
        se_naive_all[sl] = res["se_naive"]
        se_if_all[sl] = res["se_if"]
        T_simple_all[sl] = res["T_simple"]
        T_if_all[sl] = res["T_if"]
        V_HC2_all[sl] = res["V_HC2"]
        V_CR0_all[sl] = res["V_CR0"]
        V_q_all[sl] = res["V_q"]
        V_sharp_all[sl] = res["V_sharp_q"]
        V_lin_all[sl] = res["V_lin_q"]

        # Exact finite-population targets for each q
        tau_sate = tau_i.mean(axis=1)
        ss_sate = np.sum((tau_i - tau_sate[:, None]) ** 2, axis=1)
        for qi, q in enumerate(q_list):
            if q == 0.0:
                tau_true_all[sl, qi] = tau0
                sig_true_all[sl, qi] = sigma_tau ** 2
            elif q == 1.0:
                tau_true_all[sl, qi] = tau_sate
                sig_true_all[sl, qi] = ss_sate / N
            else:
                M = int(round(N / q))
                M_c = M - N
                mean_c, ss_c = draw_unsampled_moments(rng_q[q], dist, sigma_tau, tau0, M_c, b)
                tau_pop = (N * tau_sate + M_c * mean_c) / M
                ss_pop = ss_sate + ss_c + (N * M_c / M) * (tau_sate - mean_c) ** 2
                tau_true_all[sl, qi] = tau_pop
                sig_true_all[sl, qi] = ss_pop / M
        done += b

    # Theoretical reference quantities
    C_asymp_theory = ((J - 1.0) / (N * J)) * (sigma_tau ** 2)
    # Prop 1(c) leading constant-effect negative bias
    C_const_bias_theory = (
        -((J - 1.0) / ((N * J) ** 2 * p * (1.0 - p))) * (1.0 + rho_eps)
        if sigma_tau == 0.0
        else np.nan
    )
    # Prop 4(c) local asymptotic power under equicorrelated Gaussian baseline errors (eta_4 = 1 + 2*rho_eps^2)
    sigma_Y_sq = 1.0 + p * (1.0 - p) * (sigma_tau ** 2)
    ncp_local = (
        np.sqrt(N)
        * (sigma_tau ** 2)
        * p
        * (1.0 - p)
        * np.sqrt(J * (J - 1.0) / (2.0 * (1.0 + 2.0 * rho_eps ** 2)))
        / 1.0  # residual variance around constant effects = 1
    )
    local_power_theory = float(1.0 - stats.norm.cdf(Z95 - ncp_local))

    def prop_stats(arr: np.ndarray) -> tuple[float, float]:
        m = float(np.nanmean(arr))
        n_eff = int(np.sum(~np.isnan(arr)))
        return m, float(np.sqrt(max(m * (1.0 - m), 0.0) / max(n_eff, 1)))

    rej_T, rej_T_mcse = prop_stats((T_simple_all > Z95).astype(np.float64))
    rej_T_if, rej_T_if_mcse = prop_stats((T_if_all > Z95).astype(np.float64))
    frac_neg, frac_neg_mcse = prop_stats((sig_sq_all < 0.0).astype(np.float64))

    rows: list[dict[str, Any]] = []
    for qi, q in enumerate(q_list):
        err_tau = tau_hat_all - tau_true_all[:, qi]
        abs_err = np.abs(err_tau)
        emp_var_tau = float(np.nanvar(err_tau, ddof=1))
        tau_bias = float(np.nanmean(err_tau))
        tau_rmse = float(np.sqrt(np.nanmean(err_tau ** 2)))
        tau_bias_mcse = float(np.nanstd(err_tau, ddof=1) / np.sqrt(n_reps))

        cov_hc2, cov_hc2_mcse = prop_stats((abs_err <= Z975 * np.sqrt(V_HC2_all)).astype(np.float64))
        cov_cr0, cov_cr0_mcse = prop_stats((abs_err <= Z975 * np.sqrt(V_CR0_all)).astype(np.float64))
        cov_c2, cov_c2_mcse = prop_stats((abs_err <= Z975 * np.sqrt(V_q_all[:, qi])).astype(np.float64))
        cov_c3, cov_c3_mcse = prop_stats((abs_err <= Z975 * np.sqrt(V_sharp_all[:, qi])).astype(np.float64))
        cov_lin, cov_lin_mcse = prop_stats((abs_err <= Z975 * np.sqrt(V_lin_all[:, qi])).astype(np.float64))

        w_hc2 = float(2.0 * Z975 * np.nanmean(np.sqrt(V_HC2_all)))
        w_cr0 = float(2.0 * Z975 * np.nanmean(np.sqrt(V_CR0_all)))
        w_c2 = float(2.0 * Z975 * np.nanmean(np.sqrt(V_q_all[:, qi])))
        w_c3 = float(2.0 * Z975 * np.nanmean(np.sqrt(V_sharp_all[:, qi])))
        w_lin = float(2.0 * Z975 * np.nanmean(np.sqrt(V_lin_all[:, qi])))

        # Heterogeneity estimator vs true target at q
        sig_err = sig_sq_all - sig_true_all[:, qi]
        sig_bias = float(np.nanmean(sig_err))
        sig_rmse = float(np.sqrt(np.nanmean(sig_err ** 2)))
        sig_sd = float(np.nanstd(sig_sq_all, ddof=1))
        sig_mcse = float(np.nanstd(sig_err, ddof=1) / np.sqrt(n_reps))

        cov_sig_naive, cov_sig_naive_mcse = prop_stats(
            (np.abs(sig_err) <= Z975 * se_naive_all).astype(np.float64)
        )
        cov_sig_if, cov_sig_if_mcse = prop_stats(
            (np.abs(sig_err) <= Z975 * se_if_all).astype(np.float64)
        )

        # Deterministic non-negativity check
        min_Vq = float(np.nanmin(V_q_all[:, qi]))
        min_Vsharp = float(np.nanmin(V_sharp_all[:, qi]))
        min_Vlin = float(np.nanmin(V_lin_all[:, qi]))

        rows.append(
            {
                "N": N,
                "J": J,
                "p": p,
                "q": q,
                "sigma_tau": sigma_tau,
                "dist": dist,
                "rho_eps": rho_eps,
                "corr_alpha_tau": corr_alpha_tau,
                "n_reps": n_reps,
                "tau_bias": tau_bias,
                "tau_bias_mcse": tau_bias_mcse,
                "tau_rmse": tau_rmse,
                "emp_var_tau": emp_var_tau,
                "mean_C": float(np.nanmean(C_all)),
                "mcse_C": float(np.nanstd(C_all, ddof=1) / np.sqrt(n_reps)),
                "C_asymp_theory": C_asymp_theory,
                "C_const_bias_theory": C_const_bias_theory,
                "mean_V_HC2": float(np.nanmean(V_HC2_all)),
                "mean_V_CR0": float(np.nanmean(V_CR0_all)),
                "mean_V_c2": float(np.nanmean(V_q_all[:, qi])),
                "mean_V_c3": float(np.nanmean(V_sharp_all[:, qi])),
                "mean_V_lin": float(np.nanmean(V_lin_all[:, qi])),
                "min_V_c2": min_Vq,
                "min_V_c3": min_Vsharp,
                "min_V_lin": min_Vlin,
                "cov_hc2": cov_hc2,
                "cov_hc2_mcse": cov_hc2_mcse,
                "cov_cr0": cov_cr0,
                "cov_cr0_mcse": cov_cr0_mcse,
                "cov_c2": cov_c2,
                "cov_c2_mcse": cov_c2_mcse,
                "cov_c3": cov_c3,
                "cov_c3_mcse": cov_c3_mcse,
                "cov_lin": cov_lin,
                "cov_lin_mcse": cov_lin_mcse,
                "width_hc2": w_hc2,
                "width_cr0": w_cr0,
                "width_c2": w_c2,
                "width_c3": w_c3,
                "width_lin": w_lin,
                "width_ratio_c3_hc2": w_c3 / w_hc2 if w_hc2 > 0 else np.nan,
                "true_sigma_tau_sq": float(np.nanmean(sig_true_all[:, qi])),
                "mean_sigma_tau_sq": float(np.nanmean(sig_sq_all)),
                "bias_sigma_tau_sq": sig_bias,
                "mcse_sigma_tau_sq": sig_mcse,
                "sd_sigma_tau_sq": sig_sd,
                "rmse_sigma_tau_sq": sig_rmse,
                "frac_neg_sigma_tau_sq": frac_neg,
                "frac_neg_mcse": frac_neg_mcse,
                "cov_sig_naive": cov_sig_naive,
                "cov_sig_naive_mcse": cov_sig_naive_mcse,
                "cov_sig_if": cov_sig_if,
                "cov_sig_if_mcse": cov_sig_if_mcse,
                "rej_T": rej_T,
                "rej_T_mcse": rej_T_mcse,
                "rej_T_if": rej_T_if,
                "rej_T_if_mcse": rej_T_if_mcse,
                "local_power_theory": local_power_theory,
                "pass_c2_cov": bool(cov_c2 >= 0.95 - 3.0 * cov_c2_mcse),
                "pass_c3_cov": bool(cov_c3 >= 0.95 - 3.0 * cov_c3_mcse),
                "pass_lin_cov": bool(cov_lin >= 0.95 - 3.0 * cov_lin_mcse),
                "pass_sig_if_cov": bool(cov_sig_if >= 0.95 - 3.0 * cov_sig_if_mcse),
                "pass_T_size": bool(rej_T <= 0.05 + 3.0 * rej_T_mcse) if sigma_tau == 0.0 else None,
                "pass_T_if_size": bool(rej_T_if <= 0.05 + 3.0 * rej_T_if_mcse) if sigma_tau == 0.0 else None,
            }
        )
    return rows


def build_tasks(mode: str) -> list[dict[str, Any]]:
    tasks: list[dict[str, Any]] = []
    if mode == "main":
        for N in [200, 500, 1000, 2000]:
            for J in [2, 3, 5, 10, 20]:
                for p in [0.5, 0.2]:
                    # Degenerate single cell at sigma_tau = 0
                    tasks.append(
                        dict(N=N, J=J, p=p, sigma_tau=0.0, dist="constant", q_list=Q_GRID, rho_eps=0.5, corr_alpha_tau=0.0, grid_name="validation_grid")
                    )
                    for sigma_tau in [0.1, 0.25, 0.5, 1.0]:
                        for dist in ["normal", "two_point", "skewed"]:
                            tasks.append(
                                dict(N=N, J=J, p=p, sigma_tau=sigma_tau, dist=dist, q_list=Q_GRID, rho_eps=0.5, corr_alpha_tau=0.0, grid_name="validation_grid")
                            )
    elif mode == "corr_if":
        for N in [200, 500, 1000, 2000]:
            for J in [5, 10]:
                for p in [0.5, 0.2]:
                    for sigma_tau in [0.5, 1.0]:
                        for corr in [0.0, 0.7]:
                            tasks.append(
                                dict(N=N, J=J, p=p, sigma_tau=sigma_tau, dist="normal", q_list=[0.0, 0.5, 1.0], rho_eps=0.5, corr_alpha_tau=corr, grid_name="validation_corr_if")
                            )
    elif mode == "power_map":
        N_vals = [100, 200, 350, 500, 750, 1000, 1500, 2000, 3000]
        J_vals = [2, 3, 5, 8, 10, 15, 20]
        for N in N_vals:
            for J in J_vals:
                for sigma_tau in [0.1, 0.15, 0.25, 0.35, 0.5]:
                    tasks.append(
                        dict(N=N, J=J, p=0.5, sigma_tau=sigma_tau, dist="normal", q_list=[0.0], rho_eps=0.5, corr_alpha_tau=0.0, grid_name="power_map")
                    )
                for rho in [0.1, 0.9]:
                    tasks.append(
                        dict(N=N, J=J, p=0.5, sigma_tau=0.25, dist="normal", q_list=[0.0], rho_eps=rho, corr_alpha_tau=0.0, grid_name="power_map")
                    )
    else:
        raise ValueError(f"Unknown mode: {mode}")

    # Sort descending by computational cost N * J so round-robin sharding balances load evenly
    tasks.sort(key=lambda t: (t["N"] * t["J"], t["N"], t["J"], t["p"], t["sigma_tau"], t["dist"]), reverse=True)
    return tasks


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=["main", "corr_if", "power_map"], default="main")
    parser.add_argument("--reps", type=int, default=5000)
    parser.add_argument("--parallel", action="store_true", help="Use VMPARALLEL_* environment variables")
    parser.add_argument("--reduce-shards", type=str, default=None, help="Shard base directory to combine")
    parser.add_argument("--out", type=str, default=None)
    args = parser.parse_args()

    default_out = {
        "main": "sim/results/validation_grid.csv",
        "corr_if": "sim/results/validation_corr_if.csv",
        "power_map": "sim/results/power_map.csv",
    }[args.mode]
    out_path = args.out or default_out

    if args.reduce_shards is not None:
        files = sorted(glob.glob(os.path.join(args.reduce_shards, "*", f"shard_{args.mode}.csv")))
        if not files:
            raise RuntimeError(f"No shard files found under {args.reduce_shards}")
        dfs = [pd.read_csv(f) for f in files]
        df = pd.concat(dfs, ignore_index=True)
        sort_cols = ["N", "J", "p", "q", "sigma_tau", "dist", "rho_eps", "corr_alpha_tau"]
        df = df.drop_duplicates(subset=sort_cols).sort_values(sort_cols).reset_index(drop=True)
        os.makedirs(os.path.dirname(out_path), exist_ok=True)
        df.to_csv(out_path, index=False)
        print(f"Reduced {len(files)} shards -> {len(df)} rows saved to {out_path}")
        return

    tasks = build_tasks(args.mode)
    if args.parallel:
        idx = int(os.environ["VMPARALLEL_INSTANCE_INDEX"])
        total = int(os.environ["VMPARALLEL_TOTAL_INSTANCES"])
        shard_dir = os.environ["VMPARALLEL_INSTANCE_DIR"]
        mine = tasks[idx::total]
        save_path = os.path.join(shard_dir, f"shard_{args.mode}.csv")
    else:
        idx, total = 0, 1
        mine = tasks
        save_path = out_path
        os.makedirs(os.path.dirname(save_path), exist_ok=True)

    t0 = time.time()
    all_rows: list[dict[str, Any]] = []
    for t in mine:
        all_rows.extend(run_base_cell(**t, n_reps=args.reps))

    df = pd.DataFrame(all_rows)
    df.to_csv(save_path, index=False)
    print(f"worker {idx}/{total} [{args.mode}]: {len(mine)} base cells -> {len(df)} rows in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
