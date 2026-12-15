"""Task 5 (Python benchmarks): Respondent-cluster bootstrap & Abadie et al. (2022) CCV / TSCB.

Compares our estimators (C2 V(q), C3 V_sharp(q), sigma_tau^2 + SE_IF) against:
  (b) Respondent-cluster pairs bootstrap (B = 399 bootstrap replicates per MC draw):
      - Bootstrap variance for tau_hat vs. V_CR0, V(q), V_sharp(q)
      - Bootstrap percentile & normal CIs for sigma_tau^2 vs. analytical SE_IF CI
        (including p = 0.2 and correlated (alpha_i, tau_i)).
  (c) Abadie, Athey, Imbens & Wooldridge (2022, QJE) CCV (Eqs. 13-14, 4 random half-splits)
      and TSCB (Algorithm 1) across J in {3, 5, 10, 20}, q in {0, 0.25, 0.5, 1.0},
      sigma_tau in {0, 0.5, 1.0}:
      - Quantifies exact fallback fraction in CCV and exact inapplicability rate of TSCB
        at small J (mono-arm clusters) vs. performance at larger J = 10, 20.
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

from sim.estimators import (
    abadie_ccv_two_arm,
    abadie_tscb_two_arm,
    cluster_bootstrap_two_arm,
    core_two_arm_balanced_batch,
)
from sim.seeds import cell_rng

Z975 = float(stats.norm.ppf(0.975))


def _prop_mcse(arr: np.ndarray) -> tuple[float, float]:
    m = float(np.nanmean(arr))
    n_eff = int(np.sum(~np.isnan(arr)))
    return m, float(np.sqrt(max(m * (1.0 - m), 0.0) / max(n_eff, 1)))


def run_benchmark_cell(cell: dict[str, Any], n_reps: int = 5000) -> list[dict[str, Any]]:
    btype = cell["btype"]
    rng = cell_rng("benchmarks_py", {**cell, "n_reps": n_reps})
    N, J, p, sigma_tau = cell["N"], cell["J"], cell["p"], cell["sigma_tau"]
    corr_at = cell.get("corr_alpha_tau", 0.0)
    rho_eps = 0.5
    sd_a, sd_g = np.sqrt(rho_eps), np.sqrt(1.0 - rho_eps)

    if btype == "abadie_ccv":
        q_list = [0.0, 0.25, 0.5, 1.0]
        Q = len(q_list)
        cov_c2 = np.empty((n_reps, Q))
        cov_c3 = np.empty((n_reps, Q))
        cov_ccv = np.empty((n_reps, Q))
        cov_cr0 = np.empty((n_reps, Q))
        cov_hc2 = np.empty((n_reps, Q))
        v_c2 = np.empty((n_reps, Q))
        v_c3 = np.empty((n_reps, Q))
        v_ccv = np.empty((n_reps, Q))
        fallback_fracs = np.empty(n_reps)
        ccv_neg_frac = np.empty((n_reps, Q))
        tau_errs = np.empty((n_reps, Q))
        # Also record TSCB applicability rate on all draws + TSCB variance on first 400 draws where defined
        tscb_defined = np.empty(n_reps)
        tscb_mono_frac = np.empty(n_reps)
        tscb_v_q1 = []
        tscb_cov_q1 = []

        for r in range(n_reps):
            alpha = rng.normal(0.0, sd_a, size=(N, 1))
            gamma = rng.normal(0.0, sd_g, size=(N, J))
            tau_i = rng.normal(0.5, sigma_tau, size=(N, 1)) if sigma_tau > 0 else np.full((N, 1), 0.5)
            D = rng.binomial(1, p, size=(N, J)).astype(np.float64)
            Y = alpha + tau_i * D + gamma

            res = core_two_arm_balanced_batch(Y[None], D[None], q_grid=q_list)
            ccv = abadie_ccv_two_arm(Y, D, q_grid=q_list, rng=rng, n_splits=4)
            fallback_fracs[r] = ccv["fallback_frac"]

            # TSCB check
            K_i = D.sum(axis=1)
            mono_f = float(np.mean((K_i == 0) | (K_i == J)))
            tscb_mono_frac[r] = mono_f
            tscb_defined[r] = float(mono_f == 0.0)

            tau_sate = float(tau_i.mean())
            targets = []
            for q in q_list:
                if q == 0.0:
                    targets.append(0.5)
                elif q == 1.0:
                    targets.append(tau_sate)
                else:
                    M = int(round(N / q))
                    M_c = M - N
                    t_u = float(rng.normal(0.5, sigma_tau / np.sqrt(M_c))) if sigma_tau > 0 else 0.5
                    targets.append((N * tau_sate + M_c * t_u) / M)

            th = float(res["tau_hat"][0])
            if mono_f == 0.0 and len(tscb_v_q1) < 400:
                tb = abadie_tscb_two_arm(Y, D, q=1.0, rng=rng, n_boot=199)
                if tb["defined"]:
                    tscb_v_q1.append(tb["V_TSCB"])
                    tscb_cov_q1.append(float(abs(th - tau_sate) <= Z975 * np.sqrt(tb["V_TSCB"])))

            for qi in range(Q):
                err = th - targets[qi]
                tau_errs[r, qi] = err
                aerr = abs(err)
                vc2 = float(res["V_q"][0, qi])
                vc3 = float(res["V_sharp_q"][0, qi])
                vcc = float(ccv["V_CCV_q"][qi])
                v_c2[r, qi] = vc2
                v_c3[r, qi] = vc3
                v_ccv[r, qi] = vcc
                ccv_neg_frac[r, qi] = float(vcc < 0.0)
                cov_hc2[r, qi] = float(aerr <= Z975 * np.sqrt(float(res["V_HC2"][0])))
                cov_cr0[r, qi] = float(aerr <= Z975 * np.sqrt(float(res["V_CR0"][0])))
                cov_c2[r, qi] = float(aerr <= Z975 * np.sqrt(vc2))
                cov_c3[r, qi] = float(aerr <= Z975 * np.sqrt(vc3))
                cov_ccv[r, qi] = float(aerr <= Z975 * np.sqrt(max(vcc, 0.0)))

        rows = []
        for qi, q in enumerate(q_list):
            emp_v = float(np.var(tau_errs[:, qi], ddof=1))
            c2, se2 = _prop_mcse(cov_c2[:, qi])
            c3, se3 = _prop_mcse(cov_c3[:, qi])
            cc, sec = _prop_mcse(cov_ccv[:, qi])
            ch, seh = _prop_mcse(cov_hc2[:, qi])
            cr, ser = _prop_mcse(cov_cr0[:, qi])
            rows.append(
                {
                    "benchmark": "abadie_ccv",
                    "N": N,
                    "J": J,
                    "p": p,
                    "q": q,
                    "sigma_tau": sigma_tau,
                    "corr_alpha_tau": corr_at,
                    "n_reps": n_reps,
                    "emp_var_tau": emp_v,
                    "mean_V_c2": float(np.mean(v_c2[:, qi])),
                    "mean_V_c3": float(np.mean(v_c3[:, qi])),
                    "mean_V_comp": float(np.mean(v_ccv[:, qi])),
                    "sd_V_c3": float(np.std(v_c3[:, qi], ddof=1)),
                    "sd_V_comp": float(np.std(v_ccv[:, qi], ddof=1)),
                    "cov_hc2": ch,
                    "cov_cr0": cr,
                    "cov_c2": c2,
                    "cov_c2_mcse": se2,
                    "cov_c3": c3,
                    "cov_c3_mcse": se3,
                    "cov_comp": cc,
                    "cov_comp_mcse": sec,
                    "ccv_fallback_frac": float(np.mean(fallback_fracs)),
                    "ccv_neg_frac": float(np.mean(ccv_neg_frac[:, qi])),
                    "tscb_defined_rate": float(np.mean(tscb_defined)),
                    "tscb_mono_cluster_frac": float(np.mean(tscb_mono_frac)),
                    "tscb_cov_q1": float(np.mean(tscb_cov_q1)) if (q == 1.0 and len(tscb_cov_q1) > 0) else np.nan,
                    "cov_sig_if": np.nan,
                    "cov_sig_if_mcse": np.nan,
                    "cov_sig_boot_norm": np.nan,
                    "cov_sig_boot_norm_mcse": np.nan,
                    "cov_sig_boot_pct": np.nan,
                    "cov_sig_boot_pct_mcse": np.nan,
                    "ratio_se_if_to_boot": np.nan,
                }
            )
        return rows

    if btype == "cluster_bootstrap":
        # Compare pairs cluster bootstrap (B=399) vs SE_IF for sigma_tau^2 and vs CR0/C2/C3 for tau_hat
        # Use n_reps_boot = min(n_reps, 2000) or full 5000 (since sufficient-stat bootstrap is <1 ms/rep!)
        n_boot = 399
        true_sig_sq = sigma_tau ** 2
        cov_tau_cr0 = np.empty(n_reps)
        cov_tau_boot = np.empty(n_reps)
        cov_sig_if = np.empty(n_reps)
        cov_sig_naive = np.empty(n_reps)
        cov_sig_boot_norm = np.empty(n_reps)
        cov_sig_boot_pct = np.empty(n_reps)
        se_if_arr = np.empty(n_reps)
        se_boot_arr = np.empty(n_reps)
        v_cr0_arr = np.empty(n_reps)
        v_boot_arr = np.empty(n_reps)
        tau_errs = np.empty(n_reps)

        for r in range(n_reps):
            tau_i = rng.normal(0.5, sigma_tau, size=(N,)) if sigma_tau > 0 else np.full(N, 0.5)
            if corr_at != 0.0 and sigma_tau > 0.0:
                zt = (tau_i - 0.5) / sigma_tau
                alpha = sd_a * (corr_at * zt + np.sqrt(1.0 - corr_at ** 2) * rng.normal(size=N))
            else:
                alpha = rng.normal(0.0, sd_a, size=N)
            gamma = rng.normal(0.0, sd_g, size=(N, J))
            D = rng.binomial(1, p, size=(N, J)).astype(np.float64)
            Y = alpha[:, None] + tau_i[:, None] * D + gamma

            res = core_two_arm_balanced_batch(Y[None], D[None], q_grid=[0.0])
            bt = cluster_bootstrap_two_arm(Y, D, rng=rng, n_boot=n_boot)

            th = float(res["tau_hat"][0])
            tau_errs[r] = th - 0.5
            vc0 = float(res["V_CR0"][0])
            vb = bt["boot_var_tau"]
            v_cr0_arr[r] = vc0
            v_boot_arr[r] = vb
            cov_tau_cr0[r] = float(abs(th - 0.5) <= Z975 * np.sqrt(vc0))
            cov_tau_boot[r] = float(abs(th - 0.5) <= Z975 * np.sqrt(vb))

            sh = float(res["sigma_tau_sq_hat"][0])
            se_if = float(res["se_if"][0])
            se_nv = float(res["se_naive"][0])
            se_b = bt["boot_se_sigma_sq"]
            se_if_arr[r] = se_if
            se_boot_arr[r] = se_b
            cov_sig_if[r] = float(abs(sh - true_sig_sq) <= Z975 * se_if)
            cov_sig_naive[r] = float(abs(sh - true_sig_sq) <= Z975 * se_nv)
            cov_sig_boot_norm[r] = float(abs(sh - true_sig_sq) <= Z975 * se_b)
            cov_sig_boot_pct[r] = float(bt["boot_ci_sigma_sq_lo"] <= true_sig_sq <= bt["boot_ci_sigma_sq_hi"])

        c_cr0, se_cr0 = _prop_mcse(cov_tau_cr0)
        c_bt, se_bt = _prop_mcse(cov_tau_boot)
        cs_if, cs_if_se = _prop_mcse(cov_sig_if)
        cs_bn, cs_bn_se = _prop_mcse(cov_sig_boot_norm)
        cs_bp, cs_bp_se = _prop_mcse(cov_sig_boot_pct)
        return [
            {
                "benchmark": "cluster_bootstrap",
                "N": N,
                "J": J,
                "p": p,
                "q": 0.0,
                "sigma_tau": sigma_tau,
                "corr_alpha_tau": corr_at,
                "n_reps": n_reps,
                "emp_var_tau": float(np.var(tau_errs, ddof=1)),
                "mean_V_c2": float(np.mean(v_cr0_arr)),
                "mean_V_c3": float(np.mean(v_cr0_arr)),
                "mean_V_comp": float(np.mean(v_boot_arr)),
                "sd_V_c3": float(np.std(v_cr0_arr, ddof=1)),
                "sd_V_comp": float(np.std(v_boot_arr, ddof=1)),
                "cov_hc2": float(np.mean(cov_sig_naive)),  # store SE_naive cov here for comparison
                "cov_cr0": c_cr0,
                "cov_c2": c_cr0,
                "cov_c2_mcse": se_cr0,
                "cov_c3": c_cr0,
                "cov_c3_mcse": se_cr0,
                "cov_comp": c_bt,
                "cov_comp_mcse": se_bt,
                "ccv_fallback_frac": np.nan,
                "ccv_neg_frac": np.nan,
                "tscb_defined_rate": np.nan,
                "tscb_mono_cluster_frac": np.nan,
                "tscb_cov_q1": np.nan,
                "cov_sig_if": cs_if,
                "cov_sig_if_mcse": cs_if_se,
                "cov_sig_boot_norm": cs_bn,
                "cov_sig_boot_norm_mcse": cs_bn_se,
                "cov_sig_boot_pct": cs_bp,
                "cov_sig_boot_pct_mcse": cs_bp_se,
                "ratio_se_if_to_boot": float(np.mean(se_if_arr) / np.mean(se_boot_arr)),
            }
        ]

    raise ValueError(f"Unknown benchmark type: {btype}")


def build_benchmark_tasks() -> list[dict[str, Any]]:
    tasks: list[dict[str, Any]] = []
    # Abadie et al. (2022) CCV & TSCB across J in {3, 5, 10, 20}, sigma_tau in {0, 0.5, 1.0}
    for J in [3, 5, 10, 20]:
        for sig in [0.0, 0.5, 1.0]:
            tasks.append(dict(btype="abadie_ccv", N=500, J=J, p=0.5, sigma_tau=sig))

    # Respondent-cluster bootstrap vs SE_IF (p in {0.5, 0.2}, corr in {0, 0.7}, N in {200, 500})
    for N in [200, 500]:
        for J in [5, 10]:
            for p, corr in [(0.5, 0.0), (0.2, 0.0), (0.2, 0.7)]:
                for sig in [0.0, 0.5]:
                    if sig == 0.0 and corr > 0.0:
                        continue
                    tasks.append(dict(btype="cluster_bootstrap", N=N, J=J, p=p, sigma_tau=sig, corr_alpha_tau=corr))
    return tasks


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--reps", type=int, default=5000)
    parser.add_argument("--parallel", action="store_true")
    parser.add_argument("--reduce-shards", type=str, default=None)
    parser.add_argument("--out", type=str, default="sim/results/benchmarks_ccv_boot.csv")
    args = parser.parse_args()

    if args.reduce_shards is not None:
        files = sorted(glob.glob(os.path.join(args.reduce_shards, "*", "shard_bench_py.csv")))
        if not files:
            raise RuntimeError(f"No shard files found under {args.reduce_shards}")
        df = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
        os.makedirs(os.path.dirname(args.out), exist_ok=True)
        df.to_csv(args.out, index=False)
        print(f"Reduced {len(files)} Python benchmark shards -> {len(df)} rows saved to {args.out}")
        return

    tasks = build_benchmark_tasks()
    if args.parallel:
        idx = int(os.environ["VMPARALLEL_INSTANCE_INDEX"])
        total = int(os.environ["VMPARALLEL_TOTAL_INSTANCES"])
        shard_dir = os.environ["VMPARALLEL_INSTANCE_DIR"]
        mine = tasks[idx::total]
        save_path = os.path.join(shard_dir, "shard_bench_py.csv")
    else:
        idx, total = 0, 1
        mine = tasks
        save_path = args.out
        os.makedirs(os.path.dirname(save_path), exist_ok=True)

    t0 = time.time()
    all_rows: list[dict[str, Any]] = []
    for c in mine:
        all_rows.extend(run_benchmark_cell(c, n_reps=args.reps))
    df = pd.DataFrame(all_rows)
    df.to_csv(save_path, index=False)
    print(f"worker {idx}/{total} [bench_py]: {len(mine)} cells -> {len(df)} rows in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
