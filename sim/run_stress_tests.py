"""Task 4: Assumption stress tests & extensions (Spec Sections 2.3-2.6, 3; Props. 7-11).

Stress tests (all R = 5,000 replications, deterministic per-cell seeds):
  4a. First-order carryover (Prop. 11, Spec Section 3):
      - Pure additive lagged carryover (homogeneous & heterogeneous gamma_i, delta_i=0)
      - Homogeneous interactive carryover (delta_i = delta != 0, D_{i,0}=0 round-1 bias vs drop_round1)
      - Heterogeneous interactive carryover (D_{i,0}=0 and stationary D_{i,0}~Bern(p),
        uncorrelated and correlated with alpha_i): verifies exact Prop. 11 closed forms,
        non-adjacent recovery sigma_tau_sq_nonadj, and T_carry diagnostic power/size.
  4b. Round and fatigue effects (Prop. 7, Spec Section 2.3):
      - Additive baseline round shift lambda_j (pooled invariance & RFE variance reduction)
      - Round-varying treatment effects delta_j (exact downward pull -sum(delta_j^2)/(J(J-1))
        in pooled OLS, conservative V(q)/V_sharp(q), exact bias removal via RT).
  4c. Within-respondent effect noise (tau_ij = tau_i + eta_ij, bar_s_tau^2 > 0):
      - Composite null sigma_tau^2 = 0 (i.i.d. eta_ij), negative cross-round covariance
        sigma_tau^2 < 0 (zero-sum within-respondent contrasts), and mixed persistent + noise.
      - Verifies V(q), V_sharp(q), V_lin(q) coverage & T vs T_IF size.
  4d. Informative unequal J_i & Attrition (Props. 3(d), 4(d)):
      - Unequal J_i in {1, 2, 5, 10} correlated with sigma_tau_i^2 and (alpha_i, tau_i):
        verifies respondent-scaled V_sharp(q) passes while naive global n_S/P_S fails, and
        full unequal-J_i IF SE_IF achieves exact ~95% CI coverage at q=0 while SE_naive fails!
      - MCAR attrition vs. treatment-induced attrition.
  4e. Small samples N in {50, 75, 100} and CR2 + t_{N-1} (Prop. 9, Spec Section 2.5):
      - Balanced & unequal J_i, rho_eps in {0.5, 0.9}, sigma_tau in {0, 0.5}:
        verifies C_CR2 removes leading O(N^-2) negative leverage bias of C, and t_{N-1}
        intervals/tests pass coverage and size tolerances.
  4f. Respondent Fixed Effects & Pre-treatment Covariates (Prop. 8, Rem. 7, Spec Section 2.4):
      - FE across J in {2, 3, 5, 10}, p in {0.5, 0.2}, sigma_tau in {0, 0.5}:
        verifies empirical dropout matches p^J + (1-p)^J, J=2 returns NaN guard,
        unadjusted C_FE fails while DF-adjusted C_FE^adj & sigma_tau_sq_fe pass for J>=3,
        and Rem. 7 guardrail when bar_s_tau^2 > 0 at J=3, p=0.2 < 1/3!
      - Additive covariates (variance reduction, preserves sigma_tau^2) and Lin-interacted
        covariates (recovers residual sigma_{tau|Z}^2).
  4g. Survey weights (Prop. 10, Spec Section 2.6):
      - Poisson sampling with unequal pi_i in {0.1, 0.5} correlated with sigma_tau_i^2:
        verifies linear-weighted Hajek sigma_tau_sq_w unbiased vs biased naive w_i^2,
        and V_w(pi), V_sharp_w(pi) pass 95% coverage.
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
    carryover_diagnostic_batch,
    core_two_arm_balanced_batch,
    core_two_arm_general,
    multi_attribute_estimator,
    respondent_fe_balanced_batch,
    round_effects_balanced_batch,
    survey_weighted_estimator,
)
from sim.seeds import cell_rng

Z975 = float(stats.norm.ppf(0.975))
Z95 = float(stats.norm.ppf(0.95))


def _prop_mcse(arr: np.ndarray) -> tuple[float, float]:
    m = float(np.nanmean(arr))
    n_eff = int(np.sum(~np.isnan(arr)))
    return m, float(np.sqrt(max(m * (1.0 - m), 0.0) / max(n_eff, 1)))


STRESS_COLUMNS = [
    "stress_group",
    "scenario",
    "estimator",
    "N",
    "J",
    "p",
    "q",
    "n_reps",
    "true_target",
    "mean_est",
    "bias",
    "mcse_est",
    "rmse",
    "comparator_est_mean",
    "aux_target",
    "aux_mean",
    "aux_mcse",
    "aux2_mean",
    "cov_main",
    "cov_main_mcse",
    "cov_alt",
    "cov_alt_mcse",
    "cov_sig_if",
    "cov_sig_if_mcse",
    "cov_sig_naive",
    "cov_sig_naive_mcse",
    "pass_sig_if_ci",
    "rej_rate",
    "rej_mcse",
    "diag_rej_rate",
    "diag_rej_mcse",
    "pass_flag",
]


def _make_row(fields: dict[str, Any]) -> dict[str, Any]:
    row = {col: np.nan for col in STRESS_COLUMNS}
    row.update(fields)
    return row


def run_stress_task(task: dict[str, Any], n_reps: int = 5000) -> list[dict[str, Any]]:
    kind = task["kind"]
    rng = cell_rng("stress_tests", {**task, "n_reps": n_reps})
    rows: list[dict[str, Any]] = []

    # -------------------------------------------------------------------------
    # 4a. First-order carryover (Prop. 11, Spec Section 3)
    # -------------------------------------------------------------------------
    if kind == "carryover":
        N, J, p = task["N"], task["J"], task["p"]
        mode = task["mode"]
        # modes: "add_hom", "add_het", "inter_hom_d0", "inter_het_uncorr_d0", "inter_het_corr_d0", "inter_het_stat"
        batch_size = 200
        sig_pool = np.empty(n_reps)
        sig_adj = np.empty(n_reps)
        sig_nonadj = np.empty(n_reps)
        rej_carry = np.empty(n_reps)
        rej_T = np.empty(n_reps)
        cov_c2 = np.empty(n_reps)
        cov_c3 = np.empty(n_reps)

        # True theoretical limits from Prop. 11
        c_fac = ((J - 1.0) / J) * p
        if mode == "add_hom":
            true_sig_direct, theory_pool_lim, theory_nonadj_lim = 0.0, 0.0, 0.0
            drop_r1 = True
        elif mode == "add_het":
            true_sig_direct, theory_pool_lim, theory_nonadj_lim = 0.25, 0.25, 0.25
            drop_r1 = True
        elif mode == "inter_hom_d0":
            # gamma = 0.5, delta = -0.8, tau_i = 0.5 (const), alpha_i ~ N(0, 0.5)
            gam, delt = 0.5, -0.8
            true_sig_direct = 0.0
            theory_pool_lim = -(delt * p * ((J - 3.0) * delt * p + 2.0 * delt + 2.0 * gam)) / (J * J * (J - 1.0))
            theory_nonadj_lim = 0.0
            drop_r1 = True
        elif mode == "inter_het_uncorr_d0":
            # tau_i = 0.5 (const), gamma_i = 0, delta_i ~ N(0, 0.6^2) independent of alpha_i
            var_d = 0.36
            true_sig_direct = 0.0
            # Prop 11(b)(i): Var(c*delta_i) + (2/J)*(1-p)*c*Var(delta_i) - p/(J^2(J-1))*((J-3)p + 2)*Var(delta_i)
            theory_pool_lim = (
                (c_fac ** 2) * var_d
                + (2.0 / J) * (1.0 - p) * c_fac * var_d
                - (p / (J * J * (J - 1.0))) * ((J - 3.0) * p + 2.0) * var_d
            )
            theory_nonadj_lim = (p ** 2) * var_d  # Var(tau_i + p*delta_i) on post-round-1
            drop_r1 = True
        elif mode == "inter_het_corr_d0":
            # alpha_i ~ N(0, 0.5), delta_i = 0.7 * alpha_i + N(0, 0.25), tau_i = 0.5 (const), gamma_i = 0
            cov_ad = 0.7 * 0.5
            var_d = (0.7 ** 2) * 0.5 + 0.25
            true_sig_direct = 0.0
            theory_pool_lim = (
                (c_fac ** 2) * var_d
                + (2.0 / J) * (cov_ad + (1.0 - p) * c_fac * var_d)
                - (p / (J * J * (J - 1.0))) * ((J - 3.0) * p + 2.0) * var_d
            )
            theory_nonadj_lim = (p ** 2) * var_d
            drop_r1 = True
        elif mode == "inter_het_stat":
            # Stationary D_{i,0} ~ Bern(p), alpha_i ~ N(0, 0.5), delta_i = 0.7*alpha_i + N(0, 0.25), tau_i ~ N(0.5, 0.25)
            cov_ad = 0.7 * 0.5
            var_d = (0.7 ** 2) * 0.5 + 0.25
            true_sig_direct = 0.25
            # Prop 11(b)(iii): Var(tau_i + p*delta_i) + (2/J)*(Cov(alpha,delta) + p(1-p)Var(delta))
            theory_pool_lim = (0.25 + (p ** 2) * var_d) + (2.0 / J) * (cov_ad + p * (1.0 - p) * var_d)
            theory_nonadj_lim = 0.25 + (p ** 2) * var_d
            drop_r1 = False
        else:
            raise ValueError(mode)

        done = 0
        while done < n_reps:
            b = min(batch_size, n_reps - done)
            alpha = rng.normal(0.0, np.sqrt(0.5), size=(b, N, 1))
            eps = rng.normal(0.0, np.sqrt(0.5), size=(b, N, J))
            D = rng.binomial(1, p, size=(b, N, J)).astype(np.float64)
            if mode == "inter_het_stat":
                D0 = rng.binomial(1, p, size=(b, N, 1)).astype(np.float64)
            else:
                D0 = np.zeros((b, N, 1), dtype=np.float64)
            D_lag = np.concatenate([D0, D[:, :, :-1]], axis=2)

            if mode == "add_hom":
                tau_i = np.full((b, N, 1), 0.5)
                gamma_i = np.full((b, N, 1), 0.8)
                delta_i = np.zeros((b, N, 1))
                target_tau = 0.5
            elif mode == "add_het":
                tau_i = rng.normal(0.5, 0.5, size=(b, N, 1))
                gamma_i = rng.normal(0.5, 0.6, size=(b, N, 1))
                delta_i = np.zeros((b, N, 1))
                target_tau = 0.5
            elif mode == "inter_hom_d0":
                tau_i = np.full((b, N, 1), 0.5)
                gamma_i = np.full((b, N, 1), 0.5)
                delta_i = np.full((b, N, 1), -0.8)
                target_tau = 0.5 + c_fac * (-0.8)
            elif mode == "inter_het_uncorr_d0":
                tau_i = np.full((b, N, 1), 0.5)
                gamma_i = np.zeros((b, N, 1))
                delta_i = rng.normal(0.0, 0.6, size=(b, N, 1))
                target_tau = 0.5
            elif mode == "inter_het_corr_d0":
                tau_i = np.full((b, N, 1), 0.5)
                gamma_i = np.zeros((b, N, 1))
                delta_i = 0.7 * alpha + rng.normal(0.0, 0.5, size=(b, N, 1))
                target_tau = 0.5
            elif mode == "inter_het_stat":
                tau_i = rng.normal(0.5, 0.5, size=(b, N, 1))
                gamma_i = np.zeros((b, N, 1))
                delta_i = 0.7 * alpha + rng.normal(0.0, 0.5, size=(b, N, 1))
                target_tau = 0.5

            Y = alpha + eps + tau_i * D + gamma_i * D_lag + delta_i * D * D_lag
            res = core_two_arm_balanced_batch(Y, D, q_grid=[0.0])
            diag = carryover_diagnostic_batch(Y, D, drop_round1=drop_r1)

            sl = slice(done, done + b)
            sig_pool[sl] = res["sigma_tau_sq_hat"]
            sig_adj[sl] = diag["sigma_tau_sq_adj"]
            sig_nonadj[sl] = diag["sigma_tau_sq_nonadj"]
            rej_carry[sl] = (diag["p_val_carry"] < 0.05).astype(np.float64)
            rej_T[sl] = (res["T_simple"] > Z95).astype(np.float64)
            err = np.abs(res["tau_hat"] - target_tau)
            cov_c2[sl] = (err <= Z975 * np.sqrt(res["V_q"][:, 0])).astype(np.float64)
            cov_c3[sl] = (err <= Z975 * np.sqrt(res["V_sharp_q"][:, 0])).astype(np.float64)
            done += b

        c2, se2 = _prop_mcse(cov_c2)
        c3, se3 = _prop_mcse(cov_c3)
        rT, rT_se = _prop_mcse(rej_T)
        rc, rc_se = _prop_mcse(rej_carry)
        rows.append(
            {
                "stress_group": "carryover",
                "scenario": f"carryover_{mode}_p{p}",
                "estimator": "pooled_and_diag",
                "N": N,
                "J": str(J),
                "p": p,
                "q": 0.0,
                "n_reps": n_reps,
                "true_target": theory_pool_lim,
                "mean_est": float(np.mean(sig_pool)),
                "bias": float(np.mean(sig_pool) - theory_pool_lim),
                "mcse_est": float(np.std(sig_pool, ddof=1) / np.sqrt(n_reps)),
                "rmse": float(np.sqrt(np.mean((sig_pool - true_sig_direct) ** 2))),
                "aux_target": theory_nonadj_lim,
                "aux_mean": float(np.mean(sig_nonadj)),
                "aux_mcse": float(np.std(sig_nonadj, ddof=1) / np.sqrt(n_reps)),
                "aux2_mean": float(np.mean(sig_adj)),
                "cov_main": c2,
                "cov_main_mcse": se2,
                "cov_alt": c3,
                "cov_alt_mcse": se3,
                "rej_rate": rT,
                "rej_mcse": rT_se,
                "diag_rej_rate": rc,
                "diag_rej_mcse": rc_se,
                "pass_flag": bool(abs(np.mean(sig_pool) - theory_pool_lim) <= 3.5 * np.std(sig_pool, ddof=1) / np.sqrt(n_reps) + 0.005),
            }
        )
        return rows

    # -------------------------------------------------------------------------
    # 4b. Round & fatigue effects (Prop. 7, Spec Section 2.3)
    # -------------------------------------------------------------------------
    if kind == "round_fatigue":
        N, J, p = task["N"], task["J"], task["p"]
        mode = task["mode"]  # "additive_lambda" or "round_varying_delta"
        sigma_tau = task["sigma_tau"]
        j_idx = np.arange(J, dtype=np.float64)
        lam_j = (1.5 * (j_idx / (J - 1.0) - 0.5)) if mode == "additive_lambda" else np.zeros(J)
        # Round-varying treatment effect fatigue: delta_j spans +0.75 to -0.75 (mean 0)
        delta_j = (1.5 * (0.5 - j_idx / (J - 1.0))) if mode == "round_varying_delta" else np.zeros(J)
        # Theoretical pooled downward pull: -sum(delta_j^2) / (J(J-1))
        pull_theory = -float(np.sum(delta_j ** 2) / (J * (J - 1.0)))
        true_sig_dem = sigma_tau ** 2
        true_sig_pool = true_sig_dem + pull_theory

        batch_size = 200
        res_store = {m: {"sig": np.empty(n_reps), "tau": np.empty(n_reps), "c2": np.empty(n_reps), "c3": np.empty(n_reps), "rej": np.empty(n_reps)}
                     for m in ["pooled", "rfe", "rt"]}
        done = 0
        while done < n_reps:
            b = min(batch_size, n_reps - done)
            alpha = rng.normal(0.0, np.sqrt(0.5), size=(b, N, 1))
            eps = rng.normal(0.0, np.sqrt(0.5), size=(b, N, J))
            tau_i = rng.normal(0.5, sigma_tau, size=(b, N, 1)) if sigma_tau > 0 else np.full((b, N, 1), 0.5)
            D = rng.binomial(1, p, size=(b, N, J)).astype(np.float64)
            Y = alpha + lam_j[None, None, :] + (tau_i + delta_j[None, None, :]) * D + eps
            tau_sate = tau_i.mean(axis=(1, 2))  # since mean(delta_j) == 0

            rp = core_two_arm_balanced_batch(Y, D, q_grid=[0.0, 1.0])
            rr = round_effects_balanced_batch(Y, D, q_grid=[0.0, 1.0])

            sl = slice(done, done + b)
            for m, th, v2, v3, ss, tt in [
                ("pooled", rp["tau_hat"], rp["V_q"][:, 1], rp["V_sharp_q"][:, 1], rp["sigma_tau_sq_hat"], rp["T_simple"]),
                ("rfe", rr["tau_rfe"], rr["V_rfe_q"][:, 1], rr["V_rfe_sharp_q"][:, 1], rr["sigma_tau_sq_rfe"], rr["T_rfe"]),
                ("rt", rr["tau_rt"], rr["V_rt_q"][:, 1], rr["V_rt_sharp_q"][:, 1], rr["sigma_tau_sq_rt"], rr["T_rt"]),
            ]:
                res_store[m]["tau"][sl] = th - tau_sate
                res_store[m]["sig"][sl] = ss
                res_store[m]["c2"][sl] = (np.abs(th - tau_sate) <= Z975 * np.sqrt(v2)).astype(np.float64)
                res_store[m]["c3"][sl] = (np.abs(th - tau_sate) <= Z975 * np.sqrt(v3)).astype(np.float64)
                res_store[m]["rej"][sl] = (tt > Z95).astype(np.float64)
            done += b

        for m in ["pooled", "rfe", "rt"]:
            d = res_store[m]
            c2, se2 = _prop_mcse(d["c2"])
            c3, se3 = _prop_mcse(d["c3"])
            rT, rT_se = _prop_mcse(d["rej"])
            targ = true_sig_dem if m == "rt" else true_sig_pool
            rows.append(
                {
                    "stress_group": "round_fatigue",
                    "scenario": f"round_{mode}_sig{sigma_tau}",
                    "estimator": m,
                    "N": N,
                    "J": str(J),
                    "p": p,
                    "q": 1.0,
                    "n_reps": n_reps,
                    "true_target": targ,
                    "mean_est": float(np.mean(d["sig"])),
                    "bias": float(np.mean(d["sig"]) - targ),
                    "mcse_est": float(np.std(d["sig"], ddof=1) / np.sqrt(n_reps)),
                    "rmse": float(np.sqrt(np.mean((d["sig"] - true_sig_dem) ** 2))),
                    "aux_target": pull_theory,
                    "aux_mean": float(np.sqrt(np.mean(d["tau"] ** 2))),  # tau RMSE
                    "aux_mcse": float(np.std(d["sig"], ddof=1)),  # sigma_sq SD
                    "aux2_mean": np.nan,
                    "cov_main": c2,
                    "cov_main_mcse": se2,
                    "cov_alt": c3,
                    "cov_alt_mcse": se3,
                    "rej_rate": rT,
                    "rej_mcse": rT_se,
                    "diag_rej_rate": np.nan,
                    "diag_rej_mcse": np.nan,
                    "pass_flag": bool(c2 >= 0.95 - 3.0 * se2 and c3 >= 0.95 - 3.0 * se3),
                }
            )
        return rows

    # -------------------------------------------------------------------------
    # 4c. Within-respondent effect noise (composite null, negative sigma_tau^2, mixed)
    # -------------------------------------------------------------------------
    if kind == "within_noise":
        N, J, p = task["N"], task["J"], task["p"]
        mode = task["mode"]  # "composite_null", "negative_cov", "mixed"
        batch_size = 200
        q_list = [0.0, 0.5, 1.0]
        sig_all = np.empty(n_reps)
        rej_T = np.empty(n_reps)
        rej_Tif = np.empty(n_reps)
        cov_c2 = np.empty((n_reps, 3))
        cov_c3 = np.empty((n_reps, 3))
        cov_lin = np.empty((n_reps, 3))
        min_vlin = np.inf

        if mode == "composite_null":
            # tau_ij = 0.5 + eta_ij with i.i.d. eta_ij ~ N(0, 1) -> Cov(tau_ij, tau_ik) = 0!
            true_sig = 0.0
            sd_tau, sd_eta = 0.0, 1.0
        elif mode == "negative_cov":
            # Zero-sum within-respondent contrasts: eta_ij = z_ij - bar_z_i with Var(z)=1
            # Cov(eta_ij, eta_ik) = -1/J (exact!)
            true_sig = -1.0 / J
            sd_tau, sd_eta = 0.0, 1.0
        else:
            true_sig = 0.25
            sd_tau, sd_eta = 0.5, 0.8

        done = 0
        while done < n_reps:
            b = min(batch_size, n_reps - done)
            alpha = rng.normal(0.0, np.sqrt(0.5), size=(b, N, 1))
            eps = rng.normal(0.0, np.sqrt(0.5), size=(b, N, J))
            tau_i = rng.normal(0.5, sd_tau, size=(b, N, 1)) if sd_tau > 0 else np.full((b, N, 1), 0.5)
            eta = rng.normal(0.0, sd_eta, size=(b, N, J))
            if mode == "negative_cov":
                eta = eta - eta.mean(axis=2, keepdims=True)
            tau_ij = tau_i + eta
            D = rng.binomial(1, p, size=(b, N, J)).astype(np.float64)
            Y = alpha + tau_ij * D + eps
            res = core_two_arm_balanced_batch(Y, D, q_grid=q_list)
            min_vlin = min(min_vlin, float(np.min(res["V_lin_q"])))

            tau_sate = tau_ij.mean(axis=(1, 2))
            var_bar_tau_i = (sd_tau ** 2) + (0.0 if mode == "negative_cov" else (sd_eta ** 2) / J)
            tau_pop05 = 0.5 * tau_sate + 0.5 * (
                rng.normal(0.5, np.sqrt(var_bar_tau_i / N), size=b) if var_bar_tau_i > 0 else np.full(b, 0.5)
            )
            targets = np.column_stack([np.full(b, 0.5), tau_pop05, tau_sate])

            sl = slice(done, done + b)
            sig_all[sl] = res["sigma_tau_sq_hat"]
            rej_T[sl] = (res["T_simple"] > Z95).astype(np.float64)
            rej_Tif[sl] = (res["T_if"] > Z95).astype(np.float64)
            for qi in range(3):
                err = np.abs(res["tau_hat"] - targets[:, qi])
                cov_c2[sl, qi] = (err <= Z975 * np.sqrt(res["V_q"][:, qi])).astype(np.float64)
                cov_c3[sl, qi] = (err <= Z975 * np.sqrt(res["V_sharp_q"][:, qi])).astype(np.float64)
                cov_lin[sl, qi] = (err <= Z975 * np.sqrt(res["V_lin_q"][:, qi])).astype(np.float64)
            done += b

        rT, rT_se = _prop_mcse(rej_T)
        rTif, rTif_se = _prop_mcse(rej_Tif)
        for qi, q in enumerate(q_list):
            c2, se2 = _prop_mcse(cov_c2[:, qi])
            c3, se3 = _prop_mcse(cov_c3[:, qi])
            cl, sel = _prop_mcse(cov_lin[:, qi])
            rows.append(
                {
                    "stress_group": "within_noise",
                    "scenario": f"within_{mode}_p{p}",
                    "estimator": "c2_c3_lin",
                    "N": N,
                    "J": str(J),
                    "p": p,
                    "q": q,
                    "n_reps": n_reps,
                    "true_target": true_sig,
                    "mean_est": float(np.mean(sig_all)),
                    "bias": float(np.mean(sig_all) - true_sig),
                    "mcse_est": float(np.std(sig_all, ddof=1) / np.sqrt(n_reps)),
                    "rmse": float(np.sqrt(np.mean((sig_all - true_sig) ** 2))),
                    "aux_target": 0.0,
                    "aux_mean": cl,  # V_lin coverage
                    "aux_mcse": sel,
                    "aux2_mean": min_vlin,
                    "cov_main": c2,
                    "cov_main_mcse": se2,
                    "cov_alt": c3,
                    "cov_alt_mcse": se3,
                    "rej_rate": rT,
                    "rej_mcse": rT_se,
                    "diag_rej_rate": rTif,
                    "diag_rej_mcse": rTif_se,
                    "pass_flag": bool(
                        c2 >= 0.95 - 3.0 * se2
                        and c3 >= 0.95 - 3.0 * se3
                        and cl >= 0.95 - 3.0 * sel
                        and (true_sig > 0 or rTif <= 0.05 + 3.0 * rTif_se)
                    ),
                }
            )
        return rows

    # -------------------------------------------------------------------------
    # 4d. Informative unequal J_i & Attrition (Props. 3(d), 4(d))
    # -------------------------------------------------------------------------
    if kind == "unequal_j":
        N, p = task["N"], task["p"]
        mode = task["mode"]  # "informative_het", "mcar_attrition", "treat_attrition"
        q_list = [0.0, 0.5, 1.0]

        # Build exact large superpopulation of M_pop = 200,000 for exact ground-truth PATE & sigma_tau^2
        # For informative_het: half respondents have J_i=2, sigma_tau_i=0.1, tau_mean=0.2;
        #   half have J_i=10, sigma_tau_i=1.2, tau_mean=1.0 (strong correlation between J_i, tau_i, sigma_tau_i^2, and alpha_i!)
        #   plus 10% have J_i=1 (boundary single-round respondents!).
        cov_c2 = np.empty((n_reps, 3))
        cov_c3_resp = np.empty((n_reps, 3))
        cov_c3_glob = np.empty((n_reps, 3))
        cov_sig_if = np.empty(n_reps)
        cov_sig_naive = np.empty(n_reps)
        sig_hat = np.empty(n_reps)
        tau_err_q0 = np.empty(n_reps)

        # Compute exact population constants analytically for informative_het:
        # Strata: s0 (prob 0.10, J=1, tau~N(0.0, 0.1^2)), s1 (prob 0.45, J=2, tau~N(0.2, 0.1^2)), s2 (prob 0.45, J=10, tau~N(1.0, 1.2^2))
        if mode == "informative_het":
            J_bar_pop = 0.10 * 1 + 0.45 * 2 + 0.45 * 10  # = 5.5
            P_bar_pop = 0.10 * 0 + 0.45 * 2 + 0.45 * 90  # = 41.4
            tau_pate_true = (0.10 * 1 * 0.0 + 0.45 * 2 * 0.2 + 0.45 * 10 * 1.0) / J_bar_pop  # 4.68 / 5.5
            # Pair-weighted E[P_i (tau_i - tau_pate)^2] / P_bar_pop
            e_sq_1 = 0.01 + (0.2 - tau_pate_true) ** 2
            e_sq_2 = 1.44 + (1.0 - tau_pate_true) ** 2
            sig_true_pop = (0.45 * 2 * e_sq_1 + 0.45 * 90 * e_sq_2) / P_bar_pop
        else:
            tau_pate_true = 0.5
            sig_true_pop = 0.25

        for r in range(n_reps):
            if mode == "informative_het":
                grp = rng.choice([0, 1, 2], size=N, p=[0.10, 0.45, 0.45])
                J_i = np.where(grp == 0, 1, np.where(grp == 1, 2, 10))
                tau_i = np.where(
                    grp == 0,
                    rng.normal(0.0, 0.1, size=N),
                    np.where(grp == 1, rng.normal(0.2, 0.1, size=N), rng.normal(1.0, 1.2, size=N)),
                )
                alpha_i = 0.6 * (tau_i - tau_pate_true) + rng.normal(0.0, 0.5, size=N)
                resp_id = np.repeat(np.arange(N), J_i)
                D = rng.binomial(1, p, size=resp_id.shape[0]).astype(np.float64)
                Y = alpha_i[resp_id] + tau_i[resp_id] * D + rng.normal(0.0, np.sqrt(0.5), size=resp_id.shape[0])

                # Unsampled complement of N respondents for q=0.5
                grp_u = rng.choice([0, 1, 2], size=N, p=[0.10, 0.45, 0.45])
                J_u = np.where(grp_u == 0, 1, np.where(grp_u == 1, 2, 10))
                tau_u = np.where(
                    grp_u == 0,
                    rng.normal(0.0, 0.1, size=N),
                    np.where(grp_u == 1, rng.normal(0.2, 0.1, size=N), rng.normal(1.0, 1.2, size=N)),
                )
                tau_sate = float(np.sum(J_i * tau_i) / np.sum(J_i))
                tau_pop05 = float((np.sum(J_i * tau_i) + np.sum(J_u * tau_u)) / (np.sum(J_i) + np.sum(J_u)))
            else:
                # 10 planned rounds with attrition after each round
                J_max = 10
                tau_i = rng.normal(0.5, 0.5, size=N)
                alpha_i = rng.normal(0.0, np.sqrt(0.5), size=N)
                D_full = rng.binomial(1, p, size=(N, J_max)).astype(np.float64)
                Y_full = alpha_i[:, None] + tau_i[:, None] * D_full + rng.normal(0.0, np.sqrt(0.5), size=(N, J_max))
                keep_rows_r, keep_rows_d, keep_rows_y = [], [], []
                J_obs = np.ones(N, dtype=int)
                for i in range(N):
                    j_stop = J_max
                    for j in range(J_max - 1):
                        if mode == "mcar_attrition":
                            p_drop = 0.12
                        else:
                            # Treatment-induced & outcome-dependent attrition (violates MCAR!)
                            p_drop = 0.25 if (D_full[i, j] == 1.0 and Y_full[i, j] < 0.5) else 0.04
                        if rng.uniform() < p_drop:
                            j_stop = j + 1
                            break
                    J_obs[i] = j_stop
                    keep_rows_r.append(np.full(j_stop, i, dtype=int))
                    keep_rows_d.append(D_full[i, :j_stop])
                    keep_rows_y.append(Y_full[i, :j_stop])
                resp_id = np.concatenate(keep_rows_r)
                D = np.concatenate(keep_rows_d)
                Y = np.concatenate(keep_rows_y)
                tau_sate = float(np.sum(J_obs * tau_i) / np.sum(J_obs))
                tau_pop05 = 0.5 * tau_sate + 0.5 * float(rng.normal(0.5, 0.5 / np.sqrt(N)))

            res = core_two_arm_general(resp_id, D, Y, q=q_list)
            sig_hat[r] = res["sigma_tau_sq_hat"]
            tau_err_q0[r] = res["tau_hat"] - tau_pate_true
            cov_sig_if[r] = float(abs(res["sigma_tau_sq_hat"] - sig_true_pop) <= Z975 * res["se_if"])
            cov_sig_naive[r] = float(abs(res["sigma_tau_sq_hat"] - sig_true_pop) <= Z975 * res["se_naive"])
            targets = [tau_pate_true, tau_pop05, tau_sate]
            for qi in range(3):
                err = abs(res["tau_hat"] - targets[qi])
                cov_c2[r, qi] = float(err <= Z975 * np.sqrt(res["V_q"][qi]))
                cov_c3_resp[r, qi] = float(err <= Z975 * np.sqrt(res["V_sharp_q"][qi]))
                cov_c3_glob[r, qi] = float(err <= Z975 * np.sqrt(res["V_sharp_global_naive_q"][qi]))

        cs_if, cs_if_se = _prop_mcse(cov_sig_if)
        cs_nv, cs_nv_se = _prop_mcse(cov_sig_naive)
        pass_sig_if = bool(cs_if >= 0.95 - 3.0 * cs_if_se)
        for qi, q in enumerate(q_list):
            c2, se2 = _prop_mcse(cov_c2[:, qi])
            c3r, se3r = _prop_mcse(cov_c3_resp[:, qi])
            c3g, se3g = _prop_mcse(cov_c3_glob[:, qi])
            rows.append(
                _make_row(
                    {
                        "stress_group": "unequal_j_attrition",
                        "scenario": f"{mode}_p{p}",
                        "estimator": "resp_scaled_vs_global",
                        "N": N,
                        "J": "unequal",
                        "p": p,
                        "q": q,
                        "n_reps": n_reps,
                        "true_target": sig_true_pop,
                        "mean_est": float(np.mean(sig_hat)),
                        "bias": float(np.mean(sig_hat) - sig_true_pop),
                        "mcse_est": float(np.std(sig_hat, ddof=1) / np.sqrt(n_reps)),
                        "rmse": float(np.sqrt(np.mean((sig_hat - sig_true_pop) ** 2))),
                        "aux_target": 0.95,
                        "aux_mean": c3g,  # global naive n_S/P_S coverage
                        "aux_mcse": se3g,
                        "aux2_mean": float(np.mean(tau_err_q0)),  # tau bias
                        "cov_main": c2,
                        "cov_main_mcse": se2,
                        "cov_alt": c3r,
                        "cov_alt_mcse": se3r,
                        "cov_sig_if": cs_if,
                        "cov_sig_if_mcse": cs_if_se,
                        "cov_sig_naive": cs_nv,
                        "cov_sig_naive_mcse": cs_nv_se,
                        "pass_sig_if_ci": pass_sig_if,
                        "rej_rate": np.nan,
                        "rej_mcse": np.nan,
                        "diag_rej_rate": np.nan,
                        "diag_rej_mcse": np.nan,
                        "pass_flag": bool(c2 >= 0.95 - 3.0 * se2 and c3r >= 0.95 - 3.0 * se3r),
                    }
                )
            )
        return rows

    # -------------------------------------------------------------------------
    # 4e. Small samples N in {50, 75, 100} and CR2 + t_{N-1} (Prop. 9, Spec 2.5)
    # -------------------------------------------------------------------------
    if kind == "small_n_cr2":
        N, J, rho_eps, sigma_tau = task["N"], task["J"], task["rho_eps"], task["sigma_tau"]
        unequal_flag = task.get("unequal", False)
        p = 0.5
        q_list = [0.0, 0.5, 1.0]
        t_crit_975 = float(stats.t.ppf(0.975, df=N - 1))
        t_crit_95 = float(stats.t.ppf(0.95, df=N - 1))

        C_raw_arr = np.empty(n_reps)
        C_cr2_arr = np.empty(n_reps)
        sig_raw_arr = np.empty(n_reps)
        sig_cr2_arr = np.empty(n_reps)
        rej_T_norm = np.empty(n_reps)
        rej_T_cr2_t = np.empty(n_reps)
        cov_c2_norm = np.empty((n_reps, 3))
        cov_c3_norm = np.empty((n_reps, 3))
        cov_c2_cr2_t = np.empty((n_reps, 3))
        cov_c3_cr2_t = np.empty((n_reps, 3))

        sd_a, sd_g = np.sqrt(rho_eps), np.sqrt(1.0 - rho_eps)
        if not unequal_flag:
            batch_size = 250
            done = 0
            while done < n_reps:
                b = min(batch_size, n_reps - done)
                alpha = rng.normal(0.0, sd_a, size=(b, N, 1))
                gamma = rng.normal(0.0, sd_g, size=(b, N, J))
                tau_i = rng.normal(0.5, sigma_tau, size=(b, N, 1)) if sigma_tau > 0 else np.full((b, N, 1), 0.5)
                D = rng.binomial(1, p, size=(b, N, J)).astype(np.float64)
                Y = alpha + tau_i * D + gamma
                res = core_two_arm_balanced_batch(Y, D, q_grid=q_list, compute_cr2=True)

                tau_sate = tau_i.mean(axis=(1, 2))
                tau_pop05 = 0.5 * tau_sate + 0.5 * (rng.normal(0.5, sigma_tau / np.sqrt(N), size=b) if sigma_tau > 0 else np.full(b, 0.5))
                targets = np.column_stack([np.full(b, 0.5), tau_pop05, tau_sate])

                sl = slice(done, done + b)
                C_raw_arr[sl] = res["C"]
                C_cr2_arr[sl] = res["C_CR2"]
                sig_raw_arr[sl] = res["sigma_tau_sq_hat"]
                sig_cr2_arr[sl] = res["sigma_tau_sq_cr2"]
                rej_T_norm[sl] = (res["T_simple"] > Z95).astype(np.float64)
                rej_T_cr2_t[sl] = (res["T_cr2"] > t_crit_95).astype(np.float64)
                for qi in range(3):
                    err = np.abs(res["tau_hat"] - targets[:, qi])
                    cov_c2_norm[sl, qi] = (err <= Z975 * np.sqrt(res["V_q"][:, qi])).astype(np.float64)
                    cov_c3_norm[sl, qi] = (err <= Z975 * np.sqrt(res["V_sharp_q"][:, qi])).astype(np.float64)
                    cov_c2_cr2_t[sl, qi] = (err <= t_crit_975 * np.sqrt(res["V_CR2_q"][:, qi])).astype(np.float64)
                    cov_c3_cr2_t[sl, qi] = (err <= t_crit_975 * np.sqrt(res["V_sharp_CR2_q"][:, qi])).astype(np.float64)
                done += b
        else:
            for r in range(n_reps):
                grp = rng.choice([0, 1], size=N, p=[0.5, 0.5])
                J_i = np.where(grp == 0, 2, 10)
                tau_i = np.where(grp == 0, rng.normal(0.5, 0.1 * (sigma_tau > 0), size=N), rng.normal(0.5, sigma_tau, size=N))
                alpha_i = rng.normal(0.0, sd_a, size=N)
                resp_id = np.repeat(np.arange(N), J_i)
                D = rng.binomial(1, p, size=resp_id.shape[0]).astype(np.float64)
                Y = alpha_i[resp_id] + tau_i[resp_id] * D + rng.normal(0.0, sd_g, size=resp_id.shape[0])
                res = core_two_arm_general(resp_id, D, Y, q=q_list, compute_cr2=True)
                tau_sate = float(np.sum(J_i * tau_i) / np.sum(J_i))
                grp_u = rng.choice([0, 1], size=N, p=[0.5, 0.5])
                J_u = np.where(grp_u == 0, 2, 10)
                tau_u = np.where(grp_u == 0, rng.normal(0.5, 0.1 * (sigma_tau > 0), size=N), rng.normal(0.5, sigma_tau, size=N))
                tau_pop05 = float((np.sum(J_i * tau_i) + np.sum(J_u * tau_u)) / (np.sum(J_i) + np.sum(J_u)))
                targets = [0.5, tau_pop05, tau_sate]
                C_raw_arr[r] = res["C"]
                C_cr2_arr[r] = res.get("C_CR2", np.nan)
                sig_raw_arr[r] = res["sigma_tau_sq_hat"]
                sig_cr2_arr[r] = res.get("sigma_tau_sq_cr2", np.nan)
                rej_T_norm[r] = float(res["T_simple"] > Z95)
                rej_T_cr2_t[r] = float(res.get("T_cr2", np.nan) > t_crit_95)
                for qi in range(3):
                    err = abs(res["tau_hat"] - targets[qi])
                    cov_c2_norm[r, qi] = float(err <= Z975 * np.sqrt(res["V_q"][qi]))
                    cov_c3_norm[r, qi] = float(err <= Z975 * np.sqrt(res["V_sharp_q"][qi]))
                    cov_c2_cr2_t[r, qi] = float(err <= t_crit_975 * np.sqrt(res["V_CR2_q"][qi]))
                    cov_c3_cr2_t[r, qi] = float(err <= t_crit_975 * np.sqrt(res["V_sharp_CR2_q"][qi]))

        lead_bias_C = (
            -((J - 1.0) / ((N * J) ** 2 * p * (1.0 - p))) * (1.0 + rho_eps)
            if (sigma_tau == 0.0 and not unequal_flag)
            else np.nan
        )
        r_raw, r_raw_se = _prop_mcse(rej_T_norm)
        r_cr2, r_cr2_se = _prop_mcse(rej_T_cr2_t)
        for qi, q in enumerate(q_list):
            c2n, se2n = _prop_mcse(cov_c2_norm[:, qi])
            c3n, se3n = _prop_mcse(cov_c3_norm[:, qi])
            c2t, se2t = _prop_mcse(cov_c2_cr2_t[:, qi])
            c3t, se3t = _prop_mcse(cov_c3_cr2_t[:, qi])
            rows.append(
                _make_row(
                    {
                        "stress_group": "small_n_cr2",
                        "scenario": f"smallN{N}_J{'uneq' if unequal_flag else J}_rho{rho_eps}_sig{sigma_tau}",
                        "estimator": "cr2_t_vs_raw_norm",
                        "N": N,
                        "J": "unequal" if unequal_flag else str(J),
                        "p": p,
                        "q": q,
                        "n_reps": n_reps,
                        "true_target": sigma_tau ** 2 if not unequal_flag else np.nan,
                        "mean_est": float(np.nanmean(sig_cr2_arr)),
                        "bias": float(np.nanmean(sig_cr2_arr) - (sigma_tau ** 2)) if not unequal_flag else np.nan,
                        "mcse_est": float(np.nanstd(sig_cr2_arr, ddof=1) / np.sqrt(n_reps)),
                        "rmse": float(np.sqrt(np.nanmean((sig_cr2_arr - (sigma_tau ** 2)) ** 2))) if not unequal_flag else np.nan,
                        "comparator_est_mean": float(np.nanmean(sig_raw_arr)),  # raw CR0 sigma_tau_sq_hat mean
                        "aux_target": lead_bias_C,
                        "aux_mean": float(np.nanmean(C_raw_arr)),
                        "aux_mcse": float(np.nanmean(C_cr2_arr)),
                        "aux2_mean": c3n,  # raw normal C3 coverage
                        "cov_main": c2t,   # CR2 + t_{N-1} C2 coverage
                        "cov_main_mcse": se2t,
                        "cov_alt": c3t,    # CR2 + t_{N-1} C3 coverage
                        "cov_alt_mcse": se3t,
                        "rej_rate": r_cr2,
                        "rej_mcse": r_cr2_se,
                        "diag_rej_rate": r_raw,
                        "diag_rej_mcse": r_raw_se,
                        "pass_flag": bool(
                            c2t >= 0.95 - 3.0 * se2t
                            and c3t >= 0.95 - 3.0 * se3t
                            and (sigma_tau > 0 or r_cr2 <= 0.05 + 3.0 * r_cr2_se)
                        ),
                    }
                )
            )
        return rows

    # -------------------------------------------------------------------------
    # 4f(1). Respondent Fixed Effects (Prop. 8, Rem. 7, Spec Section 2.4(2))
    # -------------------------------------------------------------------------
    if kind == "respondent_fe":
        N, J, p, sigma_tau, sigma_eta = task["N"], task["J"], task["p"], task["sigma_tau"], task["sigma_eta"]
        q_list = [0.0, 1.0]
        batch_size = 200
        pi0_arr = np.empty(n_reps)
        sig_fe_adj = np.empty(n_reps)
        sig_fe_unadj = np.empty(n_reps)
        rej_T_fe = np.empty(n_reps)
        cov_cr0_fe = np.empty((n_reps, 2))
        cov_sharp_fe = np.empty((n_reps, 2))
        status_str = ""

        done = 0
        while done < n_reps:
            b = min(batch_size, n_reps - done)
            alpha = rng.normal(0.0, np.sqrt(0.5), size=(b, N, 1))
            eps = rng.normal(0.0, np.sqrt(0.5), size=(b, N, J))
            tau_i = rng.normal(0.5, sigma_tau, size=(b, N, 1)) if sigma_tau > 0 else np.full((b, N, 1), 0.5)
            eta = rng.normal(0.0, sigma_eta, size=(b, N, J)) if sigma_eta > 0 else np.zeros((b, N, J))
            if sigma_eta > 0:
                # Pure within-respondent effect variation (bar_tau_i == tau_i, s_tau_i^2 = sigma_eta^2 * J/(J-1))
                eta = eta - eta.mean(axis=2, keepdims=True)
            tau_ij = tau_i + eta
            D = rng.binomial(1, p, size=(b, N, J)).astype(np.float64)
            Y = alpha + tau_ij * D + eps
            res = respondent_fe_balanced_batch(Y, D, q_grid=q_list, p_design=p)
            status_str = str(res["status"])

            sl = slice(done, done + b)
            pi0_arr[sl] = res["pi_0_hat"]
            sig_fe_adj[sl] = res["sigma_tau_sq_fe"]
            sig_fe_unadj[sl] = res["sigma_tau_sq_fe_unadj"]
            rej_T_fe[sl] = (res["T_fe"] > Z95).astype(np.float64)
            tau_sate = tau_ij.mean(axis=(1, 2))
            for qi, targ in enumerate([np.full(b, 0.5), tau_sate]):
                err = np.abs(res["tau_fe"] - targ)
                cov_cr0_fe[sl, qi] = (err <= Z975 * np.sqrt(res["V_CR0_fe"])).astype(np.float64)
                cov_sharp_fe[sl, qi] = (err <= Z975 * np.sqrt(res["V_fe_sharp_q"][:, qi])).astype(np.float64)
            done += b

        pi0_theory = p ** J + (1.0 - p) ** J
        rT, rT_se = _prop_mcse(rej_T_fe) if J >= 3 else (np.nan, np.nan)
        mean_fe = float(np.nanmean(sig_fe_adj)) if J >= 3 else np.nan
        mcse_fe = float(np.nanstd(sig_fe_adj, ddof=1) / np.sqrt(n_reps)) if J >= 3 else np.nan
        rmse_fe = float(np.sqrt(np.nanmean((sig_fe_adj - (sigma_tau ** 2)) ** 2))) if J >= 3 else np.nan
        mean_fe_unadj = float(np.nanmean(sig_fe_unadj)) if J >= 3 else np.nan
        for qi, q in enumerate(q_list):
            c_cr0, se_cr0 = _prop_mcse(cov_cr0_fe[:, qi])
            c_sh, se_sh = _prop_mcse(cov_sharp_fe[:, qi]) if J >= 3 else (np.nan, np.nan)
            if J == 2:
                passed = bool(status_str == "not_identified_at_J_equals_2" and np.all(np.isnan(sig_fe_adj)))
            elif sigma_eta > 0.0:
                # Remark 7 guardrail check at J=3: positive bias & inflated false positives when p < 1/3 (or p > 2/3);
                # negative bias & conservative null size when 1/3 < p < 2/3 (e.g., p = 0.5).
                if p < 1.0 / 3.0 or p > 2.0 / 3.0:
                    passed = bool(mean_fe > 3.0 * mcse_fe and rT > 0.05 + 3.0 * rT_se)
                else:
                    passed = bool(mean_fe < -3.0 * mcse_fe and rT <= 0.05 + 3.0 * rT_se)
            else:
                passed = bool(
                    c_sh >= 0.95 - 3.0 * se_sh
                    and (sigma_tau > 0 or rT <= 0.05 + 3.0 * rT_se)
                )
            rows.append(
                _make_row(
                    {
                        "stress_group": "respondent_fe",
                        "scenario": f"fe_J{J}_p{p}_sig{sigma_tau}_eta{sigma_eta}",
                        "estimator": "fe_df_adjusted",
                        "N": N,
                        "J": str(J),
                        "p": p,
                        "q": q,
                        "n_reps": n_reps,
                        "true_target": sigma_tau ** 2,
                        "mean_est": mean_fe,
                        "bias": float(mean_fe - sigma_tau ** 2) if J >= 3 else np.nan,
                        "mcse_est": mcse_fe,
                        "rmse": rmse_fe,
                        "comparator_est_mean": mean_fe_unadj,  # unadjusted C_FE scaled mean
                        "aux_target": pi0_theory,
                        "aux_mean": float(np.mean(pi0_arr)),
                        "aux_mcse": float(np.std(pi0_arr, ddof=1) / np.sqrt(n_reps)),
                        "aux2_mean": np.nan,
                        "cov_main": c_cr0,
                        "cov_main_mcse": se_cr0,
                        "cov_alt": c_sh,
                        "cov_alt_mcse": se_sh,
                        "rej_rate": rT,
                        "rej_mcse": rT_se,
                        "diag_rej_rate": np.nan,
                        "diag_rej_mcse": np.nan,
                        "pass_flag": passed,
                    }
                )
            )
        return rows

    # -------------------------------------------------------------------------
    # 4f(2). Pre-treatment Covariates: Additive & Lin-interacted (Spec 2.4(1))
    # -------------------------------------------------------------------------
    if kind == "covariates":
        N, J, p = task["N"], task["J"], 0.5
        resp_id = np.repeat(np.arange(N), J)
        # Z_i ~ N(0, 1); alpha_i = 0.8*Z_i + u_a (Var(u_a)=0.36); tau_i = 0.5 + 0.6*Z_i + u_t (Var(u_t)=0.16)
        # Total Var(tau_i) = 0.36 + 0.16 = 0.52; Residual Var(tau_i | Z_i) = 0.16!
        true_tot_sig = 0.52
        true_res_sig = 0.16
        store = {m: {"sig": np.empty(n_reps), "c2": np.empty(n_reps), "c3": np.empty(n_reps)}
                 for m in ["no_cov", "additive_cov", "lin_cov"]}

        for r in range(n_reps):
            Z_i = rng.normal(0.0, 1.0, size=N)
            Z_c = Z_i - Z_i.mean()
            alpha_i = 0.8 * Z_i + rng.normal(0.0, 0.6, size=N)
            tau_i = 0.5 + 0.6 * Z_i + rng.normal(0.0, 0.4, size=N)
            D = rng.binomial(1, p, size=N * J).astype(np.float64)
            Y = alpha_i[resp_id] + tau_i[resp_id] * D + rng.normal(0.0, np.sqrt(0.5), size=N * J)
            tau_sate = float(tau_i.mean())

            W0 = np.column_stack([np.ones(N * J), D])
            W_add = np.column_stack([np.ones(N * J), D, Z_c[resp_id]])
            W_lin = np.column_stack([np.ones(N * J), D, Z_c[resp_id], D * Z_c[resp_id]])

            for m_name, W_mat in [("no_cov", W0), ("additive_cov", W_add), ("lin_cov", W_lin)]:
                res = multi_attribute_estimator(resp_id, W_mat, Y, q=[1.0])
                store[m_name]["sig"][r] = float(res["sigma_tau_sq_k"][0])
                err = abs(float(res["beta_hat"][0]) - tau_sate)
                store[m_name]["c2"][r] = float(err <= Z975 * np.sqrt(res["V_k_q"][0, 0]))
                store[m_name]["c3"][r] = float(err <= Z975 * np.sqrt(res["V_sharp_k_q"][0, 0]))

        for m_name, targ in [("no_cov", true_tot_sig), ("additive_cov", true_tot_sig), ("lin_cov", true_res_sig)]:
            d = store[m_name]
            c2, se2 = _prop_mcse(d["c2"])
            c3, se3 = _prop_mcse(d["c3"])
            rows.append(
                {
                    "stress_group": "covariates",
                    "scenario": f"covariates_{m_name}",
                    "estimator": m_name,
                    "N": N,
                    "J": str(J),
                    "p": p,
                    "q": 1.0,
                    "n_reps": n_reps,
                    "true_target": targ,
                    "mean_est": float(np.mean(d["sig"])),
                    "bias": float(np.mean(d["sig"]) - targ),
                    "mcse_est": float(np.std(d["sig"], ddof=1) / np.sqrt(n_reps)),
                    "rmse": float(np.sqrt(np.mean((d["sig"] - targ) ** 2))),
                    "aux_target": np.nan,
                    "aux_mean": float(np.std(d["sig"], ddof=1)),
                    "aux_mcse": np.nan,
                    "aux2_mean": np.nan,
                    "cov_main": c2,
                    "cov_main_mcse": se2,
                    "cov_alt": c3,
                    "cov_alt_mcse": se3,
                    "rej_rate": np.nan,
                    "rej_mcse": np.nan,
                    "diag_rej_rate": np.nan,
                    "diag_rej_mcse": np.nan,
                    "pass_flag": bool(c2 >= 0.95 - 3.0 * se2 and c3 >= 0.95 - 3.0 * se3),
                }
            )
        return rows

    # -------------------------------------------------------------------------
    # 4g. Survey Weights (Prop. 10, Spec Section 2.6)
    # -------------------------------------------------------------------------
    if kind == "survey_weights":
        M, J, p = task["M"], task["J"], 0.5
        # Population of M=2000: half stratum A (pi=0.1, sigma_tau=0.2, mean=0.2),
        #   half stratum B (pi=0.5, sigma_tau=1.0, mean=0.8).
        # Population mean tau = 0.5; Pop Var(tau) = 0.5*(0.04 + 0.09) + 0.5*(1.0 + 0.09) = 0.61!
        # Naive w_i^2 weighting weights stratum A by w_A=10 vs w_B=2 -> huge downward bias!
        true_sig_pop = 0.5 * (0.04 + 0.09) + 0.5 * (1.00 + 0.09)
        sig_lin = np.empty(n_reps)
        sig_w2 = np.empty(n_reps)
        cov_w = np.empty(n_reps)
        cov_w_sharp = np.empty(n_reps)
        cov_hc2_w = np.empty(n_reps)
        N_obs_arr = np.empty(n_reps)

        for r in range(n_reps):
            half = M // 2
            pi_pop = np.concatenate([np.full(half, 0.1), np.full(M - half, 0.5)])
            tau_pop = np.concatenate([rng.normal(0.2, 0.2, size=half), rng.normal(0.8, 1.0, size=M - half)])
            alpha_pop = rng.normal(0.0, np.sqrt(0.5), size=M)
            tau_pate_r = float(tau_pop.mean())

            # Poisson sampling
            R_ind = rng.uniform(0.0, 1.0, size=M) < pi_pop
            idx = np.where(R_ind)[0]
            N_r = len(idx)
            N_obs_arr[r] = N_r
            pi_s = pi_pop[idx]
            w_s = 1.0 / pi_s
            D = rng.binomial(1, p, size=(N_r, J)).astype(np.float64)
            Y = alpha_pop[idx, None] + tau_pop[idx, None] * D + rng.normal(0.0, np.sqrt(0.5), size=(N_r, J))

            res = survey_weighted_estimator(Y, D, w_s, pi_s)
            sig_lin[r] = res["sigma_tau_sq_w"]
            sig_w2[r] = res["sigma_tau_sq_w2_naive"]
            err = abs(res["tau_w"] - tau_pate_r)
            cov_hc2_w[r] = float(err <= Z975 * np.sqrt(res["V_HC2_w"]))
            cov_w[r] = float(err <= Z975 * np.sqrt(res["V_w_pi"]))
            cov_w_sharp[r] = float(err <= Z975 * np.sqrt(res["V_sharp_w_pi"]))

        cw, sew = _prop_mcse(cov_w)
        cws, sews = _prop_mcse(cov_w_sharp)
        ch, seh = _prop_mcse(cov_hc2_w)
        rows.append(
            {
                "stress_group": "survey_weights",
                "scenario": f"weights_pi0.1_0.5_M{M}_J{J}",
                "estimator": "hajek_linear_vs_w2",
                "N": int(round(np.mean(N_obs_arr))),
                "J": str(J),
                "p": p,
                "q": float(np.mean(N_obs_arr) / M),
                "n_reps": n_reps,
                "true_target": true_sig_pop,
                "mean_est": float(np.mean(sig_lin)),
                "bias": float(np.mean(sig_lin) - true_sig_pop),
                "mcse_est": float(np.std(sig_lin, ddof=1) / np.sqrt(n_reps)),
                "rmse": float(np.sqrt(np.mean((sig_lin - true_sig_pop) ** 2))),
                "aux_target": true_sig_pop,
                "aux_mean": float(np.mean(sig_w2)),  # biased naive w_i^2 estimator
                "aux_mcse": float(np.std(sig_w2, ddof=1) / np.sqrt(n_reps)),
                "aux2_mean": ch,  # HC2_w coverage
                "cov_main": cw,
                "cov_main_mcse": sew,
                "cov_alt": cws,
                "cov_alt_mcse": sews,
                "rej_rate": np.nan,
                "rej_mcse": np.nan,
                "diag_rej_rate": np.nan,
                "diag_rej_mcse": np.nan,
                "pass_flag": bool(cw >= 0.95 - 3.0 * sew and cws >= 0.95 - 3.0 * sews),
            }
        )
        return rows

    raise ValueError(f"Unknown stress task kind: {kind}")


def build_stress_tasks() -> list[dict[str, Any]]:
    tasks: list[dict[str, Any]] = []
    # 4a. Carryover (6 modes at p=0.5 + interactive at p=0.2)
    for mode in ["add_hom", "add_het", "inter_hom_d0", "inter_het_uncorr_d0", "inter_het_corr_d0", "inter_het_stat"]:
        tasks.append(dict(kind="carryover", N=500, J=8, p=0.5, mode=mode))
    tasks.append(dict(kind="carryover", N=500, J=8, p=0.2, mode="inter_het_corr_d0"))

    # 4b. Round & fatigue effects
    for mode in ["additive_lambda", "round_varying_delta"]:
        for sig in [0.0, 0.5]:
            tasks.append(dict(kind="round_fatigue", N=500, J=8, p=0.5, mode=mode, sigma_tau=sig))

    # 4c. Within-respondent effect noise
    for mode in ["composite_null", "negative_cov", "mixed"]:
        for p in [0.5, 0.2]:
            tasks.append(dict(kind="within_noise", N=500, J=6, p=p, mode=mode))

    # 4d. Unequal J_i & Attrition
    for p in [0.5, 0.2]:
        tasks.append(dict(kind="unequal_j", N=500, p=p, mode="informative_het"))
    tasks.append(dict(kind="unequal_j", N=500, p=0.5, mode="mcar_attrition"))
    tasks.append(dict(kind="unequal_j", N=500, p=0.5, mode="treat_attrition"))

    # 4e. Small samples N in {50, 75, 100} and CR2 + t_{N-1}
    for N in [50, 75, 100]:
        for rho in [0.5, 0.9]:
            for sig in [0.0, 0.5]:
                tasks.append(dict(kind="small_n_cr2", N=N, J=5, rho_eps=rho, sigma_tau=sig, unequal=False))
    tasks.append(dict(kind="small_n_cr2", N=75, J=5, rho_eps=0.5, sigma_tau=0.5, unequal=True))

    # 4f. Respondent FE (J in {2, 3, 5, 10}, p in {0.5, 0.2}, sigma_tau in {0, 0.5}) + Rem 7 guardrail + covariates
    for J in [2, 3, 5, 10]:
        for p in [0.5, 0.2]:
            for sig in [0.0, 0.5]:
                tasks.append(dict(kind="respondent_fe", N=500, J=J, p=p, sigma_tau=sig, sigma_eta=0.0))
    # Remark 7 guardrail: within-respondent effect noise at J=3, p=0.2 < 1/3 (positive bias) vs p=0.5 (negative bias)
    tasks.append(dict(kind="respondent_fe", N=500, J=3, p=0.2, sigma_tau=0.0, sigma_eta=1.0))
    tasks.append(dict(kind="respondent_fe", N=500, J=3, p=0.5, sigma_tau=0.0, sigma_eta=1.0))
    tasks.append(dict(kind="covariates", N=500, J=10))

    # 4g. Survey weights
    tasks.append(dict(kind="survey_weights", M=2000, J=10))

    return tasks


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--reps", type=int, default=5000)
    parser.add_argument("--parallel", action="store_true")
    parser.add_argument("--reduce-shards", type=str, default=None)
    parser.add_argument("--out", type=str, default="sim/results/stress_tests.csv")
    args = parser.parse_args()

    if args.reduce_shards is not None:
        files = sorted(glob.glob(os.path.join(args.reduce_shards, "*", "shard_stress.csv")))
        if not files:
            raise RuntimeError(f"No shard files found under {args.reduce_shards}")
        df = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
        if "_task_idx" in df.columns:
            df = df.sort_values(["_task_idx", "_row_idx"], kind="mergesort").drop(columns=["_task_idx", "_row_idx"])
        df = df.reindex(columns=STRESS_COLUMNS)
        os.makedirs(os.path.dirname(args.out), exist_ok=True)
        df.to_csv(args.out, index=False)
        print(f"Reduced {len(files)} stress shards -> {len(df)} rows saved to {args.out}")
        return

    tasks = list(enumerate(build_stress_tasks()))
    if args.parallel:
        idx = int(os.environ["VMPARALLEL_INSTANCE_INDEX"])
        total = int(os.environ["VMPARALLEL_TOTAL_INSTANCES"])
        shard_dir = os.environ["VMPARALLEL_INSTANCE_DIR"]
        mine = tasks[idx::total]
        save_path = os.path.join(shard_dir, "shard_stress.csv")
    else:
        idx, total = 0, 1
        mine = tasks
        save_path = args.out
        os.makedirs(os.path.dirname(save_path), exist_ok=True)

    t0 = time.time()
    all_rows: list[dict[str, Any]] = []
    for task_idx, t in mine:
        task_rows = run_stress_task(t, n_reps=args.reps)
        for row_idx, r in enumerate(task_rows):
            row = _make_row(r)
            if args.parallel:
                row["_task_idx"] = task_idx
                row["_row_idx"] = row_idx
            all_rows.append(row)
    cols = STRESS_COLUMNS + (["_task_idx", "_row_idx"] if args.parallel else [])
    df = pd.DataFrame(all_rows).reindex(columns=cols)
    df.to_csv(save_path, index=False)
    print(f"worker {idx}/{total} [stress]: {len(mine)} tasks -> {len(df)} rows in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
