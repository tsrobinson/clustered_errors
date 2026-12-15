"""Task 3: Conjoint-like designs (Spec Sections 2.1 and 2.2, Propositions 5-6 & Remark 6).

Tests:
  3a. Independent multi-attribute rating conjoint: 6 attributes with [2, 3, 4, 5, 6, 2]
      levels (16 non-intercept dummies), respondent-level random coefficients with
      both zero-heterogeneity and heterogeneous attributes AND non-zero off-diagonal
      cross-attribute covariance. Tests balanced J in {5, 10} and informative unequal J_i.
  3b. Restricted conjoints (Spec 2.1(4)):
      (i) Non-uniform positive-support joint randomization: naive OLS vs. profile-level IPW WLS.
      (ii) Strictly prohibited combination: naive OLS vs. stratum-conditional combined-score.
  3c. Forced-choice K-profile conjoint (Spec 2.2, K in {2, 3}):
      (i) Multi-attribute binary forced choice (6 attributes, 2-6 levels, K=2 and K=3,
          balanced T in {5, 10} and unequal T_i): naive profile-level C vs. cross-task C_cross.
      (ii) Exact single-attribute Prop. 6(a) bias verification at constant effect:
          binary forced choice (exact bias -(K-1)/(KNT) tau^2) AND continuous homoskedastic
          zero-sum allocation (exact bias +tau^2/(K(K-1)NT)) for K in {2, 3}.

R = 5,000 replications per scenario, deterministic SHA-256 per-cell seeds, parallelizable.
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
    forced_choice_estimator,
    multi_attribute_estimator,
    stratum_conditional_estimator,
)
from sim.seeds import cell_rng

Z975 = float(stats.norm.ppf(0.975))
Z95 = float(stats.norm.ppf(0.95))


def _prop_mcse(arr: np.ndarray) -> tuple[float, float]:
    m = float(np.nanmean(arr))
    n_eff = int(np.sum(~np.isnan(arr)))
    return m, float(np.sqrt(max(m * (1.0 - m), 0.0) / max(n_eff, 1)))


def _build_dummy_matrix(levels_list: list[int], draws: np.ndarray) -> np.ndarray:
    """One-hot encode categorical attribute draws (n_obs, L) omitting level 0."""
    cols = [np.ones((draws.shape[0], 1), dtype=np.float64)]
    for ell, m_ell in enumerate(levels_list):
        d_col = draws[:, ell]
        for r in range(1, m_ell):
            cols.append((d_col == r).astype(np.float64)[:, None])
    return np.hstack(cols)


def run_scenario(spec: dict[str, Any], n_reps: int = 5000) -> list[dict[str, Any]]:
    kind = spec["kind"]
    rng = cell_rng("conjoint_grid", {**spec, "n_reps": n_reps})
    q_list = [0.0, 0.5, 1.0]
    Q = len(q_list)

    if kind == "multi_attr_rating":
        N = spec["N"]
        J_mode = spec["J_mode"]  # "J5", "J10", "unequal"
        levels = [2, 3, 4, 5, 6, 2]  # 6 attributes, 16 non-intercept dummies
        K_X = sum(m - 1 for m in levels)
        # True mean AMCE vector (length 16)
        beta_mean = np.array(
            [0.40, 0.30, -0.20, 0.25, 0.10, -0.15, 0.0, 0.0, 0.0, 0.0, 0.35, 0.20, 0.0, -0.10, -0.25, 0.20],
            dtype=np.float64,
        )
        # True respondent covariance matrix Sigma_tau (16x16):
        # k=0 (attr1_1): var=0.25; k=1 (attr2_1): var=0.25; cov(0,1)=0.15 (corr=0.6)
        # k=3 (attr3_1): var=0.16; k=10 (attr5_1): var=0.25; k=15 (attr6_1): var=0.0 (null size check!)
        # k=6 (attr4_1): var=0.0 (null size check!)
        Sigma_true = np.zeros((K_X, K_X), dtype=np.float64)
        Sigma_true[0, 0] = 0.25
        Sigma_true[1, 1] = 0.25
        Sigma_true[0, 1] = Sigma_true[1, 0] = 0.15
        Sigma_true[3, 3] = 0.16
        Sigma_true[10, 10] = 0.25
        # Cholesky for active indices [0, 1, 3, 10]
        act_idx = [0, 1, 3, 10]
        L_act = np.linalg.cholesky(Sigma_true[np.ix_(act_idx, act_idx)])

        # Track representative coordinates: k=0 (het, 2-lvl), k=1 (het, 3-lvl, corr w/ k=0),
        # k=3 (het, 4-lvl), k=6 (null, 5-lvl), k=10 (het, 6-lvl), k=15 (null, 2-lvl)
        track_k = [0, 1, 3, 6, 10, 15]
        track_names = ["attr1_L2_het", "attr2_L3_het_corr", "attr3_L4_het", "attr4_L5_null", "attr5_L6_het", "attr6_L2_null"]
        T_k = len(track_k)

        beta_hats = np.empty((n_reps, T_k))
        beta_trues = np.empty((n_reps, T_k, Q))
        sig_hats = np.empty((n_reps, T_k))
        sig_trues = np.empty((n_reps, T_k))
        cov01_hats = np.empty(n_reps)
        cov_c2 = np.empty((n_reps, T_k, Q))
        cov_c3 = np.empty((n_reps, T_k, Q))
        cov_hc2 = np.empty((n_reps, T_k, Q))
        cov_cr0 = np.empty((n_reps, T_k, Q))
        rej_T = np.empty((n_reps, T_k))
        min_vsharp = np.inf

        for r in range(n_reps):
            beta_i = np.broadcast_to(beta_mean, (N, K_X)).copy()
            z = rng.normal(0.0, 1.0, size=(N, len(act_idx)))
            beta_i[:, act_idx] += z @ L_act.T

            if J_mode == "J5":
                J_i = np.full(N, 5, dtype=int)
            elif J_mode == "J10":
                J_i = np.full(N, 10, dtype=int)
            else:
                # Unequal J_i positively correlated with |beta_i,0 - mean|
                score_het = np.abs(beta_i[:, 0] - beta_mean[0])
                J_i = np.where(score_het > 0.55, 10, np.where(score_het > 0.25, 5, 2))

            resp_id = np.repeat(np.arange(N), J_i)
            n_obs = resp_id.shape[0]
            draws = np.column_stack([rng.integers(0, m, size=n_obs) for m in levels])
            W = _build_dummy_matrix(levels, draws)
            alpha_i = rng.normal(0.0, np.sqrt(0.5), size=N)
            gamma = rng.normal(0.0, np.sqrt(0.5), size=n_obs)
            Y = alpha_i[resp_id] + np.sum(W[:, 1:] * beta_i[resp_id], axis=1) + gamma

            res = multi_attribute_estimator(resp_id, W, Y, q=q_list)
            min_vsharp = min(min_vsharp, float(np.min(res["V_sharp_k_q"])))
            cov01_hats[r] = float(res["Sigma_tau_hat"][0, 1])

            # SATE is J_i-weighted mean of beta_i (since each observation has equal weight in OLS)
            w_sate = J_i / float(J_i.sum())
            beta_sate = (w_sate[:, None] * beta_i).sum(axis=0)
            # Pair-weighted true sigma_tau^2 in sample for unequal J_i
            P_i = J_i * (J_i - 1.0)
            # Population target for q=0, q=0.5 (unsampled complement), q=1.0
            # For q=0.5, M=2N: draw N unsampled respondents with same (beta_i, J_i) distribution
            z_u = rng.normal(0.0, 1.0, size=(N, len(act_idx)))
            beta_u = np.broadcast_to(beta_mean, (N, K_X)).copy()
            beta_u[:, act_idx] += z_u @ L_act.T
            if J_mode == "unequal":
                sc_u = np.abs(beta_u[:, 0] - beta_mean[0])
                J_u = np.where(sc_u > 0.55, 10, np.where(sc_u > 0.25, 5, 2))
            else:
                J_u = J_i
            beta_pop05 = (
                (J_i[:, None] * beta_i).sum(axis=0) + (J_u[:, None] * beta_u).sum(axis=0)
            ) / float(J_i.sum() + J_u.sum())

            for ti, k in enumerate(track_k):
                bh = float(res["beta_hat"][k])
                beta_hats[r, ti] = bh
                sig_hats[r, ti] = float(res["sigma_tau_sq_k"][k])
                # Pair-weighted true covariance
                sig_trues[r, ti] = float(
                    np.sum(P_i * (beta_i[:, k] - beta_sate[k]) ** 2) / P_i.sum()
                ) if J_mode == "unequal" else float(Sigma_true[k, k])
                rej_T[r, ti] = float(res["T_k"][k] > Z95)
                for qi, q in enumerate(q_list):
                    bt = beta_mean[k] if q == 0.0 else (beta_pop05[k] if q == 0.5 else beta_sate[k])
                    beta_trues[r, ti, qi] = bt
                    err = abs(bh - bt)
                    cov_hc2[r, ti, qi] = float(err <= Z975 * np.sqrt(res["V_HC2_k"][k]))
                    cov_cr0[r, ti, qi] = float(err <= Z975 * np.sqrt(res["V_CR0_k"][k]))
                    cov_c2[r, ti, qi] = float(err <= Z975 * np.sqrt(res["V_k_q"][k, qi]))
                    cov_c3[r, ti, qi] = float(err <= Z975 * np.sqrt(res["V_sharp_k_q"][k, qi]))

        rows = []
        for ti, (k, name) in enumerate(zip(track_k, track_names)):
            true_sig = float(np.mean(sig_trues[:, ti])) if J_mode == "unequal" else float(Sigma_true[k, k])
            sig_mean = float(np.mean(sig_hats[:, ti]))
            sig_bias = sig_mean - true_sig
            sig_mcse = float(np.std(sig_hats[:, ti], ddof=1) / np.sqrt(n_reps))
            sig_rmse = float(np.sqrt(np.mean((sig_hats[:, ti] - true_sig) ** 2)))
            rT, rT_se = _prop_mcse(rej_T[:, ti])
            for qi, q in enumerate(q_list):
                c_hc2, se_hc2 = _prop_mcse(cov_hc2[:, ti, qi])
                c_cr0, se_cr0 = _prop_mcse(cov_cr0[:, ti, qi])
                c_c2, se_c2 = _prop_mcse(cov_c2[:, ti, qi])
                c_c3, se_c3 = _prop_mcse(cov_c3[:, ti, qi])
                b_err = beta_hats[:, ti] - beta_trues[:, ti, qi]
                rows.append(
                    {
                        "scenario": f"multi_attr_{J_mode}",
                        "method": "multi_ols",
                        "attribute": name,
                        "K_profiles": 1,
                        "N": N,
                        "J_or_T": J_mode,
                        "q": q,
                        "n_reps": n_reps,
                        "beta_bias": float(np.mean(b_err)),
                        "beta_rmse": float(np.sqrt(np.mean(b_err ** 2))),
                        "true_sigma_tau_sq": true_sig,
                        "mean_sigma_tau_sq": sig_mean,
                        "bias_sigma_tau_sq": sig_bias,
                        "mcse_sigma_tau_sq": sig_mcse,
                        "rmse_sigma_tau_sq": sig_rmse,
                        "offdiag_cov01_true": 0.15 if k == 0 else np.nan,
                        "offdiag_cov01_mean": float(np.mean(cov01_hats)) if k == 0 else np.nan,
                        "offdiag_cov01_mcse": float(np.std(cov01_hats, ddof=1) / np.sqrt(n_reps)) if k == 0 else np.nan,
                        "cov_base": c_hc2,
                        "cov_base_mcse": se_hc2,
                        "cov_cr0": c_cr0,
                        "cov_cr0_mcse": se_cr0,
                        "cov_c2": c_c2,
                        "cov_c2_mcse": se_c2,
                        "cov_c3": c_c3,
                        "cov_c3_mcse": se_c3,
                        "min_V_c3": min_vsharp,
                        "rej_T": rT,
                        "rej_T_mcse": rT_se,
                        "pass_c2_cov": bool(c_c2 >= 0.95 - 3.0 * se_c2),
                        "pass_c3_cov": bool(c_c3 >= 0.95 - 3.0 * se_c3),
                        "pass_T_size": bool(rT <= 0.05 + 3.0 * rT_se) if true_sig == 0.0 else None,
                    }
                )
        return rows

    if kind == "restricted_ipw":
        # Non-uniform joint randomization: P(A2=1)=0.5, P(A1=1|A2=0)=0.25, P(A1=1|A2=1)=0.75
        # Target pi*(A1, A2) = 1/4 uniform. True Y = alpha_i + b1_i A1 + b2_i A2 + g12_i A1 A2 + eps
        # Under pi*, respondent i's AMCE of A1 is tau_{1,i}^* = b1_i + 0.5 * g12_i.
        N, J = spec["N"], spec["J"]
        resp_id = np.repeat(np.arange(N), J)
        n_obs = N * J
        # True mean AMCE_1^* = 0.3 + 0.5*0.8 = 0.70; Var(tau_{1,i}^*) = 0.4^2 + 0.25*0.6^2 = 0.25
        true_amce1 = 0.70
        true_sig1_sq = 0.4 ** 2 + 0.25 * (0.6 ** 2)

        store = {m: {"b": np.empty(n_reps), "bt": np.empty((n_reps, Q)), "sig": np.empty(n_reps),
                     "c2": np.empty((n_reps, Q)), "c3": np.empty((n_reps, Q)), "rej": np.empty(n_reps)}
                 for m in ["naive_ols", "ipw_wls"]}

        for r in range(n_reps):
            alpha_i = rng.normal(0.0, np.sqrt(0.5), size=N)
            b1_i = rng.normal(0.3, 0.4, size=N)
            b2_i = rng.normal(0.2, 0.3, size=N)
            g12_i = rng.normal(0.8, 0.6, size=N)
            tau1_star_i = b1_i + 0.5 * g12_i

            A2 = rng.binomial(1, 0.5, size=n_obs)
            p1 = np.where(A2 == 1, 0.75, 0.25)
            A1 = rng.binomial(1, p1)
            pi_actual = 0.5 * np.where(A1 == 1, p1, 1.0 - p1)
            w_ipw = 0.25 / pi_actual

            W = np.column_stack([np.ones(n_obs), A1.astype(float), A2.astype(float)])
            Y = (
                alpha_i[resp_id]
                + b1_i[resp_id] * A1
                + b2_i[resp_id] * A2
                + g12_i[resp_id] * (A1 * A2)
                + rng.normal(0.0, np.sqrt(0.5), size=n_obs)
            )

            tau_sate = float(tau1_star_i.mean())
            tau_pop05 = 0.5 * tau_sate + 0.5 * float(rng.normal(true_amce1, np.sqrt(true_sig1_sq / N)))
            targets = [true_amce1, tau_pop05, tau_sate]

            for m_name, w_arg in [("naive_ols", None), ("ipw_wls", w_ipw)]:
                res = multi_attribute_estimator(resp_id, W, Y, q=q_list, obs_weights=w_arg)
                bh = float(res["beta_hat"][0])
                store[m_name]["b"][r] = bh
                store[m_name]["sig"][r] = float(res["sigma_tau_sq_k"][0])
                store[m_name]["rej"][r] = float(res["T_k"][0] > Z95)
                for qi in range(Q):
                    store[m_name]["bt"][r, qi] = targets[qi]
                    err = abs(bh - targets[qi])
                    store[m_name]["c2"][r, qi] = float(err <= Z975 * np.sqrt(res["V_k_q"][0, qi]))
                    store[m_name]["c3"][r, qi] = float(err <= Z975 * np.sqrt(res["V_sharp_k_q"][0, qi]))

        rows = []
        for m_name in ["naive_ols", "ipw_wls"]:
            d = store[m_name]
            sig_m = float(np.mean(d["sig"]))
            sig_se = float(np.std(d["sig"], ddof=1) / np.sqrt(n_reps))
            rT, rT_se = _prop_mcse(d["rej"])
            for qi, q in enumerate(q_list):
                c2, se2 = _prop_mcse(d["c2"][:, qi])
                c3, se3 = _prop_mcse(d["c3"][:, qi])
                b_err = d["b"] - d["bt"][:, qi]
                rows.append(
                    {
                        "scenario": "restricted_ipw",
                        "method": m_name,
                        "attribute": "A1_target",
                        "K_profiles": 1,
                        "N": N,
                        "J_or_T": str(J),
                        "q": q,
                        "n_reps": n_reps,
                        "beta_bias": float(np.mean(b_err)),
                        "beta_rmse": float(np.sqrt(np.mean(b_err ** 2))),
                        "true_sigma_tau_sq": true_sig1_sq,
                        "mean_sigma_tau_sq": sig_m,
                        "bias_sigma_tau_sq": sig_m - true_sig1_sq,
                        "mcse_sigma_tau_sq": sig_se,
                        "rmse_sigma_tau_sq": float(np.sqrt(np.mean((d["sig"] - true_sig1_sq) ** 2))),
                        "offdiag_cov01_true": np.nan,
                        "offdiag_cov01_mean": np.nan,
                        "offdiag_cov01_mcse": np.nan,
                        "cov_base": np.nan,
                        "cov_base_mcse": np.nan,
                        "cov_cr0": np.nan,
                        "cov_cr0_mcse": np.nan,
                        "cov_c2": c2,
                        "cov_c2_mcse": se2,
                        "cov_c3": c3,
                        "cov_c3_mcse": se3,
                        "min_V_c3": np.nan,
                        "rej_T": rT,
                        "rej_T_mcse": rT_se,
                        "pass_c2_cov": bool(c2 >= 0.95 - 3.0 * se2),
                        "pass_c3_cov": bool(c3 >= 0.95 - 3.0 * se3),
                        "pass_T_size": None,
                    }
                )
        return rows

    if kind == "restricted_prohibited":
        # Strictly prohibited combination: S in {0, 1, 2} with probs (0.4, 0.4, 0.2).
        # Target A1 in {0, 1} randomized Bern(0.5) in S in {0, 1}, but PROHIBITED (A1 == 0) in S == 2!
        # Target estimand: average over common-support strata R0 = {0, 1} with omega_0 = omega_1 = 0.5.
        # Note: stratum-specific main effect in S=2 is large (+1.5), and tau_{i,0} vs tau_{i,1} are correlated!
        N, J = spec["N"], spec["J"]
        resp_id = np.repeat(np.arange(N), J)
        n_obs = N * J
        # tau_{i,0} = 0.2 + u_i + v_{i0}, tau_{i,1} = 0.8 + u_i + v_{i1}
        # omega_0 tau_{i,0} + omega_1 tau_{i,1} = 0.5 + u_i + 0.5*(v_{i0} + v_{i1})
        # Var(u_i) = 0.20, Var(v_{i0}) = Var(v_{i1}) = 0.10 => Var(tau_i^strat) = 0.20 + 0.25*(0.20) = 0.25
        true_amce = 0.50
        true_sig_sq = 0.25

        store = {m: {"b": np.empty(n_reps), "bt": np.empty((n_reps, Q)), "sig": np.empty(n_reps),
                     "c2": np.empty((n_reps, Q)), "c3": np.empty((n_reps, Q)), "rej": np.empty(n_reps)}
                 for m in ["naive_ols", "stratum_combined"]}

        for r in range(n_reps):
            alpha_i = rng.normal(0.0, np.sqrt(0.5), size=N)
            u_i = rng.normal(0.0, np.sqrt(0.20), size=N)
            v0_i = rng.normal(0.0, np.sqrt(0.10), size=N)
            v1_i = rng.normal(0.0, np.sqrt(0.10), size=N)
            tau0_i = 0.2 + u_i + v0_i
            tau1_i = 0.8 + u_i + v1_i
            tau_strat_i = 0.5 * tau0_i + 0.5 * tau1_i

            S = rng.choice([0, 1, 2], size=n_obs, p=[0.4, 0.4, 0.2])
            A1 = np.where(S < 2, rng.binomial(1, 0.5, size=n_obs), 0)
            s_base = np.where(S == 0, 0.0, np.where(S == 1, 0.4, 1.5))
            tau_obs = np.where(S == 0, tau0_i[resp_id], np.where(S == 1, tau1_i[resp_id], 0.0))
            Y = alpha_i[resp_id] + s_base + tau_obs * A1 + rng.normal(0.0, np.sqrt(0.5), size=n_obs)

            tau_sate = float(tau_strat_i.mean())
            tau_pop05 = 0.5 * tau_sate + 0.5 * float(rng.normal(true_amce, np.sqrt(true_sig_sq / N)))
            targets = [true_amce, tau_pop05, tau_sate]

            # Naive pooled OLS of Y on (1, A1) ignoring stratum restriction
            W_naive = np.column_stack([np.ones(n_obs), A1.astype(float)])
            rn = multi_attribute_estimator(resp_id, W_naive, Y, q=q_list)
            store["naive_ols"]["b"][r] = float(rn["beta_hat"][0])
            store["naive_ols"]["sig"][r] = float(rn["sigma_tau_sq_k"][0])
            store["naive_ols"]["rej"][r] = float(rn["T_k"][0] > Z95)
            for qi in range(Q):
                store["naive_ols"]["bt"][r, qi] = targets[qi]
                err = abs(float(rn["beta_hat"][0]) - targets[qi])
                store["naive_ols"]["c2"][r, qi] = float(err <= Z975 * np.sqrt(rn["V_k_q"][0, qi]))
                store["naive_ols"]["c3"][r, qi] = float(err <= Z975 * np.sqrt(rn["V_sharp_k_q"][0, qi]))

            # Spec 2.1(4)(b) stratum-conditional combined score
            rs = stratum_conditional_estimator(
                resp_id, W_naive, Y, stratum=S, common_strata=[0, 1], stratum_weights={0: 0.5, 1: 0.5}, target_col=1, q=q_list
            )
            store["stratum_combined"]["b"][r] = float(rs["beta_hat"])
            store["stratum_combined"]["sig"][r] = float(rs["sigma_tau_sq_hat"])
            store["stratum_combined"]["rej"][r] = float(rs["T"] > Z95)
            for qi in range(Q):
                store["stratum_combined"]["bt"][r, qi] = targets[qi]
                err = abs(float(rs["beta_hat"]) - targets[qi])
                store["stratum_combined"]["c2"][r, qi] = float(err <= Z975 * np.sqrt(rs["V_q"][qi]))
                store["stratum_combined"]["c3"][r, qi] = float(err <= Z975 * np.sqrt(rs["V_sharp_q"][qi]))

        rows = []
        for m_name in ["naive_ols", "stratum_combined"]:
            d = store[m_name]
            sig_m = float(np.mean(d["sig"]))
            sig_se = float(np.std(d["sig"], ddof=1) / np.sqrt(n_reps))
            rT, rT_se = _prop_mcse(d["rej"])
            for qi, q in enumerate(q_list):
                c2, se2 = _prop_mcse(d["c2"][:, qi])
                c3, se3 = _prop_mcse(d["c3"][:, qi])
                b_err = d["b"] - d["bt"][:, qi]
                rows.append(
                    {
                        "scenario": "restricted_prohibited",
                        "method": m_name,
                        "attribute": "A1_common_support",
                        "K_profiles": 1,
                        "N": N,
                        "J_or_T": str(J),
                        "q": q,
                        "n_reps": n_reps,
                        "beta_bias": float(np.mean(b_err)),
                        "beta_rmse": float(np.sqrt(np.mean(b_err ** 2))),
                        "true_sigma_tau_sq": true_sig_sq,
                        "mean_sigma_tau_sq": sig_m,
                        "bias_sigma_tau_sq": sig_m - true_sig_sq,
                        "mcse_sigma_tau_sq": sig_se,
                        "rmse_sigma_tau_sq": float(np.sqrt(np.mean((d["sig"] - true_sig_sq) ** 2))),
                        "offdiag_cov01_true": np.nan,
                        "offdiag_cov01_mean": np.nan,
                        "offdiag_cov01_mcse": np.nan,
                        "cov_base": np.nan,
                        "cov_base_mcse": np.nan,
                        "cov_cr0": np.nan,
                        "cov_cr0_mcse": np.nan,
                        "cov_c2": c2,
                        "cov_c2_mcse": se2,
                        "cov_c3": c3,
                        "cov_c3_mcse": se3,
                        "min_V_c3": np.nan,
                        "rej_T": rT,
                        "rej_T_mcse": rT_se,
                        "pass_c2_cov": bool(c2 >= 0.95 - 3.0 * se2),
                        "pass_c3_cov": bool(c3 >= 0.95 - 3.0 * se3),
                        "pass_T_size": None,
                    }
                )
        return rows

    if kind == "fc_exact_bias":
        # Exact Prop. 6(a) single-attribute constant-effect verification for K in {2, 3}
        # Both binary forced choice AND continuous homoskedastic zero-sum allocation!
        N = spec["N"]
        T = spec["T"]
        K = spec["K"]
        fc_type = spec["fc_type"]  # "binary" or "continuous"
        tau_const = 0.24  # ensures 1/K + tau*(D - 0.5) - tau/(K-1)*sum_{b!=a}(D_b - 0.5) in [0, 1] for K=2,3
        p = 0.5

        resp_id = np.repeat(np.arange(N), T * K)
        task_id = np.tile(np.repeat(np.arange(T), K), N)
        n_obs = N * T * K

        C_cross_arr = np.empty(n_reps)
        C_naive_arr = np.empty(n_reps)
        sig_task_arr = np.empty(n_reps)
        sig_naive_arr = np.empty(n_reps)
        rej_cross = np.empty(n_reps)
        rej_naive = np.empty(n_reps)
        cov_fc_c2 = np.empty((n_reps, Q))
        cov_fc_c3 = np.empty((n_reps, Q))
        cov_hc2 = np.empty((n_reps, Q))

        for r in range(n_reps):
            D = rng.binomial(1, p, size=(N * T, K)).astype(np.float64)
            # Symmetric linear choice probability: P(Y_a = 1 | D) = 1/K + tau*(D_a - p) - (tau/(K-1))*sum_{b!=a}(D_b - p)
            D_cent = D - p
            sum_D = D_cent.sum(axis=1, keepdims=True)
            probs = (1.0 / K) + tau_const * D_cent - (tau_const / (K - 1.0)) * (sum_D - D_cent)
            if fc_type == "binary":
                # Sample one chosen profile per task according to probs
                u_draw = rng.uniform(0.0, 1.0, size=(N * T, 1))
                cdf = np.cumsum(probs, axis=1)
                chosen = np.argmax(u_draw < cdf, axis=1)
                Y_mat = np.zeros((N * T, K), dtype=np.float64)
                Y_mat[np.arange(N * T), chosen] = 1.0
            else:
                # Continuous homoskedastic zero-sum allocation
                eta_raw = rng.normal(0.0, 0.25, size=(N * T, K))
                eta_zs = eta_raw - eta_raw.mean(axis=1, keepdims=True)
                Y_mat = probs + eta_zs

            W = np.column_stack([np.ones(n_obs), D.ravel()])
            res = forced_choice_estimator(resp_id, task_id, W, Y_mat.ravel(), q=q_list)
            C_cross_arr[r] = float(res["C_cross_kk"][0])
            C_naive_arr[r] = float(res["C_naive_kk"][0])
            sig_task_arr[r] = float(res["sigma_tau_sq_task"][0])
            sig_naive_arr[r] = float(res["sigma_tau_sq_naive"][0])
            rej_cross[r] = float(res["T_cross"][0] > Z95)
            rej_naive[r] = float(res["T_naive"][0] > Z95)
            err = abs(float(res["beta_hat"][0]) - tau_const)
            for qi in range(Q):
                cov_fc_c2[r, qi] = float(err <= Z975 * np.sqrt(res["V_FC_q"][0, qi]))
                cov_fc_c3[r, qi] = float(err <= Z975 * np.sqrt(res["V_FC_sharp_q"][0, qi]))
                cov_hc2[r, qi] = float(err <= Z975 * np.sqrt(res["V_HC2_k"][0]))

        # Exact Prop. 6(a) theoretical bias of KNT * C_naive
        KNT = float(K * N * T)
        if fc_type == "binary":
            theory_KNT_Cnaive = -(K - 1.0) * (tau_const ** 2)
            theory_sig_naive_bias = -((K - 1.0) / (K * T - 1.0)) * (tau_const ** 2)
        else:
            theory_KNT_Cnaive = (tau_const ** 2) / (K - 1.0)
            theory_sig_naive_bias = (tau_const ** 2) / ((K - 1.0) * (K * T - 1.0))

        rows = []
        for m_name, C_vec, sig_vec, rej_vec in [
            ("cross_task", C_cross_arr, sig_task_arr, rej_cross),
            ("naive_profile", C_naive_arr, sig_naive_arr, rej_naive),
        ]:
            rT, rT_se = _prop_mcse(rej_vec)
            for qi, q in enumerate(q_list):
                c2, se2 = _prop_mcse(cov_fc_c2[:, qi])
                c3, se3 = _prop_mcse(cov_fc_c3[:, qi])
                cb, seb = _prop_mcse(cov_hc2[:, qi])
                rows.append(
                    {
                        "scenario": f"fc_const_{fc_type}_K{K}_T{T}",
                        "method": m_name,
                        "attribute": "D_const_tau0.24",
                        "K_profiles": K,
                        "N": N,
                        "J_or_T": str(T),
                        "q": q,
                        "n_reps": n_reps,
                        "beta_bias": np.nan,
                        "beta_rmse": np.nan,
                        "true_sigma_tau_sq": 0.0,
                        "mean_sigma_tau_sq": float(np.mean(sig_vec)),
                        "bias_sigma_tau_sq": float(np.mean(sig_vec)),
                        "mcse_sigma_tau_sq": float(np.std(sig_vec, ddof=1) / np.sqrt(n_reps)),
                        "rmse_sigma_tau_sq": float(np.sqrt(np.mean(sig_vec ** 2))),
                        "offdiag_cov01_true": theory_KNT_Cnaive if m_name == "naive_profile" else 0.0,
                        "offdiag_cov01_mean": float(KNT * np.mean(C_vec)),
                        "offdiag_cov01_mcse": float(KNT * np.std(C_vec, ddof=1) / np.sqrt(n_reps)),
                        "cov_base": cb,
                        "cov_base_mcse": seb,
                        "cov_cr0": np.nan,
                        "cov_cr0_mcse": np.nan,
                        "cov_c2": c2 if m_name == "cross_task" else np.nan,
                        "cov_c2_mcse": se2 if m_name == "cross_task" else np.nan,
                        "cov_c3": c3 if m_name == "cross_task" else np.nan,
                        "cov_c3_mcse": se3 if m_name == "cross_task" else np.nan,
                        "min_V_c3": theory_sig_naive_bias if m_name == "naive_profile" else 0.0,
                        "rej_T": rT,
                        "rej_T_mcse": rT_se,
                        "pass_c2_cov": bool(c2 >= 0.95 - 3.0 * se2) if m_name == "cross_task" else None,
                        "pass_c3_cov": bool(c3 >= 0.95 - 3.0 * se3) if m_name == "cross_task" else None,
                        "pass_T_size": bool(rT <= 0.05 + 3.0 * rT_se),
                    }
                )
        return rows

    if kind == "fc_multi_attr":
        # Full multi-attribute binary forced-choice conjoint (6 attributes, [2,3,4,5,6,2] levels,
        # K in {2, 3} profiles/task, T in {5, 10, unequal}, random utility logit choice!).
        N = spec["N"]
        K = spec["K"]
        T_mode = spec["T_mode"]  # "T5", "T10", "unequal"
        levels = [2, 3, 4, 5, 6, 2]
        K_X = sum(m - 1 for m in levels)

        # Utility coefficients theta_i (logit scale):
        # k=0 (attr1, 2-lvl): mean=0.8, sd=1.2 (strong het);
        # k=1 (attr2_1, 3-lvl): mean=0.5, sd=0.0 (constant effect! tests naive C negative bias & cross-task null size!);
        # k=10 (attr5_1, 6-lvl): mean=0.6, sd=1.0 (het);
        # k=15 (attr6_1, 2-lvl): mean=0.0, sd=0.0 (true zero effect & zero het).
        theta_mean = np.zeros(K_X, dtype=np.float64)
        theta_mean[0] = 0.8
        theta_mean[1] = 0.5
        theta_mean[3] = -0.4
        theta_mean[10] = 0.6
        theta_sd = np.zeros(K_X, dtype=np.float64)
        theta_sd[0] = 1.2
        theta_sd[10] = 1.0

        # Compute exact population AMCE & sigma_tau_task^2 by high-precision Monte Carlo (200k tasks)
        # once deterministically using a fixed calibration seed!
        cal_rng = cell_rng("fc_multi_cal", {"K": K, "T_mode": T_mode})
        M_cal = 4000
        # For each respondent in calibration, draw 50 independent tasks to evaluate exact E[Y|theta_i]
        # Better: compute exact logit AMCE tau_i for each respondent over random opponent profiles (M_cal=2000, S=200)
        th_cal = theta_mean[None, :] + cal_rng.normal(0.0, 1.0, size=(M_cal, K_X)) * theta_sd[None, :]
        # Evaluate respondent-level AMCE for tracked coordinates [0, 1, 10, 15]
        track_k = [0, 1, 10, 15]
        track_names = ["attr1_L2_het", "attr2_L3_const_nonzero", "attr5_L6_het", "attr6_L2_zero"]
        attr_of_k = {0: (0, 1), 1: (1, 1), 10: (4, 1), 15: (5, 1)}

        def compute_resp_amces(theta_mat: np.ndarray, rng_loc: np.random.Generator, n_mc: int = 80) -> np.ndarray:
            # Returns (len(theta_mat), len(track_k)) approximate respondent AMCEs
            Nr = theta_mat.shape[0]
            out_amce = np.zeros((Nr, len(track_k)), dtype=np.float64)
            # Draw n_mc random K-profile tasks per respondent
            draws_all = np.stack([rng_loc.integers(0, m, size=(Nr, n_mc, K)) for m in levels], axis=-1)
            # Utility of profiles 1..K-1 (opponents) and baseline profile 0
            # Vectorize over (Nr, n_mc, K)
            W_flat = _build_dummy_matrix(levels, draws_all.reshape(-1, len(levels)))[:, 1:]
            X_all = W_flat.reshape(Nr, n_mc, K, K_X)
            U_all = np.einsum("nmka,na->nmk", X_all, theta_mat)  # (Nr, n_mc, K)

            # For each tracked coordinate (attr ell, level r vs 0), swap profile 0's attribute ell to r vs 0
            # Find column slice for each attribute
            col_starts = []
            c_idx = 0
            for m in levels:
                col_starts.append((c_idx, m - 1))
                c_idx += m - 1
            for ti, k in enumerate(track_k):
                ell, r_lvl = attr_of_k[k]
                cs, clen = col_starts[ell]
                # Contribution of attr ell currently in profile 0:
                curr_contrib = np.einsum("nma,na->nm", X_all[:, :, 0, cs:cs + clen], theta_mat[:, cs:cs + clen])
                u0_base = U_all[:, :, 0] - curr_contrib
                u0_at_0 = u0_base
                u0_at_r = u0_base + theta_mat[:, k][:, None]
                # Softmax prob of choosing profile 0 among K profiles
                opp_lse = np.log(np.sum(np.exp(U_all[:, :, 1:]), axis=2))  # (Nr, n_mc)
                p0_at_0 = 1.0 / (1.0 + np.exp(opp_lse - u0_at_0))
                p0_at_r = 1.0 / (1.0 + np.exp(opp_lse - u0_at_r))
                out_amce[:, ti] = (p0_at_r - p0_at_0).mean(axis=1)
            return out_amce

        cal_amces = compute_resp_amces(th_cal, cal_rng, n_mc=150)
        if T_mode == "unequal":
            T_cal = np.where(np.abs(th_cal[:, 0] - theta_mean[0]) > 1.0, 10, np.where(np.abs(th_cal[:, 0] - theta_mean[0]) > 0.4, 5, 2))
            w_t = T_cal / T_cal.sum()
            P_t = T_cal * (T_cal - 1.0)
            true_beta = (w_t[:, None] * cal_amces).sum(axis=0)
            true_sig_sq = np.sum(P_t[:, None] * (cal_amces - true_beta[None, :]) ** 2, axis=0) / P_t.sum()
        else:
            true_beta = cal_amces.mean(axis=0)
            true_sig_sq = np.var(cal_amces, axis=0, ddof=1)
        # Exact zero for constant-effect coordinates
        true_sig_sq[1] = 0.0
        true_sig_sq[3] = 0.0

        # Run n_reps simulations
        T_k = len(track_k)
        beta_hats = np.empty((n_reps, T_k))
        sig_cross = np.empty((n_reps, T_k))
        sig_naive = np.empty((n_reps, T_k))
        cov_c2 = np.empty((n_reps, T_k))  # at q=0 (PATE)
        cov_c3 = np.empty((n_reps, T_k))  # at q=0 (PATE)
        cov_c2_q1 = np.empty((n_reps, T_k))
        cov_c3_q1 = np.empty((n_reps, T_k))
        cov_hc2_q0 = np.empty((n_reps, T_k))
        rej_cross = np.empty((n_reps, T_k))
        rej_naive = np.empty((n_reps, T_k))
        min_vsharp = np.inf

        # Use deterministic population pool of size 4000 for exact SATE/PATE (fast & exact!)
        for r in range(n_reps):
            # Sample N respondents with replacement from calibrated finite superpopulation or fresh draw
            # Fresh draw for q=0, and for q=1 sample from calibrated pool (where respondent AMCEs are exact!)
            idx_samp = rng.choice(M_cal, size=N, replace=False)
            th_i = th_cal[idx_samp]
            amce_i = cal_amces[idx_samp]

            if T_mode == "T5":
                T_i = np.full(N, 5, dtype=int)
            elif T_mode == "T10":
                T_i = np.full(N, 10, dtype=int)
            else:
                T_i = np.where(np.abs(th_i[:, 0] - theta_mean[0]) > 1.0, 10, np.where(np.abs(th_i[:, 0] - theta_mean[0]) > 0.4, 5, 2))

            n_T = int(T_i.sum())
            resp_task = np.repeat(np.arange(N), T_i)
            task_within = np.concatenate([np.arange(t) for t in T_i])
            resp_id = np.repeat(resp_task, K)
            task_id = np.repeat(task_within, K)
            n_obs = n_T * K

            draws = np.column_stack([rng.integers(0, m, size=n_obs) for m in levels])
            W = _build_dummy_matrix(levels, draws)
            U = np.sum(W[:, 1:] * th_i[resp_id], axis=1) + rng.gumbel(0.0, 1.0, size=n_obs)
            U_mat = U.reshape(n_T, K)
            chosen = np.argmax(U_mat, axis=1)
            Y_mat = np.zeros((n_T, K), dtype=np.float64)
            Y_mat[np.arange(n_T), chosen] = 1.0

            res = forced_choice_estimator(resp_id, task_id, W, Y_mat.ravel(), q=[0.0, 1.0])
            min_vsharp = min(min_vsharp, float(np.min(res["V_FC_sharp_q"])))
            w_sate = T_i / float(n_T)
            beta_sate = (w_sate[:, None] * amce_i).sum(axis=0)
            # True PATE in pool of size M_cal (q_pool = N / M_cal = 0.125 -> evaluate q=0 against true_beta and q=1 against beta_sate)
            for ti, k in enumerate(track_k):
                bh = float(res["beta_hat"][k])
                beta_hats[r, ti] = bh
                sig_cross[r, ti] = float(res["sigma_tau_sq_task"][k])
                sig_naive[r, ti] = float(res["sigma_tau_sq_naive"][k])
                rej_cross[r, ti] = float(res["T_cross"][k] > Z95)
                rej_naive[r, ti] = float(res["T_naive"][k] > Z95)
                err0 = abs(bh - true_beta[ti])
                err1 = abs(bh - beta_sate[ti])
                cov_hc2_q0[r, ti] = float(err0 <= Z975 * np.sqrt(res["V_HC2_k"][k]))
                cov_c2[r, ti] = float(err0 <= Z975 * np.sqrt(res["V_FC_q"][k, 0]))
                cov_c3[r, ti] = float(err0 <= Z975 * np.sqrt(res["V_FC_sharp_q"][k, 0]))
                cov_c2_q1[r, ti] = float(err1 <= Z975 * np.sqrt(res["V_FC_q"][k, 1]))
                cov_c3_q1[r, ti] = float(err1 <= Z975 * np.sqrt(res["V_FC_sharp_q"][k, 1]))

        rows = []
        for ti, (k, name) in enumerate(zip(track_k, track_names)):
            for m_name, s_vec, r_vec in [
                ("cross_task", sig_cross[:, ti], rej_cross[:, ti]),
                ("naive_profile", sig_naive[:, ti], rej_naive[:, ti]),
            ]:
                rT, rT_se = _prop_mcse(r_vec)
                sig_m = float(np.mean(s_vec))
                sig_se = float(np.std(s_vec, ddof=1) / np.sqrt(n_reps))
                for q_val, c2_vec, c3_vec in [(0.0, cov_c2[:, ti], cov_c3[:, ti]), (1.0, cov_c2_q1[:, ti], cov_c3_q1[:, ti])]:
                    c2, se2 = _prop_mcse(c2_vec)
                    c3, se3 = _prop_mcse(c3_vec)
                    cb, seb = _prop_mcse(cov_hc2_q0[:, ti])
                    rows.append(
                        {
                            "scenario": f"fc_multi_K{K}_{T_mode}",
                            "method": m_name,
                            "attribute": name,
                            "K_profiles": K,
                            "N": N,
                            "J_or_T": T_mode,
                            "q": q_val,
                            "n_reps": n_reps,
                            "beta_bias": float(np.mean(beta_hats[:, ti] - true_beta[ti])),
                            "beta_rmse": float(np.sqrt(np.mean((beta_hats[:, ti] - true_beta[ti]) ** 2))),
                            "true_sigma_tau_sq": float(true_sig_sq[ti]),
                            "mean_sigma_tau_sq": sig_m,
                            "bias_sigma_tau_sq": sig_m - float(true_sig_sq[ti]),
                            "mcse_sigma_tau_sq": sig_se,
                            "rmse_sigma_tau_sq": float(np.sqrt(np.mean((s_vec - true_sig_sq[ti]) ** 2))),
                            "offdiag_cov01_true": np.nan,
                            "offdiag_cov01_mean": np.nan,
                            "offdiag_cov01_mcse": np.nan,
                            "cov_base": cb if q_val == 0.0 else np.nan,
                            "cov_base_mcse": seb if q_val == 0.0 else np.nan,
                            "cov_cr0": np.nan,
                            "cov_cr0_mcse": np.nan,
                            "cov_c2": c2 if m_name == "cross_task" else np.nan,
                            "cov_c2_mcse": se2 if m_name == "cross_task" else np.nan,
                            "cov_c3": c3 if m_name == "cross_task" else np.nan,
                            "cov_c3_mcse": se3 if m_name == "cross_task" else np.nan,
                            "min_V_c3": min_vsharp,
                            "rej_T": rT,
                            "rej_T_mcse": rT_se,
                            "pass_c2_cov": bool(c2 >= 0.95 - 3.0 * se2) if m_name == "cross_task" else None,
                            "pass_c3_cov": bool(c3 >= 0.95 - 3.0 * se3) if m_name == "cross_task" else None,
                            "pass_T_size": bool(rT <= 0.05 + 3.0 * rT_se) if true_sig_sq[ti] == 0.0 else None,
                        }
                    )
        return rows

    raise ValueError(f"Unknown conjoint scenario kind: {kind}")


def build_conjoint_tasks() -> list[dict[str, Any]]:
    tasks = [
        # 3a. Multi-attribute rating conjoint (6 attrs, 2-6 levels)
        dict(kind="multi_attr_rating", N=500, J_mode="J5"),
        dict(kind="multi_attr_rating", N=500, J_mode="J10"),
        dict(kind="multi_attr_rating", N=500, J_mode="unequal"),
        # 3b. Restricted conjoints (IPW WLS & prohibited combinations stratum-conditional)
        dict(kind="restricted_ipw", N=500, J=10),
        dict(kind="restricted_prohibited", N=500, J=10),
        # 3c(i). Exact Prop. 6(a) bias checks (binary vs continuous zero-sum, K=2 and K=3)
        dict(kind="fc_exact_bias", N=500, T=5, K=2, fc_type="binary"),
        dict(kind="fc_exact_bias", N=500, T=5, K=3, fc_type="binary"),
        dict(kind="fc_exact_bias", N=500, T=5, K=2, fc_type="continuous"),
        dict(kind="fc_exact_bias", N=500, T=5, K=3, fc_type="continuous"),
        # 3c(ii). Multi-attribute forced choice (6 attrs, 2-6 levels, K=2 and K=3, equal & unequal T_i)
        dict(kind="fc_multi_attr", N=500, K=2, T_mode="T5"),
        dict(kind="fc_multi_attr", N=500, K=2, T_mode="T10"),
        dict(kind="fc_multi_attr", N=500, K=2, T_mode="unequal"),
        dict(kind="fc_multi_attr", N=500, K=3, T_mode="T5"),
        dict(kind="fc_multi_attr", N=500, K=3, T_mode="T10"),
    ]
    return tasks


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--reps", type=int, default=5000)
    parser.add_argument("--parallel", action="store_true")
    parser.add_argument("--reduce-shards", type=str, default=None)
    parser.add_argument("--out", type=str, default="sim/results/conjoint_grid.csv")
    args = parser.parse_args()

    if args.reduce_shards is not None:
        files = sorted(glob.glob(os.path.join(args.reduce_shards, "*", "shard_conjoint.csv")))
        if not files:
            raise RuntimeError(f"No shard files found under {args.reduce_shards}")
        df = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
        os.makedirs(os.path.dirname(args.out), exist_ok=True)
        df.to_csv(args.out, index=False)
        print(f"Reduced {len(files)} conjoint shards -> {len(df)} rows saved to {args.out}")
        return

    tasks = build_conjoint_tasks()
    if args.parallel:
        idx = int(os.environ["VMPARALLEL_INSTANCE_INDEX"])
        total = int(os.environ["VMPARALLEL_TOTAL_INSTANCES"])
        shard_dir = os.environ["VMPARALLEL_INSTANCE_DIR"]
        mine = tasks[idx::total]
        save_path = os.path.join(shard_dir, "shard_conjoint.csv")
    else:
        idx, total = 0, 1
        mine = tasks
        save_path = args.out
        os.makedirs(os.path.dirname(save_path), exist_ok=True)

    t0 = time.time()
    all_rows: list[dict[str, Any]] = []
    for sp in mine:
        all_rows.extend(run_scenario(sp, n_reps=args.reps))
    df = pd.DataFrame(all_rows)
    df.to_csv(save_path, index=False)
    print(f"worker {idx}/{total} [conjoint]: {len(mine)} scenarios -> {len(df)} rows in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
