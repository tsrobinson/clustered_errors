"""Standalone implementations of all estimators in theory/spec.md (v1.2).

Designed exclusively for A3 numerical verification and benchmarking (no code
shared with A6 pkg/). Includes both:
  - Fast batched NumPy implementations for balanced two-arm designs (used across
    5,000-replication Monte Carlo grids), and
  - General exact single-dataset implementations covering equal/unequal J_i,
    multi-attribute factorial & restricted conjoints (IPW WLS and
    stratum-conditional), K-profile forced choice, round FE / round-by-treatment,
    additive / Lin covariates, respondent FE, scalar CR2, survey weights, and
    first-order carryover diagnostics.
"""

from __future__ import annotations

from typing import Any

import numpy as np
from scipy import stats


# =============================================================================
# 1. Batched Balanced Two-Arm Core Estimators (Spec Sections 1.1 - 1.4 & 2.5)
# =============================================================================

def core_two_arm_balanced_batch(
    Y: np.ndarray,
    D: np.ndarray,
    q_grid: np.ndarray | list[float],
    alpha: float = 0.05,
    compute_cr2: bool = False,
) -> dict[str, np.ndarray]:
    """Compute core two-arm estimators on a batch of balanced datasets.

    Parameters
    ----------
    Y, D : ndarray of shape (B, N, J)
        Outcome and binary treatment arrays (float64).
    q_grid : sequence of floats in [0, 1]
        Sampled respondent shares q = N / M.
    alpha : float
        Nominal significance level (default 0.05).
    compute_cr2 : bool
        Whether to also compute exact scalar CR2 quantities (Spec Section 2.5).

    Returns
    -------
    dict mapping quantity names to arrays of shape (B,) or (B, len(q_grid)).
    """
    Y = np.asarray(Y, dtype=np.float64)
    D = np.asarray(D, dtype=np.float64)
    q_arr = np.asarray(q_grid, dtype=np.float64)  # (Q,)
    B, N, J = Y.shape
    n_S = float(N * J)
    P_S = float(N * J * (J - 1))

    K_i = D.sum(axis=2)  # (B, N)
    M_i = J - K_i
    N1 = K_i.sum(axis=1)  # (B,)
    N0 = n_S - N1

    valid_e1 = (N1 >= 1.0) & (N0 >= 1.0)
    valid_e2 = (N1 >= 2.0) & (N0 >= 2.0)

    # Safe denominators to avoid divide-by-zero warnings; mask invalid entries at end
    N1_safe = np.where(valid_e1, N1, 1.0)
    N0_safe = np.where(valid_e1, N0, 1.0)
    N1m1_safe = np.where(valid_e2, N1 - 1.0, 1.0)
    N0m1_safe = np.where(valid_e2, N0 - 1.0, 1.0)

    D_bar = N1_safe / n_S  # (B,)
    S_DD = (N1_safe * N0_safe) / n_S  # (B,)

    Y1_sum = (D * Y).sum(axis=(1, 2))
    Y0_sum = ((1.0 - D) * Y).sum(axis=(1, 2))
    Y1_bar = Y1_sum / N1_safe
    Y0_bar = Y0_sum / N0_safe
    tau_hat = Y1_bar - Y0_bar

    # Residuals e_ij = Y_ij - (D_ij Y1_bar + (1 - D_ij) Y0_bar)
    e = Y - (D * Y1_bar[:, None, None] + (1.0 - D) * Y0_bar[:, None, None])
    u = (D - D_bar[:, None, None]) * e  # (B, N, J)

    U_i = u.sum(axis=2)  # (B, N)
    U_i_sq = U_i * U_i
    u_sq_sum_i = (u * u).sum(axis=2)  # (B, N)
    c_i = U_i_sq - u_sq_sum_i  # (B, N)

    inv_SDD2 = 1.0 / (S_DD * S_DD)
    V_HC0 = u_sq_sum_i.sum(axis=1) * inv_SDD2
    V_CR0 = U_i_sq.sum(axis=1) * inv_SDD2
    C = c_i.sum(axis=1) * inv_SDD2

    # HC2 = s1^2 / N1 + s0^2 / N0 (Spec 1.2 exact equivalence)
    ss1 = (D * e * e).sum(axis=(1, 2))
    ss0 = ((1.0 - D) * e * e).sum(axis=(1, 2))
    s1_sq = ss1 / N1m1_safe
    s0_sq = ss0 / N0m1_safe
    V_HC2 = s1_sq / N1_safe + s0_sq / N0_safe

    # Classical homoskedastic OLS variance (for Ledger Finding 1)
    s2_pool = (ss1 + ss0) / (n_S - 2.0)
    V_OLS = s2_pool / S_DD

    # Target-population variance estimators (Spec 1.3)
    C_sharp = C / (J - 1.0)
    C_sharp_pos = np.maximum(C_sharp, 0.0)
    V_q = V_HC2[:, None] + (1.0 - q_arr[None, :]) * C[:, None]
    V_sharp_q = V_q - q_arr[None, :] * C_sharp_pos[:, None]
    V_lin_q = V_q - q_arr[None, :] * C_sharp[:, None]

    # Heterogeneity estimator and simple test T (Spec 1.4(1)-(2))
    kappa_un = (P_S / N) * (D_bar * (1.0 - D_bar)) ** 2  # (B,)
    sigma_tau_sq_hat = (n_S * n_S / P_S) * C
    c_bar = c_i.mean(axis=1)
    s_c = c_i.std(axis=1, ddof=1)
    se_naive = (np.sqrt(N) * s_c) / (P_S * (D_bar * (1.0 - D_bar)) ** 2)
    T_simple = np.where(s_c > 0.0, np.sqrt(N) * c_bar / np.where(s_c > 0.0, s_c, 1.0), np.nan)

    # Full Influence-Function SE and Test T_IF (Spec 1.4(3), uniform formula)
    e_sum_i = e.sum(axis=2)  # (B, N)
    eu_sum_i = (e * u).sum(axis=2)  # (B, N)
    Gamma_D_hat = -(2.0 / N) * (e_sum_i * U_i - eu_sum_i).sum(axis=1)
    gamma_D_hat = Gamma_D_hat / kappa_un - (2.0 * (1.0 - 2.0 * D_bar) / (D_bar * (1.0 - D_bar))) * sigma_tau_sq_hat

    G1_hat = -(2.0 * (1.0 - D_bar) / N) * (K_i * U_i).sum(axis=1)
    G0_hat = (2.0 * D_bar / N) * (M_i * U_i).sum(axis=1)

    De_sum_i = (D * e).sum(axis=2)  # (B, N)
    OneMinusDe_sum_i = ((1.0 - D) * e).sum(axis=2)  # (B, N)

    # Note: for balanced J, P_i - P_bar == 0 and J_i (D_bar_i - D_bar) / (n_S/N) = K_i/J - D_bar
    D_bar_i = K_i / J
    psi_i = (
        c_i / kappa_un[:, None]
        + gamma_D_hat[:, None] * (D_bar_i - D_bar[:, None])
        + (G1_hat / kappa_un)[:, None] * (N / N1_safe)[:, None] * De_sum_i
        + (G0_hat / kappa_un)[:, None] * (N / N0_safe)[:, None] * OneMinusDe_sum_i
    )
    s_psi = psi_i.std(axis=1, ddof=1)
    se_if = s_psi / np.sqrt(N)
    T_if = np.where(s_psi > 0.0, sigma_tau_sq_hat / np.where(s_psi > 0.0, se_if, 1.0), np.nan)

    out: dict[str, np.ndarray] = {
        "tau_hat": np.where(valid_e1, tau_hat, np.nan),
        "V_OLS": np.where(valid_e2, V_OLS, np.nan),
        "V_HC0": np.where(valid_e1, V_HC0, np.nan),
        "V_HC2": np.where(valid_e2, V_HC2, np.nan),
        "V_CR0": np.where(valid_e1, V_CR0, np.nan),
        "C": np.where(valid_e1, C, np.nan),
        "V_q": np.where(valid_e2[:, None], V_q, np.nan),
        "V_sharp_q": np.where(valid_e2[:, None], V_sharp_q, np.nan),
        "V_lin_q": np.where(valid_e2[:, None], V_lin_q, np.nan),
        "sigma_tau_sq_hat": np.where(valid_e1, sigma_tau_sq_hat, np.nan),
        "se_naive": np.where(valid_e1, se_naive, np.nan),
        "se_if": np.where(valid_e1, se_if, np.nan),
        "T_simple": np.where(valid_e1, T_simple, np.nan),
        "T_if": np.where(valid_e1, T_if, np.nan),
    }

    if compute_cr2:
        # Spec Section 2.5 exact scalar CR2
        valid_cr2 = valid_e2 & np.all((K_i < N1[:, None]) & (M_i < N0[:, None]), axis=1)
        w = u / S_DD[:, None, None]  # (B, N, J)
        w1_sum = (D * w).sum(axis=2)
        w0_sum = ((1.0 - D) * w).sum(axis=2)
        denom1 = np.where(valid_cr2[:, None], 1.0 - K_i / N1_safe[:, None], 1.0)
        denom0 = np.where(valid_cr2[:, None], 1.0 - M_i / N0_safe[:, None], 1.0)
        W_tilde_cr2 = w1_sum / np.sqrt(denom1) + w0_sum / np.sqrt(denom0)
        V_CR2 = (W_tilde_cr2 * W_tilde_cr2).sum(axis=1)
        C_CR2 = V_CR2 - V_HC2

        h_ij = D / N1_safe[:, None, None] + (1.0 - D) / N0_safe[:, None, None]
        hc2_i = ((w * w) / np.where(valid_e2[:, None, None], 1.0 - h_ij, 1.0)).sum(axis=2)
        c_i_cr2 = W_tilde_cr2 * W_tilde_cr2 - hc2_i
        C_CR2_sharp = C_CR2 / (J - 1.0)
        V_CR2_q = V_HC2[:, None] + (1.0 - q_arr[None, :]) * C_CR2[:, None]
        V_sharp_CR2_q = np.maximum(
            V_CR2_q - q_arr[None, :] * np.maximum(C_CR2_sharp, 0.0)[:, None], 0.0
        )
        sigma_tau_sq_cr2 = (n_S * n_S / P_S) * C_CR2
        s_c_cr2 = c_i_cr2.std(axis=1, ddof=1)
        T_cr2 = np.where(
            s_c_cr2 > 0.0,
            np.sqrt(N) * c_i_cr2.mean(axis=1) / np.where(s_c_cr2 > 0.0, s_c_cr2, 1.0),
            np.nan,
        )
        out.update(
            {
                "V_CR2": np.where(valid_cr2, V_CR2, np.nan),
                "C_CR2": np.where(valid_cr2, C_CR2, np.nan),
                "V_CR2_q": np.where(valid_cr2[:, None], V_CR2_q, np.nan),
                "V_sharp_CR2_q": np.where(valid_cr2[:, None], V_sharp_CR2_q, np.nan),
                "sigma_tau_sq_cr2": np.where(valid_cr2, sigma_tau_sq_cr2, np.nan),
                "T_cr2": np.where(valid_cr2, T_cr2, np.nan),
            }
        )

    return out


# =============================================================================
# 2. General Equal / Unequal J_i Two-Arm Estimator (Spec Sections 1 & 2.5)
# =============================================================================

def core_two_arm_general(
    resp_id: np.ndarray,
    D: np.ndarray,
    Y: np.ndarray,
    q: float | np.ndarray = 0.0,
    compute_cr2: bool = False,
) -> dict[str, Any]:
    """Exact single-dataset two-arm estimator for arbitrary J_i >= 1."""
    resp_id = np.asarray(resp_id)
    D = np.asarray(D, dtype=np.float64)
    Y = np.asarray(Y, dtype=np.float64)
    q_arr = np.atleast_1d(np.asarray(q, dtype=np.float64))

    _, inv, counts = np.unique(resp_id, return_inverse=True, return_counts=True)
    N = int(counts.shape[0])
    J_i = counts.astype(np.float64)
    P_i = J_i * (J_i - 1.0)
    n_S = float(D.shape[0])
    P_S = float(P_i.sum())

    N1 = float(D.sum())
    N0 = n_S - N1
    if N1 < 2.0 or N0 < 2.0 or N < 2 or P_S <= 0.0:
        return {"valid": False}

    D_bar = N1 / n_S
    S_DD = N1 * N0 / n_S
    Y1_bar = float((D * Y).sum() / N1)
    Y0_bar = float(((1.0 - D) * Y).sum() / N0)
    tau_hat = Y1_bar - Y0_bar

    e = Y - (D * Y1_bar + (1.0 - D) * Y0_bar)
    u = (D - D_bar) * e

    U_i = np.bincount(inv, weights=u, minlength=N)
    u_sq_i = np.bincount(inv, weights=u * u, minlength=N)
    c_i = U_i * U_i - u_sq_i
    c_i = np.where(J_i >= 2.0, c_i, 0.0)

    inv_SDD2 = 1.0 / (S_DD * S_DD)
    V_HC0 = float(u_sq_i.sum() * inv_SDD2)
    V_CR0 = float((U_i * U_i).sum() * inv_SDD2)
    C = float(c_i.sum() * inv_SDD2)

    s1_sq = float((D * e * e).sum() / (N1 - 1.0))
    s0_sq = float(((1.0 - D) * e * e).sum() / (N0 - 1.0))
    V_HC2 = s1_sq / N1 + s0_sq / N0

    # Respondent-scaled C_sharp (Spec 1.3(2)) vs naive global n_S/P_S scaling
    mask_j2 = J_i >= 2.0
    C_sharp = float(np.sum(c_i[mask_j2] / (J_i[mask_j2] - 1.0)) * inv_SDD2)
    C_sharp_global_naive = (n_S / P_S) * C

    V_q = V_HC2 + (1.0 - q_arr) * C
    V_sharp_q = V_q - q_arr * max(C_sharp, 0.0)
    V_sharp_global_naive_q = np.maximum(V_q - q_arr * max(C_sharp_global_naive, 0.0), 0.0)
    V_lin_q = V_q - q_arr * C_sharp

    # Heterogeneity + Full Unequal-J_i Influence Function (Spec 1.4(3))
    P_bar = P_S / N
    kappa_un = P_bar * (D_bar * (1.0 - D_bar)) ** 2
    sigma_tau_sq_hat = (n_S * n_S / P_S) * C
    c_bar = float(c_i.mean())
    s_c = float(c_i.std(ddof=1))
    se_naive = float(np.sqrt(N) * s_c / (P_S * (D_bar * (1.0 - D_bar)) ** 2))
    T_simple = float(np.sqrt(N) * c_bar / s_c) if s_c > 0.0 else np.nan

    K_i = np.bincount(inv, weights=D, minlength=N)
    M_i = J_i - K_i
    D_bar_i = K_i / J_i
    e_sum_i = np.bincount(inv, weights=e, minlength=N)
    eu_sum_i = np.bincount(inv, weights=e * u, minlength=N)
    De_sum_i = np.bincount(inv, weights=D * e, minlength=N)
    OneMinusDe_sum_i = np.bincount(inv, weights=(1.0 - D) * e, minlength=N)

    Gamma_D_hat = float(-(2.0 / N) * np.sum(e_sum_i * U_i - eu_sum_i))
    gamma_D_hat = Gamma_D_hat / kappa_un - (2.0 * (1.0 - 2.0 * D_bar) / (D_bar * (1.0 - D_bar))) * sigma_tau_sq_hat
    G1_hat = float(-(2.0 * (1.0 - D_bar) / N) * np.sum(K_i * U_i))
    G0_hat = float((2.0 * D_bar / N) * np.sum(M_i * U_i))

    psi_i = (
        c_i / kappa_un
        - ((P_i - P_bar) / P_bar) * sigma_tau_sq_hat
        + gamma_D_hat * (J_i * (D_bar_i - D_bar) / (n_S / N))
        + (G1_hat / kappa_un) * (N / N1) * De_sum_i
        + (G0_hat / kappa_un) * (N / N0) * OneMinusDe_sum_i
    )
    s_psi = float(psi_i.std(ddof=1))
    se_if = float(s_psi / np.sqrt(N))
    T_if = float(sigma_tau_sq_hat / se_if) if s_psi > 0.0 else np.nan

    res: dict[str, Any] = {
        "valid": True,
        "tau_hat": tau_hat,
        "V_HC0": V_HC0,
        "V_HC2": V_HC2,
        "V_CR0": V_CR0,
        "C": C,
        "C_sharp": C_sharp,
        "V_q": V_q,
        "V_sharp_q": V_sharp_q,
        "V_sharp_global_naive_q": V_sharp_global_naive_q,
        "V_lin_q": V_lin_q,
        "sigma_tau_sq_hat": sigma_tau_sq_hat,
        "se_naive": se_naive,
        "se_if": se_if,
        "T_simple": T_simple,
        "T_if": T_if,
        "psi_mean": float(psi_i.mean()),
    }

    if compute_cr2:
        if np.all((K_i < N1) & (M_i < N0)):
            w = u / S_DD
            w1_i = np.bincount(inv, weights=D * w, minlength=N)
            w0_i = np.bincount(inv, weights=(1.0 - D) * w, minlength=N)
            W_cr2_i = w1_i / np.sqrt(1.0 - K_i / N1) + w0_i / np.sqrt(1.0 - M_i / N0)
            h_ij = D / N1 + (1.0 - D) / N0
            hc2_i = np.bincount(inv, weights=(w * w) / (1.0 - h_ij), minlength=N)
            c_i_cr2 = np.where(J_i >= 2.0, W_cr2_i * W_cr2_i - hc2_i, 0.0)
            V_CR2 = float(np.sum(W_cr2_i * W_cr2_i))
            C_CR2 = float(V_CR2 - V_HC2)
            C_CR2_sharp = float(np.sum(c_i_cr2[mask_j2] / (J_i[mask_j2] - 1.0)))
            V_CR2_q = V_HC2 + (1.0 - q_arr) * C_CR2
            V_sharp_CR2_q = np.maximum(V_CR2_q - q_arr * max(C_CR2_sharp, 0.0), 0.0)
            s_c_cr2 = float(c_i_cr2.std(ddof=1))
            T_cr2 = float(np.sqrt(N) * c_i_cr2.mean() / s_c_cr2) if s_c_cr2 > 0.0 else np.nan
            res.update(
                {
                    "valid_cr2": True,
                    "V_CR2": V_CR2,
                    "C_CR2": C_CR2,
                    "C_CR2_sharp": C_CR2_sharp,
                    "V_CR2_q": V_CR2_q,
                    "V_sharp_CR2_q": V_sharp_CR2_q,
                    "sigma_tau_sq_cr2": float((n_S * n_S / P_S) * C_CR2),
                    "T_cr2": T_cr2,
                }
            )
        else:
            res["valid_cr2"] = False
    return res


# =============================================================================
# 3. Extension 6a: Multi-Attribute OLS & Restricted Conjoints (Spec 2.1)
# =============================================================================

def multi_attribute_estimator(
    resp_id: np.ndarray,
    W: np.ndarray,
    Y: np.ndarray,
    q: float | np.ndarray = 0.0,
    obs_weights: np.ndarray | None = None,
) -> dict[str, Any]:
    """Spec Section 2.1: Multi-attribute OLS or Profile-level IPW WLS.

    W has shape (n_S, 1 + K_X) with intercept in column 0.
    """
    resp_id = np.asarray(resp_id)
    W = np.asarray(W, dtype=np.float64)
    Y = np.asarray(Y, dtype=np.float64)
    q_arr = np.atleast_1d(np.asarray(q, dtype=np.float64))
    n_S, p_dim = W.shape
    _, inv, counts = np.unique(resp_id, return_inverse=True, return_counts=True)
    N = int(counts.shape[0])
    J_i = counts.astype(np.float64)
    P_S = float(np.sum(J_i * (J_i - 1.0)))

    if obs_weights is None:
        w_obs = np.ones(n_S, dtype=np.float64)
    else:
        w_obs = np.asarray(obs_weights, dtype=np.float64)

    Ww = W * w_obs[:, None]
    WtW = Ww.T @ W
    H = np.linalg.inv(WtW)
    beta_hat = H @ (Ww.T @ Y)
    e = Y - W @ beta_hat

    # Leverages h_ij^w = w_ij * W_ij^T H W_ij
    WH = W @ H
    h = w_obs * np.sum(WH * W, axis=1)
    if np.any(h >= 1.0 - 1e-12):
        return {"valid": False}

    # Weighted scores u_ij^w = w_ij W_ij e_ij; transformed u_tilde = H u_ij^w
    u = Ww * e[:, None]  # (n_S, p_dim)
    u_tilde = u @ H.T  # (n_S, p_dim)

    # Aggregate to respondent level
    U_tilde_i = np.zeros((N, p_dim), dtype=np.float64)
    np.add.at(U_tilde_i, inv, u_tilde)
    u_tilde_sq_i = np.zeros((N, p_dim), dtype=np.float64)
    np.add.at(u_tilde_sq_i, inv, u_tilde * u_tilde)

    V_HC0_mat = u_tilde.T @ u_tilde
    V_HC2_mat = (u_tilde / np.sqrt(1.0 - h)[:, None]).T @ (u_tilde / np.sqrt(1.0 - h)[:, None])
    V_CR0_mat = U_tilde_i.T @ U_tilde_i
    C_mat = V_CR0_mat - V_HC0_mat

    Sigma_tau_hat = (n_S * n_S / P_S) * C_mat[1:, 1:]

    # Per non-intercept coordinate k = 1 .. K_X
    c_ik = U_tilde_i[:, 1:] ** 2 - u_tilde_sq_i[:, 1:]  # (N, K_X)
    c_ik[J_i < 2.0, :] = 0.0
    C_kk = c_ik.sum(axis=0)  # (K_X,)
    mask_j2 = J_i >= 2.0
    C_sharp_k = np.sum(c_ik[mask_j2, :] / (J_i[mask_j2, None] - 1.0), axis=0)

    V_HC2_k = np.diag(V_HC2_mat)[1:]
    V_k_q = V_HC2_k[:, None] + (1.0 - q_arr[None, :]) * C_kk[:, None]
    V_sharp_k_q = V_k_q - q_arr[None, :] * np.maximum(C_sharp_k, 0.0)[:, None]
    V_CR0_k = np.diag(V_CR0_mat)[1:]

    sigma_tau_sq_k = (n_S * n_S / P_S) * C_kk
    s_ck = c_ik.std(axis=0, ddof=1)
    T_k = np.where(s_ck > 0.0, np.sqrt(N) * c_ik.mean(axis=0) / np.where(s_ck > 0.0, s_ck, 1.0), np.nan)

    return {
        "valid": True,
        "beta_hat": beta_hat[1:],
        "V_HC0_k": np.diag(V_HC0_mat)[1:],
        "V_HC2_k": V_HC2_k,
        "V_CR0_k": V_CR0_k,
        "C_kk": C_kk,
        "C_mat": C_mat[1:, 1:],
        "Sigma_tau_hat": Sigma_tau_hat,
        "sigma_tau_sq_k": sigma_tau_sq_k,
        "V_k_q": V_k_q,
        "V_sharp_k_q": V_sharp_k_q,
        "T_k": T_k,
    }


def stratum_conditional_estimator(
    resp_id: np.ndarray,
    W: np.ndarray,
    Y: np.ndarray,
    stratum: np.ndarray,
    common_strata: list[Any],
    stratum_weights: dict[Any, float],
    target_col: int,
    q: float | np.ndarray = 0.0,
) -> dict[str, Any]:
    """Spec Section 2.1(4)(b): Stratum-conditional combined-score estimator."""
    resp_id = np.asarray(resp_id)
    W = np.asarray(W, dtype=np.float64)
    Y = np.asarray(Y, dtype=np.float64)
    stratum = np.asarray(stratum)
    q_arr = np.atleast_1d(np.asarray(q, dtype=np.float64))

    _, inv, counts = np.unique(resp_id, return_inverse=True, return_counts=True)
    N = int(counts.shape[0])
    J_i = counts.astype(np.float64)
    n_S = float(Y.shape[0])
    P_S = float(np.sum(J_i * (J_i - 1.0)))

    u_tilde_strat = np.zeros(Y.shape[0], dtype=np.float64)
    beta_strat = 0.0
    V_HC2_strat = 0.0

    for s in common_strata:
        omega_s = float(stratum_weights[s])
        idx = np.where(stratum == s)[0]
        Ws = W[idx]
        Ys = Y[idx]
        Hs = np.linalg.inv(Ws.T @ Ws)
        bs = Hs @ (Ws.T @ Ys)
        es = Ys - Ws @ bs
        hs = np.sum((Ws @ Hs) * Ws, axis=1)
        if np.any(hs >= 1.0 - 1e-12):
            return {"valid": False}
        us = Ws * es[:, None]
        u_tilde_s = (us @ Hs.T)[:, target_col]
        V_HC2_s = float(np.sum((u_tilde_s * u_tilde_s) / (1.0 - hs)))

        beta_strat += omega_s * float(bs[target_col])
        V_HC2_strat += (omega_s * omega_s) * V_HC2_s
        u_tilde_strat[idx] = omega_s * u_tilde_s

    U_i = np.bincount(inv, weights=u_tilde_strat, minlength=N)
    u_sq_i = np.bincount(inv, weights=u_tilde_strat * u_tilde_strat, minlength=N)
    c_i = np.where(J_i >= 2.0, U_i * U_i - u_sq_i, 0.0)
    C_strat = float(c_i.sum())
    mask_j2 = J_i >= 2.0
    C_sharp_strat = float(np.sum(c_i[mask_j2] / (J_i[mask_j2] - 1.0)))
    sigma_tau_sq_strat = float((n_S * n_S / P_S) * C_strat)

    V_q = V_HC2_strat + (1.0 - q_arr) * C_strat
    V_sharp_q = V_q - q_arr * max(C_sharp_strat, 0.0)
    s_c = float(c_i.std(ddof=1))
    T_strat = float(np.sqrt(N) * c_i.mean() / s_c) if s_c > 0.0 else np.nan

    return {
        "valid": True,
        "beta_hat": beta_strat,
        "V_HC2": V_HC2_strat,
        "C": C_strat,
        "sigma_tau_sq_hat": sigma_tau_sq_strat,
        "V_q": V_q,
        "V_sharp_q": V_sharp_q,
        "T": T_strat,
    }


# =============================================================================
# 4. Extension 6b: Forced-Choice K-Profile Tasks (Spec 2.2)
# =============================================================================

def forced_choice_estimator(
    resp_id: np.ndarray,
    task_id: np.ndarray,
    W: np.ndarray,
    Y: np.ndarray,
    q: float | np.ndarray = 0.0,
) -> dict[str, Any]:
    """Spec Section 2.2: Cross-task forced-choice estimator + naive profile diagnostic.

    Works for arbitrary K >= 2 profiles per task and equal or unequal T_i >= 1 tasks.
    """
    resp_id = np.asarray(resp_id)
    task_id = np.asarray(task_id)
    W = np.asarray(W, dtype=np.float64)
    Y = np.asarray(Y, dtype=np.float64)
    q_arr = np.atleast_1d(np.asarray(q, dtype=np.float64))
    n_S, p_dim = W.shape

    # Map unique respondents and unique (respondent, task) pairs
    _, r_inv, r_prof_counts = np.unique(resp_id, return_inverse=True, return_counts=True)
    N = int(r_prof_counts.shape[0])

    # Pair encoding for (r_inv, task_id)
    t_max = int(task_id.max()) + 1
    rt_key = r_inv.astype(np.int64) * t_max + task_id.astype(np.int64)
    _, rt_inv = np.unique(rt_key, return_inverse=True)
    n_T = int(rt_inv.max()) + 1

    # Map each unique (resp, task) back to its respondent index
    task_to_resp = np.empty(n_T, dtype=np.int64)
    task_to_resp[rt_inv] = r_inv
    T_i = np.bincount(task_to_resp, minlength=N).astype(np.float64)
    P_T = float(np.sum(T_i * (T_i - 1.0)))

    H = np.linalg.inv(W.T @ W)
    beta_hat = H @ (W.T @ Y)
    e = Y - W @ beta_hat
    h = np.sum((W @ H) * W, axis=1)
    if np.any(h >= 1.0 - 1e-12) or P_T <= 0.0 or n_T < 2:
        return {"valid": False}

    u = W * e[:, None]
    u_tilde = u @ H.T  # (n_S, p_dim)

    # Task-aggregated transformed scores U_tilde_{i,t}
    U_tilde_task = np.zeros((n_T, p_dim), dtype=np.float64)
    np.add.at(U_tilde_task, rt_inv, u_tilde)

    # Respondent-aggregated transformed scores U_tilde_i
    U_tilde_resp = np.zeros((N, p_dim), dtype=np.float64)
    np.add.at(U_tilde_resp, task_to_resp, U_tilde_task)

    # Task-level squared sum per respondent
    U_task_sq_resp = np.zeros((N, p_dim), dtype=np.float64)
    np.add.at(U_task_sq_resp, task_to_resp, U_tilde_task * U_tilde_task)

    V_CR0_task = U_tilde_task.T @ U_tilde_task
    V_task = (n_T / (n_T - 1.0)) * V_CR0_task
    V_CR0_resp = U_tilde_resp.T @ U_tilde_resp
    C_cross_mat = V_CR0_resp - V_CR0_task

    # Per non-intercept coordinate k
    c_ik_cross = U_tilde_resp[:, 1:] ** 2 - U_task_sq_resp[:, 1:]
    c_ik_cross[T_i < 2.0, :] = 0.0
    C_cross_kk = c_ik_cross.sum(axis=0)
    mask_t2 = T_i >= 2.0
    C_cross_sharp_k = np.sum(c_ik_cross[mask_t2, :] / (T_i[mask_t2, None] - 1.0), axis=0)

    V_task_k = np.diag(V_task)[1:]
    V_FC_q = V_task_k[:, None] + (1.0 - q_arr[None, :]) * C_cross_kk[:, None]
    V_FC_sharp_q = V_FC_q - q_arr[None, :] * np.maximum(C_cross_sharp_k, 0.0)[:, None]

    sigma_tau_sq_task = (n_T * n_T / P_T) * C_cross_kk
    s_ck_cross = c_ik_cross.std(axis=0, ddof=1)
    T_cross = np.where(
        s_ck_cross > 0.0,
        np.sqrt(N) * c_ik_cross.mean(axis=0) / np.where(s_ck_cross > 0.0, s_ck_cross, 1.0),
        np.nan,
    )

    # Diagnostic ONLY: naive profile-level C_naive (all cross-products)
    u_tilde_sq_resp = np.zeros((N, p_dim), dtype=np.float64)
    np.add.at(u_tilde_sq_resp, r_inv, u_tilde * u_tilde)
    V_HC0_mat = u_tilde.T @ u_tilde
    V_HC2_mat = (u_tilde / np.sqrt(1.0 - h)[:, None]).T @ (u_tilde / np.sqrt(1.0 - h)[:, None])
    C_naive_kk = np.diag(V_CR0_resp - V_HC0_mat)[1:]
    J_prof_i = r_prof_counts.astype(np.float64)
    P_S_prof = float(np.sum(J_prof_i * (J_prof_i - 1.0)))
    sigma_tau_sq_naive = (n_S * n_S / P_S_prof) * C_naive_kk
    c_ik_naive = U_tilde_resp[:, 1:] ** 2 - u_tilde_sq_resp[:, 1:]
    s_ck_naive = c_ik_naive.std(axis=0, ddof=1)
    T_naive = np.where(
        s_ck_naive > 0.0,
        np.sqrt(N) * c_ik_naive.mean(axis=0) / np.where(s_ck_naive > 0.0, s_ck_naive, 1.0),
        np.nan,
    )

    return {
        "valid": True,
        "beta_hat": beta_hat[1:],
        "V_task_k": V_task_k,
        "V_HC2_k": np.diag(V_HC2_mat)[1:],
        "V_CR0_resp_k": np.diag(V_CR0_resp)[1:],
        "C_cross_kk": C_cross_kk,
        "C_naive_kk": C_naive_kk,
        "V_FC_q": V_FC_q,
        "V_FC_sharp_q": V_FC_sharp_q,
        "sigma_tau_sq_task": sigma_tau_sq_task,
        "sigma_tau_sq_naive": sigma_tau_sq_naive,
        "T_cross": T_cross,
        "T_naive": T_naive,
    }


# =============================================================================
# 5. Extension 6c: Round FE (RFE) and Round-by-Treatment (RT) (Spec 2.3)
# =============================================================================

def round_effects_balanced_batch(
    Y: np.ndarray,
    D: np.ndarray,
    q_grid: np.ndarray | list[float],
) -> dict[str, np.ndarray]:
    """Spec Section 2.3: RFE and RT estimators on balanced (B, N, J) batch."""
    Y = np.asarray(Y, dtype=np.float64)
    D = np.asarray(D, dtype=np.float64)
    q_arr = np.asarray(q_grid, dtype=np.float64)
    B, N, J = Y.shape

    # --- 1. Additive Round Fixed Effects (RFE) ---
    D_bar_j = D.mean(axis=1, keepdims=True)  # (B, 1, J)
    Y_bar_j = Y.mean(axis=1, keepdims=True)
    D_tilde = D - D_bar_j
    Y_tilde = Y - Y_bar_j

    S_DD_rfe = (D_tilde * D_tilde).sum(axis=(1, 2))  # (B,)
    tau_rfe = (D_tilde * Y_tilde).sum(axis=(1, 2)) / S_DD_rfe
    e_rfe = Y_tilde - tau_rfe[:, None, None] * D_tilde
    u_rfe = D_tilde * e_rfe

    U_i_rfe = u_rfe.sum(axis=2)
    u_sq_i_rfe = (u_rfe * u_rfe).sum(axis=2)
    c_i_rfe = U_i_rfe * U_i_rfe - u_sq_i_rfe
    inv_SDD2 = 1.0 / (S_DD_rfe * S_DD_rfe)
    C_rfe = c_i_rfe.sum(axis=1) * inv_SDD2
    h_rfe = (1.0 / N) + (D_tilde * D_tilde) / S_DD_rfe[:, None, None]
    V_HC2_rfe = ((u_rfe * u_rfe) / (1.0 - h_rfe)).sum(axis=(1, 2)) * inv_SDD2
    V_rfe_q = V_HC2_rfe[:, None] + (1.0 - q_arr[None, :]) * C_rfe[:, None]
    V_rfe_sharp_q = V_rfe_q - (q_arr[None, :] / (J - 1.0)) * np.maximum(C_rfe, 0.0)[:, None]
    sigma_tau_sq_rfe = (N * J / (J - 1.0)) * C_rfe
    s_c_rfe = c_i_rfe.std(axis=1, ddof=1)
    T_rfe = np.where(s_c_rfe > 0.0, np.sqrt(N) * c_i_rfe.mean(axis=1) / np.where(s_c_rfe > 0.0, s_c_rfe, 1.0), np.nan)

    # --- 2. Round-by-Treatment Interactions (RT) ---
    N1_j = D.sum(axis=1)  # (B, J)
    N0_j = N - N1_j
    valid_rt = np.all((N1_j >= 2.0) & (N0_j >= 2.0), axis=1)
    N1_j_s = np.where(valid_rt[:, None], N1_j, 2.0)
    N0_j_s = np.where(valid_rt[:, None], N0_j, 2.0)

    Y1_j = (D * Y).sum(axis=1) / N1_j_s  # (B, J)
    Y0_j = ((1.0 - D) * Y).sum(axis=1) / N0_j_s
    tau_j = Y1_j - Y0_j
    tau_rt = tau_j.mean(axis=1)

    e1_j = Y - Y1_j[:, None, :]
    e0_j = Y - Y0_j[:, None, :]
    w_rt = (1.0 / J) * (
        (D / N1_j_s[:, None, :]) * e1_j - ((1.0 - D) / N0_j_s[:, None, :]) * e0_j
    )
    W_i_rt = w_rt.sum(axis=2)
    w_sq_i_rt = (w_rt * w_rt).sum(axis=2)
    c_i_rt = W_i_rt * W_i_rt - w_sq_i_rt
    C_rt = c_i_rt.sum(axis=1)

    s1_j_sq = (D * e1_j * e1_j).sum(axis=1) / (N1_j_s - 1.0)
    s0_j_sq = ((1.0 - D) * e0_j * e0_j).sum(axis=1) / (N0_j_s - 1.0)
    V_HC2_rt = (1.0 / (J * J)) * (s1_j_sq / N1_j_s + s0_j_sq / N0_j_s).sum(axis=1)
    V_rt_q = V_HC2_rt[:, None] + (1.0 - q_arr[None, :]) * C_rt[:, None]
    V_rt_sharp_q = V_rt_q - (q_arr[None, :] / (J - 1.0)) * np.maximum(C_rt, 0.0)[:, None]
    sigma_tau_sq_rt = (N * J / (J - 1.0)) * C_rt
    s_c_rt = c_i_rt.std(axis=1, ddof=1)
    T_rt = np.where(s_c_rt > 0.0, np.sqrt(N) * c_i_rt.mean(axis=1) / np.where(s_c_rt > 0.0, s_c_rt, 1.0), np.nan)

    return {
        "tau_rfe": tau_rfe,
        "V_rfe_q": V_rfe_q,
        "V_rfe_sharp_q": V_rfe_sharp_q,
        "sigma_tau_sq_rfe": sigma_tau_sq_rfe,
        "T_rfe": T_rfe,
        "tau_rt": np.where(valid_rt, tau_rt, np.nan),
        "V_rt_q": np.where(valid_rt[:, None], V_rt_q, np.nan),
        "V_rt_sharp_q": np.where(valid_rt[:, None], V_rt_sharp_q, np.nan),
        "sigma_tau_sq_rt": np.where(valid_rt, sigma_tau_sq_rt, np.nan),
        "T_rt": np.where(valid_rt, T_rt, np.nan),
    }


# =============================================================================
# 6. Extension 6d: Respondent Fixed Effects (Spec 2.4(2))
# =============================================================================

def respondent_fe_balanced_batch(
    Y: np.ndarray,
    D: np.ndarray,
    q_grid: np.ndarray | list[float],
    p_design: float | None = None,
) -> dict[str, np.ndarray]:
    """Spec Section 2.4(2): Respondent FE within estimator (balanced J >= 2)."""
    Y = np.asarray(Y, dtype=np.float64)
    D = np.asarray(D, dtype=np.float64)
    q_arr = np.asarray(q_grid, dtype=np.float64)
    B, N, J = Y.shape

    K_i = D.sum(axis=2)  # (B, N)
    D_bar_i = K_i / J
    Y_bar_i = Y.mean(axis=2)
    A_i = K_i * (J - K_i) / J  # (B, N)
    pi_0_hat = (A_i == 0.0).mean(axis=1)

    sum_A = A_i.sum(axis=1)  # (B,)
    valid = sum_A > 0.0
    sum_A_s = np.where(valid, sum_A, 1.0)

    D_dem = D - D_bar_i[:, :, None]
    Y_dem = Y - Y_bar_i[:, :, None]
    tau_fe = (D_dem * Y_dem).sum(axis=(1, 2)) / sum_A_s
    e_fe = Y_dem - tau_fe[:, None, None] * D_dem
    u_fe = D_dem * e_fe

    U_i_fe = u_fe.sum(axis=2)
    u_sq_i_fe = (u_fe * u_fe).sum(axis=2)
    inv_A2 = 1.0 / (sum_A_s * sum_A_s)

    V_HC0_fe = u_sq_i_fe.sum(axis=1) * inv_A2
    V_CR0_fe = (U_i_fe * U_i_fe).sum(axis=1) * inv_A2
    C_fe_unadj = V_CR0_fe - V_HC0_fe

    # DF-adjusted FE gap (Spec 2.4(2))
    c_i_adj = U_i_fe * U_i_fe - (J / (J - 1.0)) * u_sq_i_fe
    C_fe_adj = c_i_adj.sum(axis=1) * inv_A2

    if J == 2:
        nan_b = np.full(B, np.nan)
        nan_bq = np.full((B, len(q_arr)), np.nan)
        return {
            "tau_fe": np.where(valid, tau_fe, np.nan),
            "V_CR0_fe": np.where(valid, V_CR0_fe, np.nan),
            "C_fe_unadj": np.where(valid, C_fe_unadj, np.nan),
            "C_fe_adj": np.where(valid, C_fe_adj, np.nan),
            "pi_0_hat": pi_0_hat,
            "sigma_tau_sq_fe": nan_b,
            "sigma_tau_sq_fe_unadj": nan_b,
            "T_fe": nan_b,
            "V_fe_sharp_q": nan_bq,
            "status": "not_identified_at_J_equals_2",
        }

    if p_design is not None:
        v_p = np.full(B, p_design * (1.0 - p_design))
    else:
        D_bar = D.mean(axis=(1, 2))
        v_p = D_bar * (1.0 - D_bar)

    phi_fe = ((J - 2.0) * (1.0 + (J - 3.0) * (J + 2.0) * v_p)) / (J * (J - 1.0) ** 2 * v_p)
    sigma_tau_sq_fe = (N / phi_fe) * C_fe_adj
    sigma_tau_sq_fe_unadj = (N / phi_fe) * C_fe_unadj
    s_c_adj = c_i_adj.std(axis=1, ddof=1)
    T_fe = np.where(
        s_c_adj > 0.0,
        np.sqrt(N) * c_i_adj.mean(axis=1) / np.where(s_c_adj > 0.0, s_c_adj, 1.0),
        np.nan,
    )
    V_fe_sharp_q = np.maximum(
        V_CR0_fe[:, None] - (q_arr[None, :] / phi_fe[:, None]) * np.maximum(C_fe_adj, 0.0)[:, None],
        0.0,
    )
    return {
        "tau_fe": np.where(valid, tau_fe, np.nan),
        "V_CR0_fe": np.where(valid, V_CR0_fe, np.nan),
        "C_fe_unadj": np.where(valid, C_fe_unadj, np.nan),
        "C_fe_adj": np.where(valid, C_fe_adj, np.nan),
        "pi_0_hat": pi_0_hat,
        "sigma_tau_sq_fe": np.where(valid, sigma_tau_sq_fe, np.nan),
        "sigma_tau_sq_fe_unadj": np.where(valid, sigma_tau_sq_fe_unadj, np.nan),
        "T_fe": np.where(valid, T_fe, np.nan),
        "V_fe_sharp_q": np.where(valid[:, None], V_fe_sharp_q, np.nan),
        "status": "ok",
    }


# =============================================================================
# 7. Extension 6f: Survey Weights (Spec 2.6)
# =============================================================================

def survey_weighted_estimator(
    Y: np.ndarray,
    D: np.ndarray,
    w_i: np.ndarray,
    pi_i: np.ndarray,
) -> dict[str, Any]:
    """Spec Section 2.6: Balanced weighted estimator (N, J) with respondent weights."""
    Y = np.asarray(Y, dtype=np.float64)
    D = np.asarray(D, dtype=np.float64)
    w_i = np.asarray(w_i, dtype=np.float64)
    pi_i = np.asarray(pi_i, dtype=np.float64)
    N, J = Y.shape

    K_i = D.sum(axis=1)
    W1 = float(np.sum(w_i * K_i))
    W0 = float(np.sum(w_i * (J - K_i)))
    W_tot = W1 + W0
    N1 = float(K_i.sum())
    N0 = float(N * J - N1)
    if N1 < 2 or N0 < 2 or np.any(w_i / W1 >= 1.0) or np.any(w_i / W0 >= 1.0):
        return {"valid": False}

    D_bar_w = W1 / W_tot
    S_DD_w = W1 * W0 / W_tot
    Y1_w = float(np.sum(w_i[:, None] * D * Y) / W1)
    Y0_w = float(np.sum(w_i[:, None] * (1.0 - D) * Y) / W0)
    tau_w = Y1_w - Y0_w

    e_w = Y - (D * Y1_w + (1.0 - D) * Y0_w)
    u_raw = (D - D_bar_w) * e_w
    u_w = w_i[:, None] * u_raw

    c_raw_i = u_raw.sum(axis=1) ** 2 - (u_raw * u_raw).sum(axis=1)
    c_w_i = (w_i * w_i) * c_raw_i
    h_w = (w_i[:, None] * D) / W1 + (w_i[:, None] * (1.0 - D)) / W0

    # Linear-weighted Hajek heterogeneity estimator (Spec 2.6(3))
    denom_lin = np.sum(w_i) * J * (J - 1.0) * (D_bar_w * (1.0 - D_bar_w)) ** 2
    sigma_tau_sq_w = float(np.sum(w_i * c_raw_i) / denom_lin)
    # Naive w_i^2 comparator (to verify its reweighting bias)
    denom_sq = np.sum(w_i * w_i) * J * (J - 1.0) * (D_bar_w * (1.0 - D_bar_w)) ** 2
    sigma_tau_sq_w2_naive = float(np.sum(c_w_i) / denom_sq)

    z_w_i = w_i * c_raw_i
    s_zw = float(z_w_i.std(ddof=1))
    T_w = float(np.sqrt(N) * z_w_i.mean() / s_zw) if s_zw > 0.0 else np.nan

    inv_Sw2 = 1.0 / (S_DD_w * S_DD_w)
    V_HC2_w = float(np.sum((u_w * u_w) / (1.0 - h_w)) * inv_Sw2)
    V_CR0_w = float(np.sum(u_w.sum(axis=1) ** 2) * inv_Sw2)
    V_w_pi = V_HC2_w + float(np.sum((1.0 - pi_i) * c_w_i) * inv_Sw2)
    V_sharp_w_pi = V_w_pi - (1.0 / (J - 1.0)) * max(float(np.sum(pi_i * c_w_i) * inv_Sw2), 0.0)

    return {
        "valid": True,
        "tau_w": tau_w,
        "V_HC2_w": V_HC2_w,
        "V_CR0_w": V_CR0_w,
        "V_w_pi": V_w_pi,
        "V_sharp_w_pi": V_sharp_w_pi,
        "sigma_tau_sq_w": sigma_tau_sq_w,
        "sigma_tau_sq_w2_naive": sigma_tau_sq_w2_naive,
        "T_w": T_w,
    }


# =============================================================================
# 8. Section 3: First-Order Interactive Carryover Diagnostic (Spec Section 3)
# =============================================================================

def carryover_diagnostic_batch(
    Y: np.ndarray,
    D: np.ndarray,
    drop_round1: bool = True,
) -> dict[str, np.ndarray]:
    """Spec Section 3: Adjacent vs. non-adjacent lag-stratified diagnostic."""
    Y = np.asarray(Y, dtype=np.float64)
    D = np.asarray(D, dtype=np.float64)
    if drop_round1:
        Y_sub = Y[:, :, 1:]
        D_sub = D[:, :, 1:]
    else:
        Y_sub = Y
        D_sub = D

    B, N, Jp = Y_sub.shape
    n_sub = float(N * Jp)
    N1 = D_sub.sum(axis=(1, 2))
    N0 = n_sub - N1
    valid = (N1 >= 1.0) & (N0 >= 1.0)
    N1_s = np.where(valid, N1, 1.0)
    N0_s = np.where(valid, N0, 1.0)

    D_bar = N1_s / n_sub
    Y1_bar = (D_sub * Y_sub).sum(axis=(1, 2)) / N1_s
    Y0_bar = ((1.0 - D_sub) * Y_sub).sum(axis=(1, 2)) / N0_s
    e = Y_sub - (D_sub * Y1_bar[:, None, None] + (1.0 - D_sub) * Y0_bar[:, None, None])
    u = (D_sub - D_bar[:, None, None]) * e

    v_prime = (D_bar * (1.0 - D_bar)) ** 2
    P_adj = 2.0 * (Jp - 1.0)
    P_nonadj = (Jp - 1.0) * (Jp - 2.0)

    c_adj = 2.0 * (u[:, :, :-1] * u[:, :, 1:]).sum(axis=2)  # (B, N)
    c_tot = u.sum(axis=2) ** 2 - (u * u).sum(axis=2)
    c_nonadj = c_tot - c_adj

    sigma_adj = c_adj.mean(axis=1) / (P_adj * v_prime)
    sigma_nonadj = c_nonadj.mean(axis=1) / (P_nonadj * v_prime)
    delta_i = c_adj / (P_adj * v_prime[:, None]) - c_nonadj / (P_nonadj * v_prime[:, None])
    s_delta = delta_i.std(axis=1, ddof=1)
    T_carry = np.where(
        s_delta > 0.0,
        np.sqrt(N) * delta_i.mean(axis=1) / np.where(s_delta > 0.0, s_delta, 1.0),
        np.nan,
    )
    p_val_carry = 2.0 * (1.0 - stats.norm.cdf(np.abs(T_carry)))

    return {
        "sigma_tau_sq_adj": np.where(valid, sigma_adj, np.nan),
        "sigma_tau_sq_nonadj": np.where(valid, sigma_nonadj, np.nan),
        "T_carry": np.where(valid, T_carry, np.nan),
        "p_val_carry": np.where(valid, p_val_carry, np.nan),
    }


# =============================================================================
# 9. Benchmarks: Vectorized Respondent-Cluster Bootstrap & Abadie et al. CCV
# =============================================================================

def cluster_bootstrap_two_arm(
    Y: np.ndarray,
    D: np.ndarray,
    rng: np.random.Generator,
    n_boot: int = 399,
) -> dict[str, float]:
    """Exact pairs respondent-cluster bootstrap for balanced (N, J) via sufficient stats."""
    N, J = Y.shape
    K_i = D.sum(axis=1)
    M_i = J - K_i
    S1_i = (D * Y).sum(axis=1)
    S0_i = ((1.0 - D) * Y).sum(axis=1)
    Q1_i = (D * Y * Y).sum(axis=1)
    Q0_i = ((1.0 - D) * Y * Y).sum(axis=1)

    # Draw Multinomial(N, 1/N) respondent multiplicities (n_boot, N)
    idx = rng.integers(0, N, size=(n_boot, N))
    # Build multiplicity matrix W_boot of shape (n_boot, N)
    W_boot = np.zeros((n_boot, N), dtype=np.float64)
    rows = np.repeat(np.arange(n_boot), N)
    np.add.at(W_boot, (rows, idx.ravel()), 1.0)

    n_S = float(N * J)
    P_S = float(N * J * (J - 1))

    N1_b = W_boot @ K_i
    N0_b = n_S - N1_b
    valid = (N1_b >= 2.0) & (N0_b >= 2.0)
    N1_s = np.where(valid, N1_b, 1.0)
    N0_s = np.where(valid, N0_b, 1.0)

    D_bar_b = N1_s / n_S
    S_DD_b = N1_s * N0_s / n_S
    Y1_b = (W_boot @ S1_i) / N1_s
    Y0_b = (W_boot @ S0_i) / N0_s
    tau_b = Y1_b - Y0_b

    # Compute U_i^(b) and u_sq_i^(b) for all (b, i) without expanding to J:
    # U_i = (1 - D_bar)(S1_i - K_i Y1_bar) - D_bar(S0_i - M_i Y0_bar)
    one_m_Db = (1.0 - D_bar_b)[:, None]
    Db = D_bar_b[:, None]
    Y1_col = Y1_b[:, None]
    Y0_col = Y0_b[:, None]

    e1_sum = S1_i[None, :] - Y1_col * K_i[None, :]
    e0_sum = S0_i[None, :] - Y0_col * M_i[None, :]
    U_bi = one_m_Db * e1_sum - Db * e0_sum

    e1_sq = Q1_i[None, :] - 2.0 * Y1_col * S1_i[None, :] + (Y1_col * Y1_col) * K_i[None, :]
    e0_sq = Q0_i[None, :] - 2.0 * Y0_col * S0_i[None, :] + (Y0_col * Y0_col) * M_i[None, :]
    u_sq_bi = (one_m_Db * one_m_Db) * e1_sq + (Db * Db) * e0_sq

    c_bi = U_bi * U_bi - u_sq_bi
    C_b = np.sum(W_boot * c_bi, axis=1) / (S_DD_b * S_DD_b)
    sigma_sq_b = (n_S * n_S / P_S) * C_b

    tau_b = tau_b[valid]
    sigma_sq_b = sigma_sq_b[valid]
    return {
        "boot_var_tau": float(np.var(tau_b, ddof=1)),
        "boot_se_sigma_sq": float(np.std(sigma_sq_b, ddof=1)),
        "boot_ci_sigma_sq_lo": float(np.quantile(sigma_sq_b, 0.025)),
        "boot_ci_sigma_sq_hi": float(np.quantile(sigma_sq_b, 0.975)),
    }


def abadie_ccv_two_arm(
    Y: np.ndarray,
    D: np.ndarray,
    q_grid: np.ndarray | list[float],
    rng: np.random.Generator,
    n_splits: int = 4,
) -> dict[str, Any]:
    """Abadie, Athey, Imbens & Wooldridge (2022, QJE) CCV estimator (Eqs. 13-14).

    Specialization to p_k = 1 (all J rounds observed per sampled respondent).
    Averages over n_splits=4 random half-splits (E[Z_ij] = 0.5) as in Section VI
    of Abadie et al. (2022, p. 20). Also records the fraction of clusters lacking
    treatment variation in the estimation half-split (where tau_i* falls back to tau*).
    """
    N, J = Y.shape
    q_arr = np.asarray(q_grid, dtype=np.float64)
    n_S = float(N * J)
    N1 = float(D.sum())
    N0 = n_S - N1
    if N1 < 2.0 or N0 < 2.0:
        return {"valid": False}

    D_bar = N1 / n_S
    Y1_bar = float((D * Y).sum() / N1)
    Y0_bar = float(((1.0 - D) * Y).sum() / N0)
    e = Y - (D * Y1_bar + (1.0 - D) * Y0_bar)
    u = (D - D_bar) * e
    S_DD = N1 * N0 / n_S
    V_CR0 = float(np.sum(u.sum(axis=1) ** 2) / (S_DD * S_DD))

    v_ccv_1_splits = []
    fallback_fracs = []
    denom_scale = (n_S * n_S) * (D_bar * (1.0 - D_bar)) ** 2

    for _ in range(n_splits):
        Z = rng.binomial(1, 0.5, size=(N, J)).astype(np.float64)
        Z_bar = float(Z.mean())
        if Z_bar <= 0.0 or Z_bar >= 1.0:
            continue
        Z0 = 1.0 - Z
        n1_0 = float((Z0 * D).sum())
        n0_0 = float((Z0 * (1.0 - D)).sum())
        if n1_0 < 1.0 or n0_0 < 1.0:
            continue
        alpha_star = float((Z0 * (1.0 - D) * Y).sum() / n0_0)
        y1_star = float((Z0 * D * Y).sum() / n1_0)
        tau_star = y1_star - alpha_star

        # Within-cluster tau_i^* on Z=0 split; fallback to tau_star if no variation
        k1_0 = (Z0 * D).sum(axis=1)
        k0_0 = (Z0 * (1.0 - D)).sum(axis=1)
        has_var = (k1_0 >= 1.0) & (k0_0 >= 1.0)
        fallback_fracs.append(float(1.0 - has_var.mean()))

        y1_i0 = np.where(has_var, (Z0 * D * Y).sum(axis=1) / np.where(has_var, k1_0, 1.0), 0.0)
        y0_i0 = np.where(has_var, (Z0 * (1.0 - D) * Y).sum(axis=1) / np.where(has_var, k0_0, 1.0), 0.0)
        tau_i_star = np.where(has_var, y1_i0 - y0_i0, tau_star)

        # Evaluate on Z=1 split (Eq. 13, p. 20)
        U_star = Y - alpha_star - tau_star * D
        a_star = (D - D_bar) * U_star - (tau_i_star[:, None] - tau_star) * D_bar * (1.0 - D_bar)
        S_i1 = (Z * a_star).sum(axis=1)
        Q_i1 = (Z * a_star * a_star).sum(axis=1)

        term = (1.0 / (Z_bar * Z_bar)) * (S_i1 * S_i1) - ((1.0 - Z_bar) / (Z_bar * Z_bar)) * Q_i1
        v_ccv_1_splits.append(float(term.sum() / denom_scale))

    if not v_ccv_1_splits:
        return {"valid": False}

    V_CCV_1 = float(np.mean(v_ccv_1_splits))
    V_CCV_q = q_arr * V_CCV_1 + (1.0 - q_arr) * V_CR0
    return {
        "valid": True,
        "V_CCV_1": V_CCV_1,
        "V_CCV_q": V_CCV_q,
        "V_CR0": V_CR0,
        "fallback_frac": float(np.mean(fallback_fracs)),
    }


def abadie_tscb_two_arm(
    Y: np.ndarray,
    D: np.ndarray,
    q: float,
    rng: np.random.Generator,
    n_boot: int = 199,
) -> dict[str, Any]:
    """Abadie et al. (2022, Algorithm 1, p. 22) Two-Stage Cluster Bootstrap.

    Per Algorithm 1 (p. 21): well-defined ONLY when every sampled cluster has
    0 < W_{k,m} < 1 (both treated and control observations). Returns
    defined=False if any cluster is mono-arm.
    """
    N, J = Y.shape
    K_i = D.sum(axis=1)
    mono_arm_frac = float(np.mean((K_i == 0) | (K_i == J)))
    if mono_arm_frac > 0.0:
        return {"defined": False, "mono_arm_frac": mono_arm_frac, "V_TSCB": np.nan}

    W_m = K_i / J
    # Pseudo-population size M_pseudo = round(N / q) if q > 0 else large replication
    if q >= 1.0:
        r_mult = 1
    elif q <= 0.0:
        r_mult = 0  # resample with replacement (q -> 0 limit)
    else:
        r_mult = max(1, int(round(1.0 / q)))

    # Pre-split each respondent's treated and control outcomes
    Y1_list = [Y[i, D[i] == 1.0] for i in range(N)]
    Y0_list = [Y[i, D[i] == 0.0] for i in range(N)]

    tau_boots = np.empty(n_boot, dtype=np.float64)
    for b in range(n_boot):
        if q >= 1.0:
            samp_clusters = np.arange(N)
        elif q <= 0.0:
            samp_clusters = rng.integers(0, N, size=N)
        else:
            # Pseudo-population of r_mult copies of each cluster, SRSWOR of size N
            pseudo = np.repeat(np.arange(N), r_mult)
            samp_clusters = rng.choice(pseudo, size=N, replace=False)

        # Stage 1d: draw assignment prob A_m from empirical W_m
        A_draw = W_m[rng.integers(0, N, size=N)]
        n1_draw = np.floor(J * A_draw).astype(int)
        n0_draw = np.floor(J * (1.0 - A_draw)).astype(int)

        s1, c1, s0, c0 = 0.0, 0, 0.0, 0
        for idx_pos, m in enumerate(samp_clusters):
            k1 = n1_draw[idx_pos]
            k0 = n0_draw[idx_pos]
            if k1 > 0:
                y1m = Y1_list[m]
                s1 += float(y1m[rng.integers(0, y1m.shape[0], size=k1)].sum())
                c1 += k1
            if k0 > 0:
                y0m = Y0_list[m]
                s0 += float(y0m[rng.integers(0, y0m.shape[0], size=k0)].sum())
                c0 += k0
        tau_boots[b] = (s1 / c1) - (s0 / c0) if (c1 > 0 and c0 > 0) else np.nan

    return {
        "defined": True,
        "mono_arm_frac": 0.0,
        "V_TSCB": float(np.nanvar(tau_boots, ddof=1)),
    }
