"""Multi-level factorial / conjoint estimators and restricted-conjoint adjustments.

Implements Section 2.1 (Extension 6a), including:
- Joint multi-attribute OLS (Section 2.1(1)-(3))
- Profile-level IPW WLS (Section 2.1(4a))
- Stratum-conditional combined-score estimation (Section 2.1(4b))
- Respondent-level survey weights with linear-weighted Hajek heterogeneity
  (Section 2.6 + audit/analysis_plan.md Section 2.5(2))
- Additive and Lin-interacted pre-treatment covariates (Section 2.4(1))
"""

from __future__ import annotations

from typing import Any, Mapping, Sequence

import numpy as np
import pandas as pd

from .results import FactorialResult
from .validation import (
    InferenceMode,
    augment_design_with_covariates,
    build_reference_dummy_matrix,
    check_dataframe_columns,
    check_unique_keys,
    coerce_float64_finite,
    compute_ci,
    factorize_ids,
    resolve_inference_mode,
    safe_sqrt,
    sample_sd,
    studentize_one_sided,
    validate_alpha,
    validate_inference_mode,
    validate_q,
    validate_respondent_constant_positive,
    validate_respondent_constant_prob,
)


def _solve_wls_bread(W: np.ndarray, w: np.ndarray) -> tuple[np.ndarray | None, bool]:
    """Compute H_w = (W^T diag(w) W)^{-1} safely, returning (None, False) if singular."""
    p_dim = W.shape[1]
    WtW = (W * w[:, None]).T @ W
    if np.linalg.matrix_rank(WtW) < p_dim:
        return None, False
    try:
        H = np.linalg.solve(WtW, np.eye(p_dim, dtype=np.float64))
    except np.linalg.LinAlgError:
        return None, False
    if not np.all(np.isfinite(H)):
        return None, False
    H = 0.5 * (H + H.T)
    return H, True


def _estimate_ols_from_design(
    W: np.ndarray,
    Y: np.ndarray,
    resp_codes: np.ndarray,
    coef_names: list[str],
    reference_levels: dict[str, Any],
    *,
    w_ipw: np.ndarray | None = None,
    w_resp: np.ndarray | None = None,
    pi_resp: np.ndarray | None = None,
    q: float = 0.0,
    alpha: float = 0.05,
    inference: InferenceMode = "normal",
    attribute_terms: Sequence[str] | None = None,
) -> FactorialResult:
    """Internal vectorized engine for Section 2.1 OLS, IPW WLS, and survey-weighted WLS."""
    n_S, p_dim = W.shape
    K_X = p_dim - 1
    N = int(resp_codes.max()) + 1
    J_i = np.bincount(resp_codes, minlength=N).astype(np.int64)
    J_min = int(J_i.min())
    J_max = int(J_i.max())
    is_balanced = bool(J_min == J_max)
    P_S = int(np.sum(J_i * (J_i - 1)))

    resolved_inf = resolve_inference_mode(inference, N)
    use_t = resolved_inf == "t"
    flags: list[str] = []
    nan = float("nan")

    has_resp_weights = w_resp is not None
    w_ipw_vec = np.ones(n_S, dtype=np.float64) if w_ipw is None else w_ipw
    w_resp_vec = np.ones(N, dtype=np.float64) if w_resp is None else w_resp
    w_resp_obs = w_resp_vec[resp_codes]
    w_tot = w_resp_obs * w_ipw_vec
    pi_vec = np.full(N, q, dtype=np.float64) if pi_resp is None else pi_resp
    attr_terms_tuple = tuple(coef_names if attribute_terms is None else attribute_terms)

    H, ok = _solve_wls_bread(W, w_tot)

    if not ok or H is None:
        flags.append("singular_design")
        nan_vec = np.full(p_dim, nan, dtype=np.float64)
        nan_mat = np.full((p_dim, p_dim), nan, dtype=np.float64)
        nan_sig = np.full((K_X, K_X), nan, dtype=np.float64)
        table = _build_nan_table(coef_names)
        return FactorialResult(
            N=N,
            n_S=n_S,
            P_S=P_S,
            J_min=J_min,
            J_max=J_max,
            is_balanced=is_balanced,
            q=q,
            alpha=alpha,
            inference=resolved_inf,
            weighted_ipw=w_ipw is not None,
            stratum_conditional=False,
            coef_names=tuple(coef_names),
            reference_levels=reference_levels,
            beta_hat=nan_vec,
            V_hc0=nan_mat,
            V_hc2=nan_mat,
            V_cr0=nan_mat,
            C_matrix=nan_mat,
            V_q_matrix=nan_mat,
            Sigma_tau_hat=nan_sig,
            table=table,
            warnings=tuple(flags),
            respondent_weighted=has_resp_weights,
            attribute_terms=attr_terms_tuple,
        )

    # Joint WLS / OLS estimate and scores
    beta_hat = H @ (W.T @ (w_tot * Y))
    e_hat = Y - W @ beta_hat
    u_raw = (w_ipw_vec * e_hat)[:, None] * W  # carries profile_ipw, excludes w_i
    u = w_resp_obs[:, None] * u_raw  # full WLS score

    # Hat diagonals h_ij^w = w_ij^tot * W_ij^T H_w W_ij
    h = w_tot * np.sum((W @ H) * W, axis=1)
    leverage_valid = bool(np.all(h < 1.0 - 1e-12))
    if not leverage_valid:
        flags.append("leverage_one")

    # Respondent summed scores U_i: shape (N, p_dim)
    U_i = np.zeros((N, p_dim), dtype=np.float64)
    np.add.at(U_i, resp_codes, u)

    meat_hc0 = u.T @ u
    meat_cr0 = U_i.T @ U_i

    V_hc0 = H @ meat_hc0 @ H
    V_cr0 = H @ meat_cr0 @ H
    C_matrix = H @ (meat_cr0 - meat_hc0) @ H

    # Transformed raw scores \tilde{u}_{ij}^{raw} = H_w u_{ij}^{raw}, weighted \tilde{u}^w = w_i \tilde{u}^{raw}
    u_tilde_raw = u_raw @ H
    U_tilde_raw_i = np.zeros((N, p_dim), dtype=np.float64)
    np.add.at(U_tilde_raw_i, resp_codes, u_tilde_raw)
    sum_utilde_raw2_i = np.zeros((N, p_dim), dtype=np.float64)
    np.add.at(sum_utilde_raw2_i, resp_codes, u_tilde_raw * u_tilde_raw)

    c_i_raw_trans = U_tilde_raw_i * U_tilde_raw_i - sum_utilde_raw2_i
    c_i_raw_trans[J_i == 1, :] = 0.0
    c_i_w_trans = (w_resp_vec * w_resp_vec)[:, None] * c_i_raw_trans

    if leverage_valid:
        inv_1mh = 1.0 / (1.0 - h)
        meat_hc2 = (u * inv_1mh[:, None]).T @ u
        V_hc2 = H @ meat_hc2 @ H
        if pi_resp is None:
            V_q_matrix = V_hc2 + (1.0 - q) * C_matrix
        else:
            u_tilde_w = w_resp_obs[:, None] * u_tilde_raw
            U_tilde_w_i = w_resp_vec[:, None] * U_tilde_raw_i
            one_minus_pi_resp = 1.0 - pi_vec
            one_minus_pi_obs = one_minus_pi_resp[resp_codes]
            C_pi_mat = (
                (U_tilde_w_i * one_minus_pi_resp[:, None]).T @ U_tilde_w_i
                - (u_tilde_w * one_minus_pi_obs[:, None]).T @ u_tilde_w
            )
            V_q_matrix = V_hc2 + C_pi_mat
    else:
        V_hc2 = np.full((p_dim, p_dim), nan, dtype=np.float64)
        V_q_matrix = np.full((p_dim, p_dim), nan, dtype=np.float64)

    # Joint AMCE covariance matrix \hat{\Sigma}_\tau (linear respondent weights w_i, NEVER w_i^2)
    W_tot = float(np.sum(w_resp_vec * J_i.astype(np.float64)))
    P_S_w = float(np.sum(w_resp_vec * (J_i * (J_i - 1)).astype(np.float64)))

    can_est_het = (N >= 2) and (P_S > 0) and (P_S_w > 0.0)
    if not can_est_het:
        if N < 2:
            flags.append("insufficient_respondents")
        if P_S <= 0:
            flags.append("no_repeated_rounds")
        Sigma_tau_hat = np.full((K_X, K_X), nan, dtype=np.float64)
        scale_het = nan
    else:
        scale_het = (W_tot * W_tot) / P_S_w
        if not has_resp_weights:
            Sigma_tau_hat = scale_het * C_matrix[1:, 1:]
        else:
            C_lin_mat = (
                (U_tilde_raw_i * w_resp_vec[:, None]).T @ U_tilde_raw_i
                - (u_tilde_raw * w_resp_obs[:, None]).T @ u_tilde_raw
            )
            Sigma_tau_hat = scale_het * C_lin_mat[1:, 1:]

    multi = J_i >= 2
    denom_j = (J_i[multi] - 1.0) if np.any(multi) else None

    rows: list[dict[str, Any]] = []
    for idx_k, name in enumerate(coef_names):
        col = idx_k + 1  # skip intercept at 0
        est = float(beta_hat[col])
        v_hc0_k = float(V_hc0[col, col])
        v_hc2_k = float(V_hc2[col, col])
        v_cr0_k = float(V_cr0[col, col])
        c_w_vec = c_i_w_trans[:, col]
        c_k = float(np.sum(c_w_vec))

        if P_S > 0 and denom_j is not None:
            c_sharp_k = float(np.sum(c_w_vec[multi] / denom_j))
            c_sharp_pi_k = float(np.sum(pi_vec[multi] * c_w_vec[multi] / denom_j))
        else:
            c_sharp_k = 0.0
            c_sharp_pi_k = 0.0

        if leverage_valid:
            if pi_resp is None:
                v_q_k = float(v_hc2_k + (1.0 - q) * c_k)
                v_sharp_k = float(v_q_k - q * max(c_sharp_k, 0.0))
                v_lin_k = float(v_q_k - q * c_sharp_k)
            else:
                v_q_k = float(v_hc2_k + np.sum((1.0 - pi_vec) * c_w_vec))
                v_sharp_k = float(v_q_k - max(c_sharp_pi_k, 0.0))
                v_lin_k = float(v_q_k - c_sharp_pi_k)
        else:
            v_q_k = nan
            v_sharp_k = nan
            v_lin_k = nan

        se_hc2_k = safe_sqrt(v_hc2_k)
        se_cr0_k = safe_sqrt(v_cr0_k)
        se_q_k = safe_sqrt(v_q_k)
        se_sharp_k = safe_sqrt(v_sharp_k)
        se_lin_k = safe_sqrt(v_lin_k)

        ci_q_norm, ci_q_t = compute_ci(est, se_q_k, alpha, N)
        ci_sh_norm, ci_sh_t = compute_ci(est, se_sharp_k, alpha, N)
        ci_q_k = ci_q_t if use_t else ci_q_norm
        ci_sh_k = ci_sh_t if use_t else ci_sh_norm

        if can_est_het:
            z_vec = w_resp_vec * c_i_raw_trans[:, col]  # linear w_i (equals c_vec when unweighted)
            sig2_k = float(scale_het * np.sum(z_vec))
            is_neg_k = bool(sig2_k < 0.0)
            sig_k = float(np.sqrt(max(sig2_k, 0.0)))
            z_bar_k = float(np.mean(z_vec))
            s_z_k = sample_sd(z_vec)
            se_sig2_naive_k = float(scale_het * np.sqrt(N) * s_z_k)
            t_k, p_norm_k, p_t_k = studentize_one_sided(
                numerator=float(np.sqrt(N) * z_bar_k),
                se=s_z_k,
                n_respondents=N,
                flags=flags,
                zero_se_flag="zero_se",
            )
            p_k = p_t_k if use_t else p_norm_k
        else:
            sig2_k = nan
            is_neg_k = False
            sig_k = nan
            se_sig2_naive_k = nan
            t_k = nan
            p_norm_k = nan
            p_t_k = nan
            p_k = nan

        rows.append(
            {
                "term": name,
                "estimate": est,
                "V_hc0": v_hc0_k,
                "V_hc2": v_hc2_k,
                "V_cr0": v_cr0_k,
                "C": c_k,
                "C_sharp": c_sharp_k,
                "V_q": v_q_k,
                "V_sharp_q": v_sharp_k,
                "V_lin_q": v_lin_k,
                "se_hc2": se_hc2_k,
                "se_cr0": se_cr0_k,
                "se_q": se_q_k,
                "se_sharp_q": se_sharp_k,
                "se_lin_q": se_lin_k,
                "ci_q_low": ci_q_k[0],
                "ci_q_high": ci_q_k[1],
                "ci_sharp_q_low": ci_sh_k[0],
                "ci_sharp_q_high": ci_sh_k[1],
                "sigma_tau_sq_hat": sig2_k,
                "sigma_tau_hat": sig_k,
                "is_negative": is_neg_k,
                "se_sigma_tau_sq_naive": se_sig2_naive_k,
                "T": t_k,
                "p_value": p_k,
                "p_value_norm": p_norm_k,
                "p_value_t": p_t_k,
            }
        )

    table = pd.DataFrame(rows).set_index("term")
    return FactorialResult(
        N=N,
        n_S=n_S,
        P_S=P_S,
        J_min=J_min,
        J_max=J_max,
        is_balanced=is_balanced,
        q=q,
        alpha=alpha,
        inference=resolved_inf,
        weighted_ipw=w_ipw is not None,
        stratum_conditional=False,
        coef_names=tuple(coef_names),
        reference_levels=reference_levels,
        beta_hat=beta_hat,
        V_hc0=V_hc0,
        V_hc2=V_hc2,
        V_cr0=V_cr0,
        C_matrix=C_matrix,
        V_q_matrix=V_q_matrix,
        Sigma_tau_hat=Sigma_tau_hat,
        table=table,
        warnings=tuple(flags),
        respondent_weighted=has_resp_weights,
        attribute_terms=attr_terms_tuple,
    )


def _build_nan_table(coef_names: Sequence[str]) -> pd.DataFrame:
    nan = float("nan")
    rows = [
        {
            "term": name,
            "estimate": nan,
            "V_hc0": nan,
            "V_hc2": nan,
            "V_cr0": nan,
            "C": nan,
            "C_sharp": nan,
            "V_q": nan,
            "V_sharp_q": nan,
            "V_lin_q": nan,
            "se_hc2": nan,
            "se_cr0": nan,
            "se_q": nan,
            "se_sharp_q": nan,
            "se_lin_q": nan,
            "ci_q_low": nan,
            "ci_q_high": nan,
            "ci_sharp_q_low": nan,
            "ci_sharp_q_high": nan,
            "sigma_tau_sq_hat": nan,
            "sigma_tau_hat": nan,
            "is_negative": False,
            "se_sigma_tau_sq_naive": nan,
            "T": nan,
            "p_value": nan,
            "p_value_norm": nan,
            "p_value_t": nan,
        }
        for name in coef_names
    ]
    return pd.DataFrame(rows).set_index("term")


def _resolve_stratum_weights(
    strata_vals: np.ndarray,
    stratum_weights: Mapping[Any, float] | None,
) -> dict[Any, float]:
    """Validate explicit stratum_weights or compute empirical stratum shares when None."""
    if stratum_weights is None:
        uniques, counts = np.unique(strata_vals, return_counts=True)
        total = float(np.sum(counts))
        return {s_key: float(cnt / total) for s_key, cnt in zip(uniques.tolist(), counts.tolist())}
    if not stratum_weights:
        raise ValueError("stratum_weights must be a non-empty mapping of stratum -> weight.")
    omega_map: dict[Any, float] = {}
    for s_key, w_val in stratum_weights.items():
        wf = float(w_val)
        if not np.isfinite(wf) or wf <= 0.0:
            raise ValueError(f"Stratum weight for {s_key!r} must be strictly positive, got {w_val!r}.")
        omega_map[s_key] = wf
    weight_sum = sum(omega_map.values())
    if abs(weight_sum - 1.0) > 1e-8:
        raise ValueError(
            f"stratum_weights must sum to 1 (within 1e-8), got sum = {weight_sum:.12g}."
        )
    return omega_map


def estimate_factorial(
    df: pd.DataFrame,
    *,
    attributes: Sequence[str],
    respondent: str = "respondent",
    round: str = "round",
    outcome: str = "outcome",
    reference_levels: Mapping[str, Any] | None = None,
    pre_encoded: bool = False,
    profile_ipw: str | None = None,
    weight: str | None = None,
    inclusion_prob: str | None = None,
    stratum: str | None = None,
    stratum_weights: Mapping[Any, float] | None = None,
    covariates: Sequence[str] | None = None,
    lin: bool = False,
    categorical_covariates: Sequence[str] | None = None,
    covariate_reference_levels: Mapping[str, Any] | None = None,
    q: float | None = None,
    alpha: float = 0.05,
    inference: InferenceMode = "normal",
) -> FactorialResult:
    """Estimate multi-level factorial / conjoint AMCEs, variances, and heterogeneity.

    Implements Section 2.1 (Steps 1-4), Section 2.4(1) additive/Lin covariates,
    and Section 2.6 respondent survey weights of ``theory/spec.md`` and
    ``audit/analysis_plan.md``.

    Parameters
    ----------
    df : pd.DataFrame
        Long-format repeated-measures table.
    attributes : Sequence[str]
        Column names of categorical/binary attributes (or pre-encoded dummy
        regressors when ``pre_encoded=True``).
    respondent, round, outcome : str
        Core identifier and outcome column names.
    reference_levels : Mapping[str, Any], optional
        Baseline level to omit for each attribute.
    pre_encoded : bool, default False
        If True, use ``attributes`` columns directly as numeric regressors.
    profile_ipw : str, optional
        Column containing strictly positive profile-level IPW weights
        ``w_ij^IPW = pi*(A_ij) / pi(A_ij)`` for restricted conjoints (Section 2.1(4a)).
    weight : str, optional
        Column containing strictly positive respondent-constant survey weights
        ``w_i > 0`` (linear-weighted Hajek heterogeneity per Section 2.6).
    inclusion_prob : str, optional
        Column containing respondent-constant inclusion probabilities ``pi_i in [0, 1]``.
        Mutually exclusive with scalar ``q``.
    stratum : str, optional
        Conditioning stratum column for restricted conjoints (Section 2.1(4b)).
        When provided, delegates to stratum-conditional combined-score estimation.
    stratum_weights : Mapping[Any, float], optional
        Target weights ``omega_s > 0`` summing to 1 over common-support strata ``R_0``.
        If ``stratum`` is provided and ``stratum_weights`` is None, uses empirical
        stratum shares ``n_s / n_S``.
    covariates : Sequence[str], optional
        Pre-treatment covariate columns (numeric or categorical, e.g. ``sample_stratum``
        or ``mod_<name>``).
    lin : bool, default False
        If True, center respondent-level covariates at the respondent mean (or
        survey-weighted respondent mean when ``weight`` is supplied) and interact
        them with all attribute dummies to estimate residual ``sigma_{tau|Z}^2``.
    categorical_covariates : Sequence[str], optional
        Subset of ``covariates`` to force reference-level dummy encoding even if numeric.
    covariate_reference_levels : Mapping[str, Any], optional
        Reference levels for categorical covariates.
    q : float, optional
        Sampled respondent share ``q = N / M`` in ``[0, 1]``. Defaults to 0.0 when
        neither ``q`` nor ``inclusion_prob`` is supplied.
    alpha : float, default 0.05
        Significance level in ``(0, 1)``.
    inference : {"normal", "t", "auto"}, default "normal"
        Primary reference distribution.
    """
    if stratum is not None:
        return estimate_stratum_conditional(
            df,
            attributes=attributes,
            stratum=stratum,
            stratum_weights=stratum_weights,
            respondent=respondent,
            round=round,
            outcome=outcome,
            reference_levels=reference_levels,
            pre_encoded=pre_encoded,
            profile_ipw=profile_ipw,
            weight=weight,
            inclusion_prob=inclusion_prob,
            covariates=covariates,
            lin=lin,
            categorical_covariates=categorical_covariates,
            covariate_reference_levels=covariate_reference_levels,
            q=q,
            alpha=alpha,
            inference=inference,
        )
    if stratum_weights is not None:
        raise ValueError("stratum_weights requires 'stratum' to be specified.")

    if inclusion_prob is not None and q is not None:
        raise ValueError("Specify at most one of 'inclusion_prob' or scalar 'q'.")
    qf = validate_q(0.0 if q is None else q)
    af = validate_alpha(alpha)
    inf_mode = validate_inference_mode(inference)

    req = [respondent, round, outcome, *attributes]
    if profile_ipw is not None:
        req.append(profile_ipw)
    if weight is not None:
        req.append(weight)
    if inclusion_prob is not None:
        req.append(inclusion_prob)
    if covariates is not None:
        req.extend(covariates)
    check_dataframe_columns(df, req)
    check_unique_keys(df, (respondent, round))

    Y = coerce_float64_finite(df[outcome], outcome)
    resp_codes, _ = factorize_ids(df[respondent])
    N = int(resp_codes.max()) + 1

    w_ipw: np.ndarray | None = None
    if profile_ipw is not None:
        w_ipw = coerce_float64_finite(df[profile_ipw], profile_ipw)
        if np.any(w_ipw <= 0.0):
            raise ValueError(f"profile_ipw column {profile_ipw!r} must be strictly positive.")

    w_resp: np.ndarray | None = None
    if weight is not None:
        _, w_resp = validate_respondent_constant_positive(df[weight], resp_codes, N, weight)

    pi_resp: np.ndarray | None = None
    if inclusion_prob is not None:
        _, pi_resp = validate_respondent_constant_prob(
            df[inclusion_prob], resp_codes, N, inclusion_prob
        )

    W, base_names, resolved_refs = build_reference_dummy_matrix(
        df,
        attributes=attributes,
        reference_levels=dict(reference_levels) if reference_levels is not None else None,
        pre_encoded=pre_encoded,
    )
    coef_names = list(base_names)
    if covariates is not None and len(covariates) > 0:
        W, coef_names, cov_refs = augment_design_with_covariates(
            W,
            base_names,
            df,
            resp_codes,
            N,
            covariates=covariates,
            lin=lin,
            categorical_covariates=categorical_covariates,
            covariate_reference_levels=(
                dict(covariate_reference_levels) if covariate_reference_levels is not None else None
            ),
            w_resp=w_resp,
        )
        resolved_refs = {**resolved_refs, **cov_refs}

    return _estimate_ols_from_design(
        W,
        Y,
        resp_codes,
        coef_names,
        resolved_refs,
        w_ipw=w_ipw,
        w_resp=w_resp,
        pi_resp=pi_resp,
        q=qf,
        alpha=af,
        inference=inf_mode,
        attribute_terms=base_names,
    )


def estimate_stratum_conditional(
    df: pd.DataFrame,
    *,
    attributes: Sequence[str],
    stratum: str,
    stratum_weights: Mapping[Any, float] | None = None,
    respondent: str = "respondent",
    round: str = "round",
    outcome: str = "outcome",
    reference_levels: Mapping[str, Any] | None = None,
    pre_encoded: bool = False,
    profile_ipw: str | None = None,
    weight: str | None = None,
    inclusion_prob: str | None = None,
    covariates: Sequence[str] | None = None,
    lin: bool = False,
    categorical_covariates: Sequence[str] | None = None,
    covariate_reference_levels: Mapping[str, Any] | None = None,
    q: float | None = None,
    alpha: float = 0.05,
    inference: InferenceMode = "normal",
) -> FactorialResult:
    """Stratum-conditional combined-score estimation for restricted conjoints.

    Implements Section 2.1(4b) of ``theory/spec.md`` (with optional respondent
    survey weights, profile IPW, and additive/Lin covariates), aggregating OLS/WLS
    across common-support strata ``s in R_0`` with target weights ``omega_s > 0``
    summing to 1.
    """
    if inclusion_prob is not None and q is not None:
        raise ValueError("Specify at most one of 'inclusion_prob' or scalar 'q'.")
    qf = validate_q(0.0 if q is None else q)
    af = validate_alpha(alpha)
    inf_mode = validate_inference_mode(inference)

    req = [respondent, round, outcome, stratum, *attributes]
    if profile_ipw is not None:
        req.append(profile_ipw)
    if weight is not None:
        req.append(weight)
    if inclusion_prob is not None:
        req.append(inclusion_prob)
    if covariates is not None:
        req.extend(covariates)
    check_dataframe_columns(df, req)
    check_unique_keys(df, (respondent, round))

    Y = coerce_float64_finite(df[outcome], outcome)
    resp_codes, _ = factorize_ids(df[respondent])
    strata_vals = df[stratum].to_numpy()
    omega_map = _resolve_stratum_weights(strata_vals, stratum_weights)

    N = int(resp_codes.max()) + 1
    n_S = int(len(df))
    J_i = np.bincount(resp_codes, minlength=N).astype(np.int64)
    J_min = int(J_i.min())
    J_max = int(J_i.max())
    is_balanced = bool(J_min == J_max)
    P_S = int(np.sum(J_i * (J_i - 1)))

    w_ipw_vec = np.ones(n_S, dtype=np.float64)
    if profile_ipw is not None:
        w_ipw_vec = coerce_float64_finite(df[profile_ipw], profile_ipw)
        if np.any(w_ipw_vec <= 0.0):
            raise ValueError(f"profile_ipw column {profile_ipw!r} must be strictly positive.")

    has_resp_weights = weight is not None
    w_resp_vec = np.ones(N, dtype=np.float64)
    if weight is not None:
        _, w_resp_vec = validate_respondent_constant_positive(df[weight], resp_codes, N, weight)
    w_resp_obs = w_resp_vec[resp_codes]
    w_tot = w_resp_obs * w_ipw_vec

    pi_resp: np.ndarray | None = None
    if inclusion_prob is not None:
        _, pi_resp = validate_respondent_constant_prob(
            df[inclusion_prob], resp_codes, N, inclusion_prob
        )
    pi_vec = np.full(N, qf, dtype=np.float64) if pi_resp is None else pi_resp

    resolved_inf = resolve_inference_mode(inf_mode, N)
    use_t = resolved_inf == "t"
    flags: list[str] = []
    nan = float("nan")

    in_r0_mask = np.isin(strata_vals, list(omega_map.keys()))
    r0_indices = np.flatnonzero(in_r0_mask)
    if r0_indices.size == 0:
        raise ValueError("No rows in df match any stratum key in stratum_weights.")

    # Build consistent design matrix columns across common-support strata R_0
    df_r0 = df.iloc[r0_indices]
    W_r0, base_names, resolved_refs = build_reference_dummy_matrix(
        df_r0,
        attributes=attributes,
        reference_levels=dict(reference_levels) if reference_levels is not None else None,
        pre_encoded=pre_encoded,
    )
    coef_names = list(base_names)
    if covariates is not None and len(covariates) > 0:
        resp_r0, _ = factorize_ids(df_r0[respondent])
        n_r0_resp = int(resp_r0.max()) + 1
        w_resp_r0: np.ndarray | None = None
        if has_resp_weights:
            _, w_resp_r0 = validate_respondent_constant_positive(
                df_r0[weight], resp_r0, n_r0_resp, weight  # type: ignore[arg-type]
            )
        W_r0, coef_names, cov_refs = augment_design_with_covariates(
            W_r0,
            base_names,
            df_r0,
            resp_r0,
            n_r0_resp,
            covariates=covariates,
            lin=lin,
            categorical_covariates=categorical_covariates,
            covariate_reference_levels=(
                dict(covariate_reference_levels) if covariate_reference_levels is not None else None
            ),
            w_resp=w_resp_r0,
        )
        resolved_refs = {**resolved_refs, **cov_refs}

    strata_r0 = strata_vals[r0_indices]
    Y_r0 = Y[r0_indices]
    p_dim = W_r0.shape[1]

    beta_strat = np.zeros(p_dim, dtype=np.float64)
    v_hc2_strat = np.zeros(p_dim, dtype=np.float64)
    v_hc0_strat = np.zeros(p_dim, dtype=np.float64)
    u_tilde_raw_strat = np.zeros((n_S, p_dim), dtype=np.float64)

    design_ok = True
    leverage_ok = True

    for s_key, omega_s in omega_map.items():
        local_idx = np.flatnonzero(strata_r0 == s_key)
        if local_idx.size == 0:
            flags.append("empty_stratum")
            design_ok = False
            break
        global_idx = r0_indices[local_idx]
        W_s = W_r0[local_idx, :]
        Y_s = Y_r0[local_idx]
        w_tot_s = w_tot[global_idx]
        w_ipw_s = w_ipw_vec[global_idx]
        w_resp_s = w_resp_obs[global_idx]

        H_s, ok_s = _solve_wls_bread(W_s, w_tot_s)
        if not ok_s or H_s is None:
            flags.append("singular_stratum_design")
            design_ok = False
            break

        beta_s = H_s @ (W_s.T @ (w_tot_s * Y_s))
        e_s = Y_s - W_s @ beta_s
        u_raw_s = (w_ipw_s * e_s)[:, None] * W_s
        u_tilde_raw_s = u_raw_s @ H_s
        u_tilde_w_s = w_resp_s[:, None] * u_tilde_raw_s
        h_s = w_tot_s * np.sum((W_s @ H_s) * W_s, axis=1)

        beta_strat += omega_s * beta_s
        u_tilde_raw_strat[global_idx, :] = omega_s * u_tilde_raw_s

        v_hc0_s = np.sum(u_tilde_w_s * u_tilde_w_s, axis=0)
        v_hc0_strat += (omega_s * omega_s) * v_hc0_s

        if np.all(h_s < 1.0 - 1e-12):
            v_hc2_s = np.sum((u_tilde_w_s * u_tilde_w_s) / (1.0 - h_s)[:, None], axis=0)
            v_hc2_strat += (omega_s * omega_s) * v_hc2_s
        else:
            leverage_ok = False
            if "stratum_leverage_one" not in flags:
                flags.append("stratum_leverage_one")

    if not design_ok:
        table = _build_nan_table(coef_names)
        return FactorialResult(
            N=N,
            n_S=n_S,
            P_S=P_S,
            J_min=J_min,
            J_max=J_max,
            is_balanced=is_balanced,
            q=qf,
            alpha=af,
            inference=resolved_inf,
            weighted_ipw=profile_ipw is not None,
            stratum_conditional=True,
            coef_names=tuple(coef_names),
            reference_levels=resolved_refs,
            beta_hat=np.full(p_dim, nan, dtype=np.float64),
            V_hc0=None,
            V_hc2=None,
            V_cr0=None,
            C_matrix=None,
            V_q_matrix=None,
            Sigma_tau_hat=None,
            table=table,
            warnings=tuple(flags),
            respondent_weighted=has_resp_weights,
            attribute_terms=tuple(base_names),
        )

    # Respondent-level combined cross-products across ALL rounds j = 1..J_i
    U_tilde_raw_i = np.zeros((N, p_dim), dtype=np.float64)
    sum_utilde_raw2_i = np.zeros((N, p_dim), dtype=np.float64)
    np.add.at(U_tilde_raw_i, resp_codes, u_tilde_raw_strat)
    np.add.at(sum_utilde_raw2_i, resp_codes, u_tilde_raw_strat * u_tilde_raw_strat)

    c_i_raw_strat = U_tilde_raw_i * U_tilde_raw_i - sum_utilde_raw2_i
    c_i_raw_strat[J_i == 1, :] = 0.0
    c_i_w_strat = (w_resp_vec * w_resp_vec)[:, None] * c_i_raw_strat
    U_tilde_w_i = w_resp_vec[:, None] * U_tilde_raw_i

    W_tot = float(np.sum(w_resp_vec * J_i.astype(np.float64)))
    P_S_w = float(np.sum(w_resp_vec * (J_i * (J_i - 1)).astype(np.float64)))

    can_est_het = (N >= 2) and (P_S > 0) and (P_S_w > 0.0)
    if not can_est_het:
        if N < 2:
            flags.append("insufficient_respondents")
        if P_S <= 0:
            flags.append("no_repeated_rounds")
        scale_het = nan
    else:
        scale_het = (W_tot * W_tot) / P_S_w

    multi = J_i >= 2
    denom_j = (J_i[multi] - 1.0) if np.any(multi) else None

    rows: list[dict[str, Any]] = []
    for idx_k, name in enumerate(coef_names):
        col = idx_k + 1
        est = float(beta_strat[col])
        c_w_vec = c_i_w_strat[:, col]
        c_k = float(np.sum(c_w_vec))
        v_hc0_k = float(v_hc0_strat[col])
        v_cr0_k = float(np.dot(U_tilde_w_i[:, col], U_tilde_w_i[:, col]))
        v_hc2_k = float(v_hc2_strat[col]) if leverage_ok else nan
        if P_S > 0 and denom_j is not None:
            c_sharp_k = float(np.sum(c_w_vec[multi] / denom_j))
            c_sharp_pi_k = float(np.sum(pi_vec[multi] * c_w_vec[multi] / denom_j))
        else:
            c_sharp_k = 0.0
            c_sharp_pi_k = 0.0

        if leverage_ok:
            if pi_resp is None:
                v_q_k = float(v_hc2_k + (1.0 - qf) * c_k)
                v_sharp_k = float(v_q_k - qf * max(c_sharp_k, 0.0))
                v_lin_k = float(v_q_k - qf * c_sharp_k)
            else:
                v_q_k = float(v_hc2_k + np.sum((1.0 - pi_vec) * c_w_vec))
                v_sharp_k = float(v_q_k - max(c_sharp_pi_k, 0.0))
                v_lin_k = float(v_q_k - c_sharp_pi_k)
        else:
            v_q_k = nan
            v_sharp_k = nan
            v_lin_k = nan

        se_hc2_k = safe_sqrt(v_hc2_k)
        se_cr0_k = safe_sqrt(v_cr0_k)
        se_q_k = safe_sqrt(v_q_k)
        se_sharp_k = safe_sqrt(v_sharp_k)
        se_lin_k = safe_sqrt(v_lin_k)

        ci_q_norm, ci_q_t = compute_ci(est, se_q_k, af, N)
        ci_sh_norm, ci_sh_t = compute_ci(est, se_sharp_k, af, N)
        ci_q_k = ci_q_t if use_t else ci_q_norm
        ci_sh_k = ci_sh_t if use_t else ci_sh_norm

        if can_est_het:
            z_vec = w_resp_vec * c_i_raw_strat[:, col]
            sig2_k = float(scale_het * np.sum(z_vec))
            is_neg_k = bool(sig2_k < 0.0)
            sig_k = float(np.sqrt(max(sig2_k, 0.0)))
            z_bar_k = float(np.mean(z_vec))
            s_z_k = sample_sd(z_vec)
            se_sig2_naive_k = float(scale_het * np.sqrt(N) * s_z_k)
            t_k, p_norm_k, p_t_k = studentize_one_sided(
                numerator=float(np.sqrt(N) * z_bar_k),
                se=s_z_k,
                n_respondents=N,
                flags=flags,
                zero_se_flag="zero_se",
            )
            p_k = p_t_k if use_t else p_norm_k
        else:
            sig2_k = nan
            is_neg_k = False
            sig_k = nan
            se_sig2_naive_k = nan
            t_k = nan
            p_norm_k = nan
            p_t_k = nan
            p_k = nan

        rows.append(
            {
                "term": name,
                "estimate": est,
                "V_hc0": v_hc0_k,
                "V_hc2": v_hc2_k,
                "V_cr0": v_cr0_k,
                "C": c_k,
                "C_sharp": c_sharp_k,
                "V_q": v_q_k,
                "V_sharp_q": v_sharp_k,
                "V_lin_q": v_lin_k,
                "se_hc2": se_hc2_k,
                "se_cr0": se_cr0_k,
                "se_q": se_q_k,
                "se_sharp_q": se_sharp_k,
                "se_lin_q": se_lin_k,
                "ci_q_low": ci_q_k[0],
                "ci_q_high": ci_q_k[1],
                "ci_sharp_q_low": ci_sh_k[0],
                "ci_sharp_q_high": ci_sh_k[1],
                "sigma_tau_sq_hat": sig2_k,
                "sigma_tau_hat": sig_k,
                "is_negative": is_neg_k,
                "se_sigma_tau_sq_naive": se_sig2_naive_k,
                "T": t_k,
                "p_value": p_k,
                "p_value_norm": p_norm_k,
                "p_value_t": p_t_k,
            }
        )

    table = pd.DataFrame(rows).set_index("term")
    return FactorialResult(
        N=N,
        n_S=n_S,
        P_S=P_S,
        J_min=J_min,
        J_max=J_max,
        is_balanced=is_balanced,
        q=qf,
        alpha=af,
        inference=resolved_inf,
        weighted_ipw=profile_ipw is not None,
        stratum_conditional=True,
        coef_names=tuple(coef_names),
        reference_levels=resolved_refs,
        beta_hat=beta_strat,
        V_hc0=None,
        V_hc2=None,
        V_cr0=None,
        C_matrix=None,
        V_q_matrix=None,
        Sigma_tau_hat=None,
        table=table,
        warnings=tuple(flags),
        respondent_weighted=has_resp_weights,
        attribute_terms=tuple(base_names),
    )
