"""Extension estimators (Sections 2.3-2.6) and carryover diagnostic (Section 3).

Implements:
- Section 2.3 (Extension 6c): Additive round FE (RFE) and round-by-treatment (RT)
- Section 2.4 (Extension 6d): Additive / Lin covariates and respondent FE
- Section 2.5 (Extension 6e): Exact scalar CR2 small-sample correction
- Section 2.6 (Extension 6f): Survey weights (Hájek / WLS, linear-weighted sigma_tau^2)
- Section 3 (Task 7): First-order interactive carryover diagnostic
"""

from __future__ import annotations

import warnings as py_warnings
from typing import Any, Mapping, Sequence

import numpy as np
import pandas as pd

from .factorial import _estimate_ols_from_design, _solve_wls_bread, estimate_factorial
from .forced_choice import NoTieTarget, estimate_forced_choice
from .results import (
    CarryoverResult,
    CR2Result,
    FactorialResult,
    ForcedChoiceResult,
    MultiAttributeCarryoverResult,
    MultiAttributeRoundEffectsResult,
    RespondentFEResult,
    RoundEffectsResult,
    WeightedResult,
)
from .validation import (
    InferenceMode,
    build_reference_dummy_matrix_meta,
    check_balanced_rounds,
    check_dataframe_columns,
    check_unique_keys,
    coerce_binary_treatment,
    coerce_float64_finite,
    compute_ci,
    factorize_ids,
    resolve_inference_mode,
    safe_sqrt,
    sample_sd,
    studentize_one_sided,
    studentize_two_sided,
    validate_alpha,
    validate_inference_mode,
    validate_q,
    validate_respondent_constant_positive,
    validate_respondent_constant_prob,
)


# ---------------------------------------------------------------------------
# Internal helpers for multi-attribute / forced-choice RFE, RT, and carryover
# ---------------------------------------------------------------------------


def _extract_order_integers(
    series: pd.Series,
    col_name: str,
    *,
    require_integer: bool,
) -> np.ndarray:
    """Extract order values, optionally requiring finite integers."""
    if not require_integer:
        return series.to_numpy()
    try:
        arr = series.to_numpy(dtype=np.float64, copy=True)
    except (TypeError, ValueError) as exc:
        raise ValueError(
            f"Column {col_name!r} must contain ordered integers for this estimator."
        ) from exc
    if not np.all(np.isfinite(arr)) or not np.all(np.floor(arr) == arr):
        raise ValueError(f"Column {col_name!r} must contain finite integer indices.")
    return arr.astype(np.int64)


def _prepare_ordered_panel(
    df: pd.DataFrame,
    *,
    respondent: str,
    round_col: str,
    forced_choice: bool,
    task: str,
    profile: str,
    task_order: str | None,
    allow_unbalanced: bool,
    allow_incomplete_tasks: bool,
    require_integer_order: bool,
    min_periods: int,
) -> tuple[
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    int,
    int,
    int,
    int,
    list[str],
]:
    """Validate and factorize an ordered factorial (K=1) or forced-choice (K>=2) panel.

    Returns
    -------
    resp_codes : (n_S,) int64
    unit_codes : (n_S,) int64   # observation index for K=1, task index for K>=2
    unit_resp : (n_units,) int64
    unit_order_vals : (n_units,)  # raw order value per unit
    unit_order_pos : (n_units,) int64  # 0..J-1 index into sorted_orders
    sorted_orders : (J,)
    N : int
    J : int
    n_units : int
    K : int
    flags : list[str]
    """
    flags: list[str] = []
    n_S = len(df)
    resp_codes, _ = factorize_ids(df[respondent])
    N = int(resp_codes.max()) + 1

    if not forced_choice:
        order_col = task_order if task_order is not None else round_col
        check_unique_keys(df, (respondent, round_col))
        if task_order is not None and task_order != round_col:
            check_unique_keys(df, (respondent, task_order))
        order_vals = _extract_order_integers(
            df[order_col], order_col, require_integer=require_integer_order
        )
        unit_codes = np.arange(n_S, dtype=np.int64)
        n_units = n_S
        unit_resp = resp_codes.copy()
        unit_order_vals = order_vals
        K = 1
    else:
        order_col = task_order if task_order is not None else task
        check_unique_keys(df, (respondent, task, profile))
        task_keys = pd.MultiIndex.from_arrays([df[respondent].to_numpy(), df[task].to_numpy()])
        task_codes, _ = pd.factorize(task_keys, sort=False)
        task_codes = task_codes.astype(np.int64, copy=False)
        n_units = int(task_codes.max()) + 1

        profiles_per_task = np.bincount(task_codes, minlength=n_units)
        K_min = int(profiles_per_task.min())
        K_max = int(profiles_per_task.max())
        if not allow_incomplete_tasks:
            if K_min != K_max or K_min < 2:
                raise ValueError(
                    f"Forced-choice mode requires constant K >= 2 profiles per (respondent, task); "
                    f"observed counts range from {K_min} to {K_max}."
                )
            K = K_min
        else:
            if K_max < 2:
                raise ValueError(
                    f"Forced-choice mode requires K >= 2 profiles per task; observed max = {K_max}."
                )
            K = K_max
            if K_min != K_max:
                flags.append("incomplete_tasks_present")

        order_vals = _extract_order_integers(
            df[order_col], order_col, require_integer=require_integer_order
        )
        first_task_row = np.empty(n_units, dtype=np.int64)
        first_task_row[task_codes] = np.arange(n_S, dtype=np.int64)
        unit_order_vals = order_vals[first_task_row]
        if not np.all(order_vals == unit_order_vals[task_codes]):
            raise ValueError(
                f"Order column {order_col!r} must be constant across profiles within each (respondent, task)."
            )
        unit_resp = resp_codes[first_task_row]
        # Verify each (respondent, order_val) appears at most once across tasks
        resp_ord_idx = pd.MultiIndex.from_arrays([unit_resp, unit_order_vals])
        if resp_ord_idx.has_duplicates:
            raise ValueError(
                f"Duplicate ({respondent!r}, {order_col!r}) task-order pairs detected."
            )
        unit_codes = task_codes

    try:
        sorted_orders = np.sort(pd.unique(unit_order_vals))
    except TypeError as exc:
        raise ValueError(
            f"Order column {order_col!r} must contain mutually orderable values."
        ) from exc

    J = int(len(sorted_orders))
    if J < min_periods:
        raise ValueError(
            f"Estimator requires at least {min_periods} distinct ordered periods, got J = {J}."
        )

    if require_integer_order and not allow_unbalanced:
        diffs = np.diff(sorted_orders)
        if not np.all(diffs == 1):
            raise ValueError(
                f"Ordered rounds/tasks must be consecutive integers (step 1), got {sorted_orders.tolist()}."
            )

    order_to_pos = {val: idx for idx, val in enumerate(sorted_orders.tolist())}
    unit_order_pos = np.fromiter(
        (order_to_pos[v] for v in unit_order_vals.tolist()),
        dtype=np.int64,
        count=n_units,
    )

    units_per_resp = np.bincount(unit_resp, minlength=N)
    if not allow_unbalanced:
        if n_units != N * J or not np.all(units_per_resp == J):
            raise ValueError(
                f"Estimator requires a balanced panel across all {J} ordered periods "
                f"(pass allow_unbalanced=True to analyze an unbalanced panel); "
                f"got {n_units} units across N = {N} respondents."
            )

    return (
        resp_codes,
        unit_codes,
        unit_resp,
        unit_order_vals,
        unit_order_pos,
        sorted_orders,
        N,
        J,
        n_units,
        K,
        flags,
    )


def _estimate_multi_round_fe(
    df: pd.DataFrame,
    *,
    respondent: str,
    round_col: str,
    treatment: str | None,
    attributes: Sequence[str] | None,
    reference_levels: Mapping[str, Any] | None,
    pre_encoded: bool,
    outcome: str,
    forced_choice: bool,
    task: str,
    profile: str,
    task_order: str | None,
    weight: str | None,
    inclusion_prob: str | None,
    profile_ipw: str | None,
    q: float | None,
    alpha: float,
    inference: InferenceMode,
    allow_unbalanced: bool,
    allow_incomplete_tasks: bool,
) -> MultiAttributeRoundEffectsResult:
    """Multi-attribute and/or forced-choice additive round/task fixed-effects estimator."""
    if inclusion_prob is not None and q is not None:
        raise ValueError("Specify at most one of 'inclusion_prob' or scalar 'q'.")
    qf = 0.0 if q is None else validate_q(q)
    af = validate_alpha(alpha)
    inf_mode = validate_inference_mode(inference)

    order_col = (
        (task_order if task_order is not None else task)
        if forced_choice
        else (task_order if task_order is not None else round_col)
    )
    req: list[str] = [respondent, outcome, order_col]
    if forced_choice:
        req.extend([task, profile])
    else:
        req.append(round_col)
    if attributes is not None:
        req.extend(attributes)
    else:
        assert treatment is not None
        req.append(treatment)
    if weight is not None:
        req.append(weight)
    if inclusion_prob is not None:
        req.append(inclusion_prob)
    if profile_ipw is not None:
        req.append(profile_ipw)
    check_dataframe_columns(df, req)

    _, _, _, _, _, _, N, J, n_units, K, panel_flags = _prepare_ordered_panel(
        df,
        respondent=respondent,
        round_col=round_col,
        forced_choice=forced_choice,
        task=task,
        profile=profile,
        task_order=task_order,
        allow_unbalanced=allow_unbalanced,
        allow_incomplete_tasks=allow_incomplete_tasks,
        require_integer_order=False,
        min_periods=2,
    )

    if attributes is None:
        assert treatment is not None
        coerce_binary_treatment(df[treatment], treatment)
        attr_arg: Sequence[str] = (treatment,)
        pre_enc_arg = True
        ref_arg = None
    else:
        attr_arg = attributes
        pre_enc_arg = pre_encoded
        ref_arg = reference_levels

    if not forced_choice:
        res = estimate_factorial(
            df,
            attributes=attr_arg,
            respondent=respondent,
            round=round_col,
            outcome=outcome,
            reference_levels=ref_arg,
            pre_encoded=pre_enc_arg,
            profile_ipw=profile_ipw,
            weight=weight,
            inclusion_prob=inclusion_prob,
            covariates=(order_col,),
            lin=False,
            categorical_covariates=(order_col,),
            q=q,
            alpha=af,
            inference=inf_mode,
        )
        n_attr = len(res.attribute_terms)
        sub_table = res.table.iloc[:n_attr].copy()
        beta_attr = res.beta_hat[1 : 1 + n_attr].copy()
        attr_refs = {k: v for k, v in res.reference_levels.items() if k in set(attr_arg)}
        all_flags = tuple(dict.fromkeys([*panel_flags, *res.warnings]))
        return MultiAttributeRoundEffectsResult(
            method="rfe",
            forced_choice=False,
            N=res.N,
            J=J,
            n_S=res.n_S,
            n_T=None,
            K=1,
            q=qf,
            alpha=af,
            inference=res.inference,
            respondent_weighted=res.respondent_weighted,
            coef_names=res.attribute_terms,
            reference_levels=attr_refs,
            beta_hat=beta_attr,
            round_beta_hats=None,
            table=sub_table,
            warnings=all_flags,
        )

    fc_res = estimate_forced_choice(
        df,
        respondent=respondent,
        task=task,
        profile=profile,
        attributes=attr_arg if attributes is not None else None,
        treatment=treatment if attributes is None else None,
        outcome=outcome,
        reference_levels=ref_arg,
        pre_encoded=pre_enc_arg,
        profile_ipw=profile_ipw,
        weight=weight,
        inclusion_prob=inclusion_prob,
        covariates=(order_col,),
        lin=False,
        categorical_covariates=(order_col,),
        allow_incomplete_tasks=allow_incomplete_tasks,
        q=q,
        alpha=af,
        inference=inf_mode,
    )
    n_attr = len(fc_res.attribute_terms)
    sub_table = fc_res.table.iloc[:n_attr].copy()
    beta_attr = fc_res.beta_hat[1 : 1 + n_attr].copy()
    attr_refs = {k: v for k, v in fc_res.reference_levels.items() if k in set(attr_arg)}
    all_flags = tuple(dict.fromkeys([*panel_flags, *fc_res.warnings]))
    return MultiAttributeRoundEffectsResult(
        method="rfe",
        forced_choice=True,
        N=fc_res.N,
        J=J,
        n_S=fc_res.n_S,
        n_T=fc_res.n_T,
        K=fc_res.K,
        q=qf,
        alpha=af,
        inference=fc_res.inference,
        respondent_weighted=fc_res.respondent_weighted,
        coef_names=fc_res.attribute_terms,
        reference_levels=attr_refs,
        beta_hat=beta_attr,
        round_beta_hats=None,
        table=sub_table,
        warnings=all_flags,
    )


def _estimate_multi_round_by_treatment(
    df: pd.DataFrame,
    *,
    respondent: str,
    round_col: str,
    treatment: str | None,
    attributes: Sequence[str] | None,
    reference_levels: Mapping[str, Any] | None,
    pre_encoded: bool,
    outcome: str,
    forced_choice: bool,
    task: str,
    profile: str,
    task_order: str | None,
    weight: str | None,
    inclusion_prob: str | None,
    profile_ipw: str | None,
    q: float | None,
    alpha: float,
    inference: InferenceMode,
    allow_unbalanced: bool,
    allow_incomplete_tasks: bool,
) -> MultiAttributeRoundEffectsResult:
    """Multi-attribute and/or forced-choice round-by-treatment (RT) estimator."""
    if inclusion_prob is not None and q is not None:
        raise ValueError("Specify at most one of 'inclusion_prob' or scalar 'q'.")
    qf = 0.0 if q is None else validate_q(q)
    af = validate_alpha(alpha)
    inf_mode = validate_inference_mode(inference)

    order_col = (
        (task_order if task_order is not None else task)
        if forced_choice
        else (task_order if task_order is not None else round_col)
    )
    req: list[str] = [respondent, outcome, order_col]
    if forced_choice:
        req.extend([task, profile])
    else:
        req.append(round_col)
    if attributes is not None:
        req.extend(attributes)
    else:
        assert treatment is not None
        req.append(treatment)
    if weight is not None:
        req.append(weight)
    if inclusion_prob is not None:
        req.append(inclusion_prob)
    if profile_ipw is not None:
        req.append(profile_ipw)
    check_dataframe_columns(df, req)

    (
        resp_codes,
        unit_codes,
        unit_resp,
        _,
        unit_order_pos,
        sorted_orders,
        N,
        J,
        n_units,
        K,
        flags,
    ) = _prepare_ordered_panel(
        df,
        respondent=respondent,
        round_col=round_col,
        forced_choice=forced_choice,
        task=task,
        profile=profile,
        task_order=task_order,
        allow_unbalanced=allow_unbalanced,
        allow_incomplete_tasks=allow_incomplete_tasks,
        require_integer_order=True,
        min_periods=2,
    )

    n_S = len(df)
    Y = coerce_float64_finite(df[outcome], outcome)

    if attributes is None:
        assert treatment is not None
        D = coerce_binary_treatment(df[treatment], treatment)
        W = np.column_stack([np.ones(n_S, dtype=np.float64), D])
        coef_names = [treatment]
        resolved_refs: dict[str, Any] = {}
    else:
        W, coef_names, resolved_refs, _, _ = build_reference_dummy_matrix_meta(
            df,
            attributes=attributes,
            reference_levels=dict(reference_levels) if reference_levels is not None else None,
            pre_encoded=pre_encoded,
        )

    p_dim = W.shape[1]
    K_X = p_dim - 1

    has_resp_weights = weight is not None
    w_resp_vec = np.ones(N, dtype=np.float64)
    if weight is not None:
        _, w_resp_vec = validate_respondent_constant_positive(df[weight], resp_codes, N, weight)
    w_resp_obs = w_resp_vec[resp_codes]

    w_ipw_vec = np.ones(n_S, dtype=np.float64)
    if profile_ipw is not None:
        w_ipw_vec = coerce_float64_finite(df[profile_ipw], profile_ipw)
        if np.any(w_ipw_vec <= 0.0):
            raise ValueError(f"profile_ipw column {profile_ipw!r} must be strictly positive.")
    w_tot = w_resp_obs * w_ipw_vec

    pi_resp: np.ndarray | None = None
    if inclusion_prob is not None:
        _, pi_resp = validate_respondent_constant_prob(
            df[inclusion_prob], resp_codes, N, inclusion_prob
        )
    pi_vec = np.full(N, qf, dtype=np.float64) if pi_resp is None else pi_resp

    resolved_inf = resolve_inference_mode(inf_mode, N)
    use_t = resolved_inf == "t"
    nan = float("nan")

    obs_order_pos = unit_order_pos[unit_codes]
    T_i = np.bincount(unit_resp, minlength=N).astype(np.int64)
    P_units = int(np.sum(T_i * (T_i - 1)))

    # Fit separate WLS/OLS within each ordered round/task r = 0..J-1
    round_betas = np.empty((J, p_dim), dtype=np.float64)
    round_beta_hats: dict[Any, np.ndarray] = {}
    u_tilde_raw = np.zeros((n_S, p_dim), dtype=np.float64)
    v_hc2_diag = np.zeros(p_dim, dtype=np.float64)
    v_task_diag = np.zeros(p_dim, dtype=np.float64)
    v_cr0_task_diag = np.zeros(p_dim, dtype=np.float64)
    leverage_valid = True
    task_df_valid = True

    for r_idx in range(J):
        mask_r = obs_order_pos == r_idx
        W_r = W[mask_r]
        Y_r = Y[mask_r]
        w_tot_r = w_tot[mask_r]
        w_ipw_r = w_ipw_vec[mask_r]
        w_resp_r = w_resp_obs[mask_r]

        H_r, ok = _solve_wls_bread(W_r, w_tot_r)
        if not ok or H_r is None:
            flags.append("singular_round_design")
            table = _build_nan_multi_round_table(coef_names, forced_choice=forced_choice)
            return MultiAttributeRoundEffectsResult(
                method="rt",
                forced_choice=forced_choice,
                N=N,
                J=J,
                n_S=n_S,
                n_T=n_units if forced_choice else None,
                K=K,
                q=qf,
                alpha=af,
                inference=resolved_inf,
                respondent_weighted=has_resp_weights,
                coef_names=tuple(coef_names),
                reference_levels=resolved_refs,
                beta_hat=np.full(K_X, nan, dtype=np.float64),
                round_beta_hats=None,
                table=table,
                warnings=tuple(flags),
            )

        beta_r = H_r @ (W_r.T @ (w_tot_r * Y_r))
        round_betas[r_idx] = beta_r
        r_label = int(sorted_orders[r_idx])
        round_beta_hats[r_label] = beta_r[1:].copy()

        e_r = Y_r - W_r @ beta_r
        u_raw_r = (w_ipw_r * e_r)[:, None] * W_r
        u_tr_r = (u_raw_r @ H_r) / float(J)
        u_tilde_raw[mask_r] = u_tr_r

        if not forced_choice:
            h_r = w_tot_r * np.sum((W_r @ H_r) * W_r, axis=1)
            if not np.all(h_r < 1.0 - 1e-12):
                leverage_valid = False
            else:
                u_tw_r = w_resp_r[:, None] * u_tr_r
                v_hc2_diag += np.sum((u_tw_r * u_tw_r) / (1.0 - h_r)[:, None], axis=0)
        else:
            # Aggregate to tasks within round r
            units_r = unit_codes[mask_r]
            uniq_units_r, inv_r = np.unique(units_r, return_inverse=True)
            N_r = int(len(uniq_units_r))
            U_task_raw_r = np.zeros((N_r, p_dim), dtype=np.float64)
            np.add.at(U_task_raw_r, inv_r, u_tr_r)
            w_task_r = w_resp_vec[unit_resp[uniq_units_r]]
            U_task_w_r = w_task_r[:, None] * U_task_raw_r
            sq_sum_r = np.sum(U_task_w_r * U_task_w_r, axis=0)
            v_cr0_task_diag += sq_sum_r
            if N_r < 2:
                task_df_valid = False
            else:
                v_task_diag += (float(N_r) / float(N_r - 1)) * sq_sum_r

    if not forced_choice and not leverage_valid:
        flags.append("leverage_one")
    if forced_choice and not task_df_valid:
        flags.append("insufficient_round_tasks")

    beta_rt_full = np.mean(round_betas, axis=0)
    beta_rt = beta_rt_full[1:].copy()

    # Aggregate raw scores to unit level (observation for K=1, task for K>=2)
    if not forced_choice:
        U_unit_raw = u_tilde_raw
    else:
        U_unit_raw = np.zeros((n_units, p_dim), dtype=np.float64)
        np.add.at(U_unit_raw, unit_codes, u_tilde_raw)

    # Respondent-level totals and cross-round / cross-task off-diagonal sums
    U_resp_raw = np.zeros((N, p_dim), dtype=np.float64)
    np.add.at(U_resp_raw, unit_resp, U_unit_raw)
    sum_Uunit_raw2 = np.zeros((N, p_dim), dtype=np.float64)
    np.add.at(sum_Uunit_raw2, unit_resp, U_unit_raw * U_unit_raw)

    c_raw_i = U_resp_raw * U_resp_raw - sum_Uunit_raw2
    c_raw_i[T_i <= 1, :] = 0.0
    c_w_i = (w_resp_vec * w_resp_vec)[:, None] * c_raw_i

    V_hc0_diag = np.sum((w_resp_vec[unit_resp, None] * U_unit_raw) ** 2, axis=0)
    V_cr0_diag = np.sum((w_resp_vec[:, None] * U_resp_raw) ** 2, axis=0)

    W_tot_units = float(np.sum(w_resp_vec * T_i.astype(np.float64)))
    P_units_w = float(np.sum(w_resp_vec * (T_i * (T_i - 1)).astype(np.float64)))
    can_est_het = (N >= 2) and (P_units > 0) and (P_units_w > 0.0)
    if not can_est_het:
        if N < 2:
            flags.append("insufficient_respondents")
        if P_units <= 0:
            flags.append("no_repeated_tasks" if forced_choice else "no_repeated_rounds")
        scale_het = nan
    else:
        scale_het = (W_tot_units * W_tot_units) / P_units_w

    multi = T_i >= 2
    denom_t = (T_i[multi] - 1.0) if np.any(multi) else None
    base_valid = task_df_valid if forced_choice else leverage_valid

    rows: list[dict[str, Any]] = []
    for idx_k, name in enumerate(coef_names):
        col = idx_k + 1
        est = float(beta_rt[idx_k])
        v_base_k = float(v_task_diag[col] if forced_choice else v_hc2_diag[col]) if base_valid else nan
        v_cr0_k = float(V_cr0_diag[col])
        c_w_vec = c_w_i[:, col]
        c_k = float(np.sum(c_w_vec))

        if P_units > 0 and denom_t is not None:
            c_sharp_k = float(np.sum(c_w_vec[multi] / denom_t))
            c_sharp_pi_k = float(np.sum(pi_vec[multi] * c_w_vec[multi] / denom_t))
        else:
            c_sharp_k = 0.0
            c_sharp_pi_k = 0.0

        if base_valid:
            if pi_resp is None:
                v_q_k = float(v_base_k + (1.0 - qf) * c_k)
                v_sharp_k = float(v_q_k - qf * max(c_sharp_k, 0.0))
                v_lin_k = float(v_q_k - qf * c_sharp_k)
            else:
                v_q_k = float(v_base_k + np.sum((1.0 - pi_vec) * c_w_vec))
                v_sharp_k = float(v_q_k - max(c_sharp_pi_k, 0.0))
                v_lin_k = float(v_q_k - c_sharp_pi_k)
        else:
            v_q_k = nan
            v_sharp_k = nan
            v_lin_k = nan

        se_base_k = safe_sqrt(v_base_k)
        se_cr0_k = safe_sqrt(v_cr0_k)
        se_q_k = safe_sqrt(v_q_k)
        se_sharp_k = safe_sqrt(v_sharp_k)
        se_lin_k = safe_sqrt(v_lin_k)

        ci_q_norm, ci_q_t = compute_ci(est, se_q_k, af, N)
        ci_sh_norm, ci_sh_t = compute_ci(est, se_sharp_k, af, N)
        ci_q_k = ci_q_t if use_t else ci_q_norm
        ci_sh_k = ci_sh_t if use_t else ci_sh_norm

        if can_est_het:
            z_vec = w_resp_vec * c_raw_i[:, col]
            sig2_k = float(scale_het * np.sum(z_vec))
            is_neg_k = bool(sig2_k < 0.0)
            sig_k = float(np.sqrt(max(sig2_k, 0.0)))
            z_bar_k = float(np.mean(z_vec))
            s_z_k = sample_sd(z_vec)
            se_sig2_k = float(scale_het * np.sqrt(N) * s_z_k)
            t_k, p_norm_k, p_t_k = studentize_one_sided(
                numerator=float(np.sqrt(N) * z_bar_k),
                se=s_z_k,
                n_respondents=N,
                flags=flags,
                zero_se_flag=f"zero_se:{name}",
            )
            p_primary_k = p_t_k if use_t else p_norm_k
        else:
            sig2_k = nan
            is_neg_k = False
            sig_k = nan
            se_sig2_k = nan
            t_k = nan
            p_norm_k = nan
            p_t_k = nan
            p_primary_k = nan

        if not forced_choice:
            rows.append(
                {
                    "term": name,
                    "estimate": est,
                    "V_hc0": float(V_hc0_diag[col]),
                    "V_hc2": v_base_k,
                    "V_cr0": v_cr0_k,
                    "C": c_k,
                    "C_sharp": c_sharp_k,
                    "V_q": v_q_k,
                    "V_sharp_q": v_sharp_k,
                    "V_lin_q": v_lin_k,
                    "se_hc2": se_base_k,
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
                    "se_sigma_tau_sq_naive": se_sig2_k,
                    "T": t_k,
                    "p_value": p_primary_k,
                    "p_value_norm": p_norm_k,
                    "p_value_t": p_t_k,
                }
            )
        else:
            rows.append(
                {
                    "term": name,
                    "estimate": est,
                    "V_cr0_task": float(v_cr0_task_diag[col]),
                    "V_task": v_base_k,
                    "V_cr0_resp": v_cr0_k,
                    "C_cross": c_k,
                    "C_cross_sharp": c_sharp_k,
                    "V_fc_q": v_q_k,
                    "V_fc_sharp_q": v_sharp_k,
                    "V_fc_lin_q": v_lin_k,
                    "se_task": se_base_k,
                    "se_cr0_resp": se_cr0_k,
                    "se_fc_q": se_q_k,
                    "se_fc_sharp_q": se_sharp_k,
                    "ci_fc_q_low": ci_q_k[0],
                    "ci_fc_q_high": ci_q_k[1],
                    "ci_fc_sharp_q_low": ci_sh_k[0],
                    "ci_fc_sharp_q_high": ci_sh_k[1],
                    "sigma_tau_task_sq_hat": sig2_k,
                    "sigma_tau_task_hat": sig_k,
                    "is_negative": is_neg_k,
                    "se_sigma_tau_task_sq_naive": se_sig2_k,
                    "T_cross": t_k,
                    "p_value_cross": p_primary_k,
                    "p_value_cross_norm": p_norm_k,
                    "p_value_cross_t": p_t_k,
                }
            )

    table = pd.DataFrame(rows).set_index("term")
    return MultiAttributeRoundEffectsResult(
        method="rt",
        forced_choice=forced_choice,
        N=N,
        J=J,
        n_S=n_S,
        n_T=n_units if forced_choice else None,
        K=K,
        q=qf,
        alpha=af,
        inference=resolved_inf,
        respondent_weighted=has_resp_weights,
        coef_names=tuple(coef_names),
        reference_levels=resolved_refs,
        beta_hat=beta_rt,
        round_beta_hats=round_beta_hats,
        table=table,
        warnings=tuple(flags),
    )


def _build_nan_multi_round_table(coef_names: Sequence[str], *, forced_choice: bool) -> pd.DataFrame:
    nan = float("nan")
    rows = []
    for name in coef_names:
        if not forced_choice:
            rows.append(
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
            )
        else:
            rows.append(
                {
                    "term": name,
                    "estimate": nan,
                    "V_cr0_task": nan,
                    "V_task": nan,
                    "V_cr0_resp": nan,
                    "C_cross": nan,
                    "C_cross_sharp": nan,
                    "V_fc_q": nan,
                    "V_fc_sharp_q": nan,
                    "V_fc_lin_q": nan,
                    "se_task": nan,
                    "se_cr0_resp": nan,
                    "se_fc_q": nan,
                    "se_fc_sharp_q": nan,
                    "ci_fc_q_low": nan,
                    "ci_fc_q_high": nan,
                    "ci_fc_sharp_q_low": nan,
                    "ci_fc_sharp_q_high": nan,
                    "sigma_tau_task_sq_hat": nan,
                    "sigma_tau_task_hat": nan,
                    "is_negative": False,
                    "se_sigma_tau_task_sq_naive": nan,
                    "T_cross": nan,
                    "p_value_cross": nan,
                    "p_value_cross_norm": nan,
                    "p_value_cross_t": nan,
                }
            )
    return pd.DataFrame(rows).set_index("term")


def _diagnose_multi_carryover(
    df: pd.DataFrame,
    *,
    respondent: str,
    round_col: str,
    treatment: str | None,
    attributes: Sequence[str] | None,
    reference_levels: Mapping[str, Any] | None,
    pre_encoded: bool,
    outcome: str,
    forced_choice: bool,
    task: str,
    profile: str,
    task_order: str | None,
    weight: str | None,
    profile_ipw: str | None,
    drop_round1: bool,
    alpha: float,
    inference: InferenceMode,
    allow_unbalanced: bool,
    allow_incomplete_tasks: bool,
) -> MultiAttributeCarryoverResult:
    """Multi-attribute and/or forced-choice lag-1 carryover diagnostic (S3a)."""
    af = validate_alpha(alpha)
    inf_mode = validate_inference_mode(inference)

    order_col = (
        (task_order if task_order is not None else task)
        if forced_choice
        else (task_order if task_order is not None else round_col)
    )
    req: list[str] = [respondent, outcome, order_col]
    if forced_choice:
        req.extend([task, profile])
    else:
        req.append(round_col)
    if attributes is not None:
        req.extend(attributes)
    else:
        assert treatment is not None
        req.append(treatment)
    if weight is not None:
        req.append(weight)
    if profile_ipw is not None:
        req.append(profile_ipw)
    check_dataframe_columns(df, req)

    min_J = 4 if drop_round1 else 3
    (
        _,
        unit_codes_full,
        _,
        unit_order_vals_full,
        _,
        sorted_orders_full,
        _,
        J_total,
        _,
        _,
        panel_flags,
    ) = _prepare_ordered_panel(
        df,
        respondent=respondent,
        round_col=round_col,
        forced_choice=forced_choice,
        task=task,
        profile=profile,
        task_order=task_order,
        allow_unbalanced=allow_unbalanced,
        allow_incomplete_tasks=allow_incomplete_tasks,
        require_integer_order=True,
        min_periods=min_J,
    )

    # Subset to post-round-1 observations if drop_round1=True
    min_order_val = sorted_orders_full[0]
    obs_order_vals = unit_order_vals_full[unit_codes_full]
    if drop_round1:
        keep_mask = obs_order_vals > min_order_val
        df_sub = df.loc[keep_mask].reset_index(drop=True)
    else:
        df_sub = df.reset_index(drop=True)

    (
        resp_codes,
        unit_codes,
        unit_resp,
        unit_order_vals,
        _,
        sorted_orders_sub,
        N,
        J_used,
        n_units,
        _,
        sub_flags,
    ) = _prepare_ordered_panel(
        df_sub,
        respondent=respondent,
        round_col=round_col,
        forced_choice=forced_choice,
        task=task,
        profile=profile,
        task_order=task_order,
        allow_unbalanced=allow_unbalanced,
        allow_incomplete_tasks=allow_incomplete_tasks,
        require_integer_order=True,
        min_periods=3,
    )

    flags: list[str] = list(dict.fromkeys([*panel_flags, *sub_flags]))
    resolved_inf = resolve_inference_mode(inf_mode, N)
    use_t = resolved_inf == "t"
    nan = float("nan")

    n_sub = len(df_sub)
    Y = coerce_float64_finite(df_sub[outcome], outcome)
    if attributes is None:
        assert treatment is not None
        D = coerce_binary_treatment(df_sub[treatment], treatment)
        W = np.column_stack([np.ones(n_sub, dtype=np.float64), D])
        coef_names = [treatment]
        resolved_refs: dict[str, Any] = {}
    else:
        W, coef_names, resolved_refs, _, _ = build_reference_dummy_matrix_meta(
            df_sub,
            attributes=attributes,
            reference_levels=dict(reference_levels) if reference_levels is not None else None,
            pre_encoded=pre_encoded,
        )

    p_dim = W.shape[1]
    K_X = p_dim - 1

    has_resp_weights = weight is not None
    w_resp_vec = np.ones(N, dtype=np.float64)
    if weight is not None:
        _, w_resp_vec = validate_respondent_constant_positive(
            df_sub[weight], resp_codes, N, weight
        )
    w_resp_obs = w_resp_vec[resp_codes]

    w_ipw_vec = np.ones(n_sub, dtype=np.float64)
    if profile_ipw is not None:
        w_ipw_vec = coerce_float64_finite(df_sub[profile_ipw], profile_ipw)
        if np.any(w_ipw_vec <= 0.0):
            raise ValueError(f"profile_ipw column {profile_ipw!r} must be strictly positive.")
    w_tot = w_resp_obs * w_ipw_vec

    # Sort unique units lexicographically by (unit_resp, unit_order_vals)
    sort_idx = np.lexsort((unit_order_vals, unit_resp))
    sorted_resp = unit_resp[sort_idx]
    sorted_ord = unit_order_vals[sort_idx]
    T_i = np.bincount(sorted_resp, minlength=N).astype(np.int64)

    is_adj = (sorted_resp[:-1] == sorted_resp[1:]) & ((sorted_ord[1:] - sorted_ord[:-1]) == 1)
    P_adj_i = 2 * np.bincount(sorted_resp[:-1][is_adj], minlength=N).astype(np.int64)
    P_nonadj_i = T_i * (T_i - 1) - P_adj_i
    P_adj_total = int(np.sum(P_adj_i))
    P_nonadj_total = int(np.sum(P_nonadj_i))

    def _nan_carry_table() -> pd.DataFrame:
        return pd.DataFrame(
            [
                {
                    "term": name,
                    "sigma_tau_sq_adj": nan,
                    "sigma_tau_sq_nonadj": nan,
                    "sigma_tau_nonadj": nan,
                    "delta_lag_mean": nan,
                    "delta_lag_sd": nan,
                    "T_carry": nan,
                    "p_value_carry": nan,
                    "p_value_carry_norm": nan,
                    "p_value_carry_t": nan,
                    "reject_no_carryover": False,
                }
                for name in coef_names
            ]
        ).set_index("term")

    H, ok = _solve_wls_bread(W, w_tot)
    if not ok or H is None or N < 2 or P_adj_total <= 0 or P_nonadj_total <= 0:
        if not ok or H is None:
            flags.append("singular_design")
        if N < 2:
            flags.append("insufficient_respondents")
        if P_adj_total <= 0 or P_nonadj_total <= 0:
            flags.append("insufficient_lag_pairs")
        return MultiAttributeCarryoverResult(
            forced_choice=forced_choice,
            N=N,
            J_total=J_total,
            J_used=J_used,
            drop_round1=drop_round1,
            P_adj_total=P_adj_total,
            P_nonadj_total=P_nonadj_total,
            alpha=af,
            inference=resolved_inf,
            respondent_weighted=has_resp_weights,
            coef_names=tuple(coef_names),
            reference_levels=resolved_refs,
            table=_nan_carry_table(),
            warnings=tuple(flags),
        )

    beta_hat = H @ (W.T @ (w_tot * Y))
    e_hat = Y - W @ beta_hat
    u_raw = (w_ipw_vec * e_hat)[:, None] * W
    u_tilde_raw = u_raw @ H  # (n_sub, p_dim)

    if not forced_choice:
        U_unit_raw = u_tilde_raw[:, 1:]  # (n_units, K_X)
    else:
        U_unit_raw = np.zeros((n_units, K_X), dtype=np.float64)
        np.add.at(U_unit_raw, unit_codes, u_tilde_raw[:, 1:])

    U_sorted = U_unit_raw[sort_idx]  # (n_units, K_X)

    U_sum_i = np.zeros((N, K_X), dtype=np.float64)
    np.add.at(U_sum_i, sorted_resp, U_sorted)
    U_sq_sum_i = np.zeros((N, K_X), dtype=np.float64)
    np.add.at(U_sq_sum_i, sorted_resp, U_sorted * U_sorted)
    c_total_i = U_sum_i * U_sum_i - U_sq_sum_i
    c_total_i[T_i <= 1, :] = 0.0

    c_adj_i = np.zeros((N, K_X), dtype=np.float64)
    if np.any(is_adj):
        np.add.at(
            c_adj_i,
            sorted_resp[:-1][is_adj],
            2.0 * U_sorted[:-1][is_adj] * U_sorted[1:][is_adj],
        )
    c_nonadj_i = c_total_i - c_adj_i

    W_tot_sub = float(np.sum(w_resp_vec * T_i.astype(np.float64)))
    W_tot_sub_sq = W_tot_sub * W_tot_sub
    P_adj_w = float(np.sum(w_resp_vec * P_adj_i.astype(np.float64)))
    P_nonadj_w = float(np.sum(w_resp_vec * P_nonadj_i.astype(np.float64)))

    rows: list[dict[str, Any]] = []
    for k_idx, name in enumerate(coef_names):
        sig2_adj = float((W_tot_sub_sq / P_adj_w) * np.sum(w_resp_vec * c_adj_i[:, k_idx]))
        sig2_nonadj = float((W_tot_sub_sq / P_nonadj_w) * np.sum(w_resp_vec * c_nonadj_i[:, k_idx]))
        sig_nonadj = float(np.sqrt(max(sig2_nonadj, 0.0)))
        delta_mean = float(sig2_adj - sig2_nonadj)

        # Ratio-linearized respondent influence (reduces identically to delta_i - delta_mean
        # when balanced and unweighted, and remains exact under survey weights / unbalanced panels)
        psi_delta = N * w_resp_vec * (
            (W_tot_sub_sq * c_adj_i[:, k_idx] - P_adj_i.astype(np.float64) * sig2_adj) / P_adj_w
            - (W_tot_sub_sq * c_nonadj_i[:, k_idx] - P_nonadj_i.astype(np.float64) * sig2_nonadj) / P_nonadj_w
        )
        delta_sd = float(np.sqrt(np.sum(psi_delta * psi_delta) / float(N - 1)))

        t_c, p_norm, p_t = studentize_two_sided(
            numerator=float(np.sqrt(N) * delta_mean),
            se=delta_sd,
            n_respondents=N,
            flags=flags,
            zero_se_flag=f"zero_se:{name}",
        )
        p_primary = p_t if use_t else p_norm
        reject = bool(np.isfinite(p_primary) and p_primary < af)
        rows.append(
            {
                "term": name,
                "sigma_tau_sq_adj": sig2_adj,
                "sigma_tau_sq_nonadj": sig2_nonadj,
                "sigma_tau_nonadj": sig_nonadj,
                "delta_lag_mean": delta_mean,
                "delta_lag_sd": delta_sd,
                "T_carry": t_c,
                "p_value_carry": p_primary,
                "p_value_carry_norm": p_norm,
                "p_value_carry_t": p_t,
                "reject_no_carryover": reject,
            }
        )

    return MultiAttributeCarryoverResult(
        forced_choice=forced_choice,
        N=N,
        J_total=J_total,
        J_used=J_used,
        drop_round1=drop_round1,
        P_adj_total=P_adj_total,
        P_nonadj_total=P_nonadj_total,
        alpha=af,
        inference=resolved_inf,
        respondent_weighted=has_resp_weights,
        coef_names=tuple(coef_names),
        reference_levels=resolved_refs,
        table=pd.DataFrame(rows).set_index("term"),
        warnings=tuple(flags),
    )


# ---------------------------------------------------------------------------
# Section 2.3 (Extension 6c): Round and Order Effects
# ---------------------------------------------------------------------------


def estimate_round_fe(
    df: pd.DataFrame,
    *,
    respondent: str = "respondent",
    round: str = "round",
    treatment: str = "treatment",
    outcome: str = "outcome",
    q: float | None = None,
    alpha: float = 0.05,
    inference: InferenceMode = "normal",
    attributes: Sequence[str] | None = None,
    reference_levels: Mapping[str, Any] | None = None,
    pre_encoded: bool = False,
    forced_choice: bool = False,
    task: str = "task",
    profile: str = "profile",
    task_order: str | None = None,
    weight: str | None = None,
    inclusion_prob: str | None = None,
    profile_ipw: str | None = None,
    allow_unbalanced: bool = False,
    allow_incomplete_tasks: bool = False,
) -> RoundEffectsResult | MultiAttributeRoundEffectsResult:
    """Additive round fixed-effects (RFE) estimator for balanced or multi-attribute designs.

    Implements Section 2.3(1) of ``theory/spec.md`` for scalar two-arm balanced
    designs (returning :class:`RoundEffectsResult`) and extends cleanly to
    multi-attribute factorial, forced-choice (``forced_choice=True``), weighted,
    and unbalanced panels (returning :class:`MultiAttributeRoundEffectsResult`).
    """
    use_multi = (
        (attributes is not None)
        or forced_choice
        or (weight is not None)
        or (inclusion_prob is not None)
        or (profile_ipw is not None)
        or (task_order is not None)
        or allow_unbalanced
    )
    if use_multi:
        return _estimate_multi_round_fe(
            df,
            respondent=respondent,
            round_col=round,
            treatment=treatment if attributes is None else None,
            attributes=attributes,
            reference_levels=reference_levels,
            pre_encoded=pre_encoded,
            outcome=outcome,
            forced_choice=forced_choice,
            task=task,
            profile=profile,
            task_order=task_order,
            weight=weight,
            inclusion_prob=inclusion_prob,
            profile_ipw=profile_ipw,
            q=q,
            alpha=alpha,
            inference=inference,
            allow_unbalanced=allow_unbalanced,
            allow_incomplete_tasks=allow_incomplete_tasks,
        )

    qf = 0.0 if q is None else validate_q(q)
    af = validate_alpha(alpha)
    inf_mode = validate_inference_mode(inference)
    check_dataframe_columns(df, (respondent, round, treatment, outcome))
    check_unique_keys(df, (respondent, round))

    resp_codes, round_pos, N, J, _ = check_balanced_rounds(
        df, respondent, round, require_consecutive_int=False
    )
    D = coerce_binary_treatment(df[treatment], treatment)
    Y = coerce_float64_finite(df[outcome], outcome)

    n_S = N * J
    resolved_inf = resolve_inference_mode(inf_mode, N)
    use_t = resolved_inf == "t"
    flags: list[str] = []
    nan = float("nan")
    nan_ci = (nan, nan)

    # Round means and demeaned treatment/outcome
    D_bar_j = np.bincount(round_pos, weights=D, minlength=J) / N
    Y_bar_j = np.bincount(round_pos, weights=Y, minlength=J) / N
    D_tilde = D - D_bar_j[round_pos]
    Y_tilde = Y - Y_bar_j[round_pos]

    S_DD_rfe = float(np.dot(D_tilde, D_tilde))
    if S_DD_rfe <= 0.0:
        flags.append("zero_within_round_variation")
        return RoundEffectsResult(
            method="rfe",
            N=N,
            J=J,
            n_S=n_S,
            q=qf,
            alpha=af,
            inference=resolved_inf,
            tau_hat=nan,
            round_tau_hats=None,
            V_hc0=nan,
            V_cr0=nan,
            V_hc2=nan,
            C=nan,
            V_q=nan,
            V_sharp_q=nan,
            V_lin_q=nan,
            se_hc2=nan,
            se_cr0=nan,
            se_q=nan,
            se_sharp_q=nan,
            ci_q=nan_ci,
            ci_sharp_q=nan_ci,
            sigma_tau_sq_hat=nan,
            sigma_tau_hat=nan,
            is_negative=False,
            se_sigma_tau_sq_naive=nan,
            T=nan,
            p_value=nan,
            p_value_norm=nan,
            p_value_t=nan,
            warnings=tuple(flags),
        )

    tau_rfe = float(np.dot(D_tilde, Y_tilde) / S_DD_rfe)
    e_rfe = Y_tilde - tau_rfe * D_tilde
    u_rfe = D_tilde * e_rfe

    U_i = np.bincount(resp_codes, weights=u_rfe, minlength=N)
    sum_u2_i = np.bincount(resp_codes, weights=u_rfe * u_rfe, minlength=N)
    c_i = U_i * U_i - sum_u2_i

    inv_S2 = 1.0 / (S_DD_rfe * S_DD_rfe)
    V_hc0 = float(np.sum(sum_u2_i) * inv_S2)
    V_cr0 = float(np.dot(U_i, U_i) * inv_S2)
    C_rfe = float(np.sum(c_i) * inv_S2)

    h_rfe = (1.0 / N) + (D_tilde * D_tilde) / S_DD_rfe
    if np.all(h_rfe < 1.0 - 1e-12):
        V_hc2 = float(np.sum((u_rfe * u_rfe) / (1.0 - h_rfe)) * inv_S2)
        V_q = float(V_hc2 + (1.0 - qf) * C_rfe)
        V_sharp_q = float(V_q - (qf / (J - 1.0)) * max(C_rfe, 0.0))
        V_lin_q = float(V_q - (qf / (J - 1.0)) * C_rfe)
    else:
        flags.append("leverage_one")
        V_hc2 = nan
        V_q = nan
        V_sharp_q = nan
        V_lin_q = nan

    se_hc2 = safe_sqrt(V_hc2)
    se_cr0 = safe_sqrt(V_cr0)
    se_q = safe_sqrt(V_q)
    se_sharp_q = safe_sqrt(V_sharp_q)

    ci_q_norm, ci_q_t = compute_ci(tau_rfe, se_q, af, N)
    ci_sh_norm, ci_sh_t = compute_ci(tau_rfe, se_sharp_q, af, N)
    ci_q = ci_q_t if use_t else ci_q_norm
    ci_sharp_q = ci_sh_t if use_t else ci_sh_norm

    if N < 2:
        flags.append("insufficient_respondents")
        sig2 = nan
        sig = nan
        is_neg = False
        se_sig2 = nan
        T_rfe = nan
        p_norm = nan
        p_t = nan
        p_primary = nan
    else:
        scale = (N * J) / (J - 1.0)
        sig2 = float(scale * C_rfe)
        is_neg = bool(sig2 < 0.0)
        sig = float(np.sqrt(max(sig2, 0.0)))
        c_bar = float(np.mean(c_i))
        s_c = sample_sd(c_i)
        se_sig2 = float(scale * np.sqrt(N) * s_c * inv_S2)
        T_rfe, p_norm, p_t = studentize_one_sided(
            numerator=float(np.sqrt(N) * c_bar),
            se=s_c,
            n_respondents=N,
            flags=flags,
            zero_se_flag="zero_se",
        )
        p_primary = p_t if use_t else p_norm

    return RoundEffectsResult(
        method="rfe",
        N=N,
        J=J,
        n_S=n_S,
        q=qf,
        alpha=af,
        inference=resolved_inf,
        tau_hat=tau_rfe,
        round_tau_hats=None,
        V_hc0=V_hc0,
        V_cr0=V_cr0,
        V_hc2=V_hc2,
        C=C_rfe,
        V_q=V_q,
        V_sharp_q=V_sharp_q,
        V_lin_q=V_lin_q,
        se_hc2=se_hc2,
        se_cr0=se_cr0,
        se_q=se_q,
        se_sharp_q=se_sharp_q,
        ci_q=ci_q,
        ci_sharp_q=ci_sharp_q,
        sigma_tau_sq_hat=sig2,
        sigma_tau_hat=sig,
        is_negative=is_neg,
        se_sigma_tau_sq_naive=se_sig2,
        T=T_rfe,
        p_value=p_primary,
        p_value_norm=p_norm,
        p_value_t=p_t,
        warnings=tuple(flags),
    )


def estimate_round_by_treatment(
    df: pd.DataFrame,
    *,
    respondent: str = "respondent",
    round: str = "round",
    treatment: str = "treatment",
    outcome: str = "outcome",
    q: float | None = None,
    alpha: float = 0.05,
    inference: InferenceMode = "normal",
    attributes: Sequence[str] | None = None,
    reference_levels: Mapping[str, Any] | None = None,
    pre_encoded: bool = False,
    forced_choice: bool = False,
    task: str = "task",
    profile: str = "profile",
    task_order: str | None = None,
    weight: str | None = None,
    inclusion_prob: str | None = None,
    profile_ipw: str | None = None,
    allow_unbalanced: bool = False,
    allow_incomplete_tasks: bool = False,
) -> RoundEffectsResult | MultiAttributeRoundEffectsResult:
    """Round-by-treatment (RT) estimator removing common round-varying effects delta_j.

    Implements Section 2.3(2) of ``theory/spec.md`` for balanced ordered rounds
    ``j = 1, ..., J`` (``J >= 2``) returning :class:`RoundEffectsResult`, and
    extends cleanly to multi-attribute factorial, forced-choice
    (``forced_choice=True``), weighted, and unbalanced ordered designs returning
    :class:`MultiAttributeRoundEffectsResult`.
    """
    use_multi = (
        (attributes is not None)
        or forced_choice
        or (weight is not None)
        or (inclusion_prob is not None)
        or (profile_ipw is not None)
        or (task_order is not None)
        or allow_unbalanced
    )
    if use_multi:
        return _estimate_multi_round_by_treatment(
            df,
            respondent=respondent,
            round_col=round,
            treatment=treatment if attributes is None else None,
            attributes=attributes,
            reference_levels=reference_levels,
            pre_encoded=pre_encoded,
            outcome=outcome,
            forced_choice=forced_choice,
            task=task,
            profile=profile,
            task_order=task_order,
            weight=weight,
            inclusion_prob=inclusion_prob,
            profile_ipw=profile_ipw,
            q=q,
            alpha=alpha,
            inference=inference,
            allow_unbalanced=allow_unbalanced,
            allow_incomplete_tasks=allow_incomplete_tasks,
        )

    qf = 0.0 if q is None else validate_q(q)
    af = validate_alpha(alpha)
    inf_mode = validate_inference_mode(inference)
    check_dataframe_columns(df, (respondent, round, treatment, outcome))
    check_unique_keys(df, (respondent, round))

    resp_codes, round_pos, N, J, sorted_rounds = check_balanced_rounds(
        df, respondent, round, require_consecutive_int=True
    )
    D = coerce_binary_treatment(df[treatment], treatment)
    Y = coerce_float64_finite(df[outcome], outcome)

    n_S = N * J
    resolved_inf = resolve_inference_mode(inf_mode, N)
    use_t = resolved_inf == "t"
    flags: list[str] = []
    nan = float("nan")
    nan_ci = (nan, nan)

    # Check N_1j >= 2 and N_0j >= 2 in every round j
    N1_j = np.bincount(round_pos, weights=D, minlength=J)
    N0_j = N - N1_j
    if np.any(N1_j < 2.0) or np.any(N0_j < 2.0):
        flags.append("insufficient_round_arm_size")
        return RoundEffectsResult(
            method="rt",
            N=N,
            J=J,
            n_S=n_S,
            q=qf,
            alpha=af,
            inference=resolved_inf,
            tau_hat=nan,
            round_tau_hats=None,
            V_hc0=nan,
            V_cr0=nan,
            V_hc2=nan,
            C=nan,
            V_q=nan,
            V_sharp_q=nan,
            V_lin_q=nan,
            se_hc2=nan,
            se_cr0=nan,
            se_q=nan,
            se_sharp_q=nan,
            ci_q=nan_ci,
            ci_sharp_q=nan_ci,
            sigma_tau_sq_hat=nan,
            sigma_tau_hat=nan,
            is_negative=False,
            se_sigma_tau_sq_naive=nan,
            T=nan,
            p_value=nan,
            p_value_norm=nan,
            p_value_t=nan,
            warnings=tuple(flags),
        )

    Y1_bar_j = np.bincount(round_pos, weights=D * Y, minlength=J) / N1_j
    Y0_bar_j = np.bincount(round_pos, weights=(1.0 - D) * Y, minlength=J) / N0_j
    tau_j = Y1_bar_j - Y0_bar_j
    tau_rt = float(np.mean(tau_j))
    round_tau_hats = {int(r): float(t) for r, t in zip(sorted_rounds.tolist(), tau_j.tolist())}

    # Normalized round-specific scores w_ij^RT
    e1 = D * (Y - Y1_bar_j[round_pos])
    e0 = (1.0 - D) * (Y - Y0_bar_j[round_pos])
    w_rt = (e1 / N1_j[round_pos] - e0 / N0_j[round_pos]) / float(J)

    # Round-specific sample variances s_1j^2 and s_0j^2
    ss1_j = np.bincount(round_pos, weights=e1 * e1, minlength=J)
    ss0_j = np.bincount(round_pos, weights=e0 * e0, minlength=J)
    s1_sq_j = ss1_j / (N1_j - 1.0)
    s0_sq_j = ss0_j / (N0_j - 1.0)

    V_hc0 = float(np.dot(w_rt, w_rt))
    V_hc2 = float(np.sum(s1_sq_j / N1_j + s0_sq_j / N0_j) / (J * J))

    W_i = np.bincount(resp_codes, weights=w_rt, minlength=N)
    sum_w2_i = np.bincount(resp_codes, weights=w_rt * w_rt, minlength=N)
    V_cr0 = float(np.dot(W_i, W_i))
    c_i_rt = W_i * W_i - sum_w2_i
    C_rt = float(np.sum(c_i_rt))

    V_q = float(V_hc2 + (1.0 - qf) * C_rt)
    V_sharp_q = float(V_q - (qf / (J - 1.0)) * max(C_rt, 0.0))
    V_lin_q = float(V_q - (qf / (J - 1.0)) * C_rt)

    se_hc2 = safe_sqrt(V_hc2)
    se_cr0 = safe_sqrt(V_cr0)
    se_q = safe_sqrt(V_q)
    se_sharp_q = safe_sqrt(V_sharp_q)

    ci_q_norm, ci_q_t = compute_ci(tau_rt, se_q, af, N)
    ci_sh_norm, ci_sh_t = compute_ci(tau_rt, se_sharp_q, af, N)
    ci_q = ci_q_t if use_t else ci_q_norm
    ci_sharp_q = ci_sh_t if use_t else ci_sh_norm

    scale = (N * J) / (J - 1.0)
    sig2 = float(scale * C_rt)
    is_neg = bool(sig2 < 0.0)
    sig = float(np.sqrt(max(sig2, 0.0)))
    c_bar = float(np.mean(c_i_rt))
    s_c = sample_sd(c_i_rt)
    se_sig2 = float(scale * np.sqrt(N) * s_c)
    T_rt, p_norm, p_t = studentize_one_sided(
        numerator=float(np.sqrt(N) * c_bar),
        se=s_c,
        n_respondents=N,
        flags=flags,
        zero_se_flag="zero_se",
    )
    p_primary = p_t if use_t else p_norm

    return RoundEffectsResult(
        method="rt",
        N=N,
        J=J,
        n_S=n_S,
        q=qf,
        alpha=af,
        inference=resolved_inf,
        tau_hat=tau_rt,
        round_tau_hats=round_tau_hats,
        V_hc0=V_hc0,
        V_cr0=V_cr0,
        V_hc2=V_hc2,
        C=C_rt,
        V_q=V_q,
        V_sharp_q=V_sharp_q,
        V_lin_q=V_lin_q,
        se_hc2=se_hc2,
        se_cr0=se_cr0,
        se_q=se_q,
        se_sharp_q=se_sharp_q,
        ci_q=ci_q,
        ci_sharp_q=ci_sharp_q,
        sigma_tau_sq_hat=sig2,
        sigma_tau_hat=sig,
        is_negative=is_neg,
        se_sigma_tau_sq_naive=se_sig2,
        T=T_rt,
        p_value=p_primary,
        p_value_norm=p_norm,
        p_value_t=p_t,
        warnings=tuple(flags),
    )


# ---------------------------------------------------------------------------
# Section 2.4 (Extension 6d): Pre-Treatment Covariates & Respondent FE
# ---------------------------------------------------------------------------


def estimate_covariate_adjusted(
    df: pd.DataFrame,
    *,
    covariates: Sequence[str],
    respondent: str = "respondent",
    round: str = "round",
    treatment: str = "treatment",
    outcome: str = "outcome",
    lin: bool = False,
    q: float | None = None,
    alpha: float = 0.05,
    inference: InferenceMode = "normal",
    attributes: Sequence[str] | None = None,
    reference_levels: Mapping[str, Any] | None = None,
    pre_encoded: bool = False,
    forced_choice: bool = False,
    task: str = "task",
    profile: str = "profile",
    categorical_covariates: Sequence[str] | None = None,
    covariate_reference_levels: Mapping[str, Any] | None = None,
    weight: str | None = None,
    inclusion_prob: str | None = None,
    profile_ipw: str | None = None,
    stratum: str | None = None,
    stratum_weights: Mapping[Any, float] | None = None,
    no_tie_profiles: bool | Sequence[str] | Mapping[str, int] = False,
    no_tie_target: NoTieTarget = "amce",
    include_diagnostic_naive: bool = False,
    allow_incomplete_tasks: bool = False,
) -> FactorialResult | ForcedChoiceResult:
    """Additive or Lin-interacted pre-treatment covariate adjustment.

    Implements Section 2.4(1) of ``theory/spec.md`` for two-arm designs and
    extends seamlessly to multi-attribute factorial (``attributes=...``),
    forced-choice (``forced_choice=True``), categorical moderators
    (``categorical_covariates=...``), survey weights, IPW, and strata.

    - ``lin=False`` (additive): ``W_ij = (1, X_ij^T, Z_ij^T)^T``. Identifies
      ``sigma_tau^2`` with smaller variance.
    - ``lin=True`` (Lin-interacted): centers respondent-level covariates at the
      respondent mean (or survey-weighted respondent mean) and fits
      ``W_ij = (1, X_ij^T, Z_tilde_i^T, (X_ij x Z_tilde_i)^T)^T``. Identifies
      the residual unexplained cross-round/cross-task effect covariance
      ``sigma_{tau|Z}^2`` (and moderator-explained variance share
      ``1 - sigma_{tau|Z}^2 / sigma_tau^2``).
    """
    if not covariates:
        raise ValueError("covariates must be a non-empty sequence of column names.")

    if forced_choice:
        return estimate_forced_choice(
            df,
            respondent=respondent,
            task=task,
            profile=profile,
            treatment=treatment if attributes is None else None,
            attributes=attributes,
            outcome=outcome,
            reference_levels=reference_levels,
            pre_encoded=pre_encoded,
            profile_ipw=profile_ipw,
            weight=weight,
            inclusion_prob=inclusion_prob,
            stratum=stratum,
            stratum_weights=stratum_weights,
            no_tie_profiles=no_tie_profiles,
            no_tie_target=no_tie_target,
            covariates=covariates,
            lin=lin,
            categorical_covariates=categorical_covariates,
            covariate_reference_levels=covariate_reference_levels,
            q=q,
            alpha=alpha,
            inference=inference,
            include_diagnostic_naive=include_diagnostic_naive,
            allow_incomplete_tasks=allow_incomplete_tasks,
        )

    if attributes is not None:
        return estimate_factorial(
            df,
            attributes=attributes,
            respondent=respondent,
            round=round,
            outcome=outcome,
            reference_levels=reference_levels,
            pre_encoded=pre_encoded,
            profile_ipw=profile_ipw,
            weight=weight,
            inclusion_prob=inclusion_prob,
            stratum=stratum,
            stratum_weights=stratum_weights,
            covariates=covariates,
            lin=lin,
            categorical_covariates=categorical_covariates,
            covariate_reference_levels=covariate_reference_levels,
            q=q,
            alpha=alpha,
            inference=inference,
        )

    # Single binary treatment path: validate binary treatment first, then route
    # through estimate_factorial so weights/strata/categorical covariates work uniformly.
    check_dataframe_columns(df, (treatment,))
    coerce_binary_treatment(df[treatment], treatment)
    return estimate_factorial(
        df,
        attributes=(treatment,),
        respondent=respondent,
        round=round,
        outcome=outcome,
        pre_encoded=True,
        profile_ipw=profile_ipw,
        weight=weight,
        inclusion_prob=inclusion_prob,
        stratum=stratum,
        stratum_weights=stratum_weights,
        covariates=covariates,
        lin=lin,
        categorical_covariates=categorical_covariates,
        covariate_reference_levels=covariate_reference_levels,
        q=q,
        alpha=alpha,
        inference=inference,
    )


def estimate_respondent_fe(
    df: pd.DataFrame,
    *,
    respondent: str = "respondent",
    round: str = "round",
    treatment: str = "treatment",
    outcome: str = "outcome",
    p: float | None = None,
    q: float = 0.0,
    alpha: float = 0.05,
    inference: InferenceMode = "normal",
) -> RespondentFEResult:
    """Respondent fixed-effects (within) estimator with DF-adjusted gap.

    Implements Section 2.4(2) of ``theory/spec.md``, including:
    - Boundary dropout diagnostics (``N_drop``, ``pi_0_hat``, ``pi_0_theoretical``)
    - Explicit ``J = 2`` non-identification guard (``status="not_identified_at_J_equals_2"``)
    - Exact scaling ``phi_FE(J, v_p)`` and ``max(..., 0)`` floor for ``V_FE,sharp(q)``
    - Guardrail warning on unequal ``J_i``
    """
    qf = validate_q(q)
    af = validate_alpha(alpha)
    inf_mode = validate_inference_mode(inference)
    if p is not None:
        pf = float(p)
        if not np.isfinite(pf) or pf <= 0.0 or pf >= 1.0:
            raise ValueError(f"Design probability p must lie strictly in (0, 1), got {p!r}.")
    else:
        pf = None

    check_dataframe_columns(df, (respondent, round, treatment, outcome))
    check_unique_keys(df, (respondent, round))

    D = coerce_binary_treatment(df[treatment], treatment)
    Y = coerce_float64_finite(df[outcome], outcome)
    resp_codes, _ = factorize_ids(df[respondent])

    N = int(resp_codes.max()) + 1
    n_S = int(len(df))
    J_i = np.bincount(resp_codes, minlength=N).astype(np.int64)
    J_min = int(J_i.min())
    J_max = int(J_i.max())
    is_balanced = bool(J_min == J_max)
    J: int | None = J_min if is_balanced else None

    resolved_inf = resolve_inference_mode(inf_mode, N)
    use_t = resolved_inf == "t"
    flags: list[str] = []
    nan = float("nan")
    nan_ci = (nan, nan)

    J_i_f = J_i.astype(np.float64)
    K_i = np.bincount(resp_codes, weights=D, minlength=N)
    D_bar_i = K_i / J_i_f
    Y_bar_i = np.bincount(resp_codes, weights=Y, minlength=N) / J_i_f
    A_i = K_i * (J_i_f - K_i) / J_i_f

    N_drop = int(np.sum(A_i == 0.0))
    pi_0_hat = float(N_drop / N)
    D_bar = float(np.sum(D) / n_S)
    pi_0_theo = float(D_bar**J + (1.0 - D_bar) ** J) if (J is not None) else nan
    v_p = float(pf * (1.0 - pf)) if pf is not None else float(D_bar * (1.0 - D_bar))

    sum_A = float(np.sum(A_i))
    if sum_A <= 0.0:
        flags.append("zero_within_variation")
        return RespondentFEResult(
            N=N,
            J=J,
            n_S=n_S,
            is_balanced=is_balanced,
            q=qf,
            alpha=af,
            inference=resolved_inf,
            status="zero_within_variation",
            N_drop=N_drop,
            pi_0_hat=pi_0_hat,
            pi_0_theoretical=pi_0_theo,
            v_p=v_p,
            phi_fe=nan,
            tau_hat_fe=nan,
            V_hc0_fe=nan,
            V_cr0_fe=nan,
            C_fe_adj=nan,
            V_fe_sharp_q=nan,
            se_cr0_fe=nan,
            se_fe_sharp_q=nan,
            ci_cr0_fe=nan_ci,
            ci_fe_sharp_q=nan_ci,
            sigma_tau_sq_fe=nan,
            sigma_tau_fe=nan,
            is_negative=False,
            T_fe=nan,
            p_value_fe=nan,
            p_value_fe_norm=nan,
            p_value_fe_t=nan,
            warnings=tuple(flags),
        )

    D_within = D - D_bar_i[resp_codes]
    Y_within = Y - Y_bar_i[resp_codes]
    tau_fe = float(np.dot(D_within, Y_within) / sum_A)
    e_fe = Y_within - tau_fe * D_within
    u_fe = D_within * e_fe

    U_i_fe = np.bincount(resp_codes, weights=u_fe, minlength=N)
    sum_u2_i_fe = np.bincount(resp_codes, weights=u_fe * u_fe, minlength=N)
    inv_A2 = 1.0 / (sum_A * sum_A)
    V_hc0_fe = float(np.sum(sum_u2_i_fe) * inv_A2)
    V_cr0_fe = float(np.dot(U_i_fe, U_i_fe) * inv_A2)
    se_cr0_fe = safe_sqrt(V_cr0_fe)
    ci_cr0_norm, ci_cr0_t = compute_ci(tau_fe, se_cr0_fe, af, N)
    ci_cr0_fe = ci_cr0_t if use_t else ci_cr0_norm

    # Guardrail (i): Unequal J_i warning
    if not is_balanced:
        flags.append("unequal_J_fe")
        py_warnings.warn(
            "Respondent FE with unequal J_i targets the (J_i - 1)-weighted ATE and drops "
            "J_i = 1 respondents; use pooled OLS unless J_i == J >= 3.",
            UserWarning,
            stacklevel=2,
        )
        return RespondentFEResult(
            N=N,
            J=None,
            n_S=n_S,
            is_balanced=False,
            q=qf,
            alpha=af,
            inference=resolved_inf,
            status="unequal_J_not_supported_for_fe_gap",
            N_drop=N_drop,
            pi_0_hat=pi_0_hat,
            pi_0_theoretical=nan,
            v_p=v_p,
            phi_fe=nan,
            tau_hat_fe=tau_fe,
            V_hc0_fe=V_hc0_fe,
            V_cr0_fe=V_cr0_fe,
            C_fe_adj=nan,
            V_fe_sharp_q=nan,
            se_cr0_fe=se_cr0_fe,
            se_fe_sharp_q=nan,
            ci_cr0_fe=ci_cr0_fe,
            ci_fe_sharp_q=nan_ci,
            sigma_tau_sq_fe=nan,
            sigma_tau_fe=nan,
            is_negative=False,
            T_fe=nan,
            p_value_fe=nan,
            p_value_fe_norm=nan,
            p_value_fe_t=nan,
            warnings=tuple(flags),
        )

    assert J is not None
    # Balanced J >= 2 (J == 1 already returned zero_within_variation above)
    c_i_fe_adj = U_i_fe * U_i_fe - (J / (J - 1.0)) * sum_u2_i_fe
    C_fe_adj = float(np.sum(c_i_fe_adj) * inv_A2)

    # Non-identification guard at J = 2
    if J == 2:
        flags.append("not_identified_at_J_equals_2")
        return RespondentFEResult(
            N=N,
            J=J,
            n_S=n_S,
            is_balanced=True,
            q=qf,
            alpha=af,
            inference=resolved_inf,
            status="not_identified_at_J_equals_2",
            N_drop=N_drop,
            pi_0_hat=pi_0_hat,
            pi_0_theoretical=pi_0_theo,
            v_p=v_p,
            phi_fe=0.0,
            tau_hat_fe=tau_fe,
            V_hc0_fe=V_hc0_fe,
            V_cr0_fe=V_cr0_fe,
            C_fe_adj=C_fe_adj,
            V_fe_sharp_q=nan,
            se_cr0_fe=se_cr0_fe,
            se_fe_sharp_q=nan,
            ci_cr0_fe=ci_cr0_fe,
            ci_fe_sharp_q=nan_ci,
            sigma_tau_sq_fe=nan,
            sigma_tau_fe=nan,
            is_negative=False,
            T_fe=nan,
            p_value_fe=nan,
            p_value_fe_norm=nan,
            p_value_fe_t=nan,
            warnings=tuple(flags),
        )

    # Balanced J >= 3
    phi_fe = float(((J - 2.0) * (1.0 + (J - 3.0) * (J + 2.0) * v_p)) / (J * ((J - 1.0) ** 2) * v_p))
    V_fe_sharp_q = float(max(V_cr0_fe - (qf / phi_fe) * max(C_fe_adj, 0.0), 0.0))
    se_fe_sharp_q = safe_sqrt(V_fe_sharp_q)
    ci_sh_norm, ci_sh_t = compute_ci(tau_fe, se_fe_sharp_q, af, N)
    ci_fe_sharp_q = ci_sh_t if use_t else ci_sh_norm

    if N < 2:
        flags.append("insufficient_respondents")
        sig2_fe = nan
        sig_fe = nan
        is_neg = False
        T_fe = nan
        p_norm = nan
        p_t = nan
        p_primary = nan
    else:
        sig2_fe = float((N / phi_fe) * C_fe_adj)
        is_neg = bool(sig2_fe < 0.0)
        sig_fe = float(np.sqrt(max(sig2_fe, 0.0)))
        c_bar_fe = float(np.mean(c_i_fe_adj))
        s_c_fe = sample_sd(c_i_fe_adj)
        T_fe, p_norm, p_t = studentize_one_sided(
            numerator=float(np.sqrt(N) * c_bar_fe),
            se=s_c_fe,
            n_respondents=N,
            flags=flags,
            zero_se_flag="zero_se",
        )
        p_primary = p_t if use_t else p_norm

    return RespondentFEResult(
        N=N,
        J=J,
        n_S=n_S,
        is_balanced=True,
        q=qf,
        alpha=af,
        inference=resolved_inf,
        status="ok",
        N_drop=N_drop,
        pi_0_hat=pi_0_hat,
        pi_0_theoretical=pi_0_theo,
        v_p=v_p,
        phi_fe=phi_fe,
        tau_hat_fe=tau_fe,
        V_hc0_fe=V_hc0_fe,
        V_cr0_fe=V_cr0_fe,
        C_fe_adj=C_fe_adj,
        V_fe_sharp_q=V_fe_sharp_q,
        se_cr0_fe=se_cr0_fe,
        se_fe_sharp_q=se_fe_sharp_q,
        ci_cr0_fe=ci_cr0_fe,
        ci_fe_sharp_q=ci_fe_sharp_q,
        sigma_tau_sq_fe=sig2_fe,
        sigma_tau_fe=sig_fe,
        is_negative=is_neg,
        T_fe=T_fe,
        p_value_fe=p_primary,
        p_value_fe_norm=p_norm,
        p_value_fe_t=p_t,
        warnings=tuple(flags),
    )


# ---------------------------------------------------------------------------
# Section 2.5 (Extension 6e): Exact Scalar Small-Sample CR2 Correction
# ---------------------------------------------------------------------------


def estimate_cr2(
    df: pd.DataFrame,
    *,
    respondent: str = "respondent",
    round: str = "round",
    treatment: str = "treatment",
    outcome: str = "outcome",
    q: float = 0.0,
    alpha: float = 0.05,
    inference: InferenceMode = "t",
) -> CR2Result:
    """Exact scalar CR2 cluster variance, gap C_CR2, and small-N t_{N-1} inference.

    Implements Section 2.5 (Extension 6e) of ``theory/spec.md`` for two-arm
    pooled OLS under equal or unequal ``J_i >= 1``.
    """
    qf = validate_q(q)
    af = validate_alpha(alpha)
    inf_mode = validate_inference_mode(inference)
    check_dataframe_columns(df, (respondent, round, treatment, outcome))
    check_unique_keys(df, (respondent, round))

    D = coerce_binary_treatment(df[treatment], treatment)
    Y = coerce_float64_finite(df[outcome], outcome)
    resp_codes, _ = factorize_ids(df[respondent])

    N = int(resp_codes.max()) + 1
    n_S = int(len(df))
    J_i = np.bincount(resp_codes, minlength=N).astype(np.int64)
    P_S = int(np.sum(J_i * (J_i - 1)))

    N1 = int(np.sum(D == 1.0))
    N0 = n_S - N1
    resolved_inf = resolve_inference_mode(inf_mode, N)
    use_t = resolved_inf == "t"
    flags: list[str] = []
    nan = float("nan")
    nan_ci = (nan, nan)

    K_i = np.bincount(resp_codes, weights=D, minlength=N)
    J_minus_K_i = J_i.astype(np.float64) - K_i

    if N1 < 2 or N0 < 2:
        flags.append("degeneracy_E2")
    if N1 < 1 or N0 < 1 or np.any(K_i >= N1) or np.any(J_minus_K_i >= N0):
        flags.append("cr2_singular_cluster")

    if flags:
        tau_val = (
            float(np.mean(Y[D == 1.0]) - np.mean(Y[D == 0.0]))
            if (N1 >= 1 and N0 >= 1)
            else nan
        )
        return CR2Result(
            N=N,
            n_S=n_S,
            P_S=P_S,
            N1=N1,
            N0=N0,
            q=qf,
            alpha=af,
            inference=resolved_inf,
            tau_hat=tau_val,
            V_hc2=nan,
            V_cr2=nan,
            C_cr2=nan,
            C_cr2_sharp=nan,
            V_cr2_q=nan,
            V_sharp_cr2_q=nan,
            se_hc2=nan,
            se_cr2=nan,
            se_cr2_q=nan,
            se_sharp_cr2_q=nan,
            ci_cr2_q=nan_ci,
            ci_sharp_cr2_q=nan_ci,
            ci_cr2_q_norm=nan_ci,
            ci_cr2_q_t=nan_ci,
            ci_sharp_cr2_q_norm=nan_ci,
            ci_sharp_cr2_q_t=nan_ci,
            sigma_tau_sq_cr2=nan,
            sigma_tau_cr2=nan,
            is_negative=False,
            T_cr2=nan,
            p_value_cr2=nan,
            p_value_cr2_t=nan,
            p_value_cr2_norm=nan,
            warnings=tuple(flags),
        )

    D_bar = float(N1 / n_S)
    S_DD = float((N1 * N0) / n_S)
    mask1 = D == 1.0
    Y1_bar = float(np.mean(Y[mask1]))
    Y0_bar = float(np.mean(Y[~mask1]))
    tau_hat = float(Y1_bar - Y0_bar)

    e_hat = Y - np.where(mask1, Y1_bar, Y0_bar)
    w = ((D - D_bar) * e_hat) / S_DD
    h = np.where(mask1, 1.0 / N1, 1.0 / N0)

    sum_w1_i = np.bincount(resp_codes, weights=D * w, minlength=N)
    sum_w0_i = np.bincount(resp_codes, weights=(1.0 - D) * w, minlength=N)

    W_tilde_cr2 = (
        sum_w1_i / np.sqrt(1.0 - K_i / float(N1))
        + sum_w0_i / np.sqrt(1.0 - J_minus_K_i / float(N0))
    )
    sum_hc2_i = np.bincount(resp_codes, weights=(w * w) / (1.0 - h), minlength=N)

    V_hc2 = float(np.sum(sum_hc2_i))
    V_cr2 = float(np.dot(W_tilde_cr2, W_tilde_cr2))
    c_i_cr2 = W_tilde_cr2 * W_tilde_cr2 - sum_hc2_i
    c_i_cr2[J_i == 1] = 0.0
    C_cr2 = float(np.sum(c_i_cr2))

    if P_S > 0:
        multi = J_i >= 2
        C_cr2_sharp = float(np.sum(c_i_cr2[multi] / (J_i[multi] - 1.0)))
    else:
        C_cr2_sharp = 0.0

    V_cr2_q = float(V_hc2 + (1.0 - qf) * C_cr2)
    V_sharp_cr2_q = float(max(V_cr2_q - qf * max(C_cr2_sharp, 0.0), 0.0))

    se_hc2 = safe_sqrt(V_hc2)
    se_cr2 = safe_sqrt(V_cr2)
    se_cr2_q = safe_sqrt(V_cr2_q)
    se_sharp_cr2_q = safe_sqrt(V_sharp_cr2_q)

    ci_q_norm, ci_q_t = compute_ci(tau_hat, se_cr2_q, af, N)
    ci_sh_norm, ci_sh_t = compute_ci(tau_hat, se_sharp_cr2_q, af, N)
    ci_cr2_q = ci_q_t if use_t else ci_q_norm
    ci_sharp_cr2_q = ci_sh_t if use_t else ci_sh_norm

    if N < 2 or P_S <= 0:
        if N < 2:
            flags.append("insufficient_respondents")
        if P_S <= 0:
            flags.append("no_repeated_rounds")
        sig2_cr2 = nan
        sig_cr2 = nan
        is_neg = False
        T_cr2 = nan
        p_norm = nan
        p_t = nan
        p_primary = nan
    else:
        sig2_cr2 = float((n_S * n_S / P_S) * C_cr2)
        is_neg = bool(sig2_cr2 < 0.0)
        sig_cr2 = float(np.sqrt(max(sig2_cr2, 0.0)))
        c_bar_cr2 = float(np.mean(c_i_cr2))
        s_c_cr2 = sample_sd(c_i_cr2)
        T_cr2, p_norm, p_t = studentize_one_sided(
            numerator=float(np.sqrt(N) * c_bar_cr2),
            se=s_c_cr2,
            n_respondents=N,
            flags=flags,
            zero_se_flag="zero_se",
        )
        p_primary = p_t if use_t else p_norm

    return CR2Result(
        N=N,
        n_S=n_S,
        P_S=P_S,
        N1=N1,
        N0=N0,
        q=qf,
        alpha=af,
        inference=resolved_inf,
        tau_hat=tau_hat,
        V_hc2=V_hc2,
        V_cr2=V_cr2,
        C_cr2=C_cr2,
        C_cr2_sharp=C_cr2_sharp,
        V_cr2_q=V_cr2_q,
        V_sharp_cr2_q=V_sharp_cr2_q,
        se_hc2=se_hc2,
        se_cr2=se_cr2,
        se_cr2_q=se_cr2_q,
        se_sharp_cr2_q=se_sharp_cr2_q,
        ci_cr2_q=ci_cr2_q,
        ci_sharp_cr2_q=ci_sharp_cr2_q,
        ci_cr2_q_norm=ci_q_norm,
        ci_cr2_q_t=ci_q_t,
        ci_sharp_cr2_q_norm=ci_sh_norm,
        ci_sharp_cr2_q_t=ci_sh_t,
        sigma_tau_sq_cr2=sig2_cr2,
        sigma_tau_cr2=sig_cr2,
        is_negative=is_neg,
        T_cr2=T_cr2,
        p_value_cr2=p_primary,
        p_value_cr2_t=p_t,
        p_value_cr2_norm=p_norm,
        warnings=tuple(flags),
    )


# ---------------------------------------------------------------------------
# Section 2.6 (Extension 6f): Survey Weights
# ---------------------------------------------------------------------------


def estimate_weighted(
    df: pd.DataFrame,
    *,
    respondent: str = "respondent",
    round: str = "round",
    treatment: str = "treatment",
    outcome: str = "outcome",
    weight: str = "weight",
    inclusion_prob: str | None = None,
    q: float | None = None,
    alpha: float = 0.05,
    inference: InferenceMode = "normal",
) -> WeightedResult:
    """Survey-weighted Hájek / WLS estimator for balanced designs (J >= 2).

    Implements Section 2.6 (Extension 6f) of ``theory/spec.md`` using linear
    respondent weights ``w_i`` (NOT ``w_i^2``) for ``sigma_tau_w^2`` and ``T_w``,
    and inclusion probabilities ``pi_i in [0, 1]`` for ``V_w(pi)`` and
    ``V_sharp,w(pi)``.

    Specify at most one of ``inclusion_prob`` (column name) or scalar ``q``.
    If neither is specified, defaults to the PATE limit ``pi_i == 0``.
    """
    if inclusion_prob is not None and q is not None:
        raise ValueError("Specify at most one of 'inclusion_prob' or scalar 'q'.")
    af = validate_alpha(alpha)
    inf_mode = validate_inference_mode(inference)
    qf = validate_q(q) if q is not None else 0.0

    req = [respondent, round, treatment, outcome, weight]
    if inclusion_prob is not None:
        req.append(inclusion_prob)
    check_dataframe_columns(df, req)
    check_unique_keys(df, (respondent, round))

    resp_codes, _, N, J, _ = check_balanced_rounds(
        df, respondent, round, require_consecutive_int=False
    )
    D = coerce_binary_treatment(df[treatment], treatment)
    Y = coerce_float64_finite(df[outcome], outcome)
    w_obs = coerce_float64_finite(df[weight], weight)
    if np.any(w_obs <= 0.0):
        raise ValueError(f"Survey weight column {weight!r} must be strictly positive.")

    n_S = N * J
    first_idx = np.empty(N, dtype=np.int64)
    first_idx[resp_codes] = np.arange(n_S, dtype=np.int64)
    w_resp = w_obs[first_idx]
    if not np.allclose(w_obs, w_resp[resp_codes], rtol=0.0, atol=1e-12):
        raise ValueError(
            f"Survey weight column {weight!r} must be constant across all rounds of each respondent."
        )

    if inclusion_prob is not None:
        pi_obs = coerce_float64_finite(df[inclusion_prob], inclusion_prob)
        if np.any((pi_obs < 0.0) | (pi_obs > 1.0)):
            raise ValueError(
                f"inclusion_prob column {inclusion_prob!r} must lie in [0, 1]."
            )
        pi_resp = pi_obs[first_idx]
        if not np.allclose(pi_obs, pi_resp[resp_codes], rtol=0.0, atol=1e-12):
            raise ValueError(
                f"inclusion_prob column {inclusion_prob!r} must be constant within each respondent."
            )
    else:
        pi_resp = np.full(N, qf, dtype=np.float64)

    resolved_inf = resolve_inference_mode(inf_mode, N)
    use_t = resolved_inf == "t"
    flags: list[str] = []
    nan = float("nan")
    nan_ci = (nan, nan)

    N1 = int(np.sum(D == 1.0))
    N0 = n_S - N1
    W1 = float(np.sum(w_obs * D))
    W0 = float(np.sum(w_obs * (1.0 - D)))
    W_tot = float(W1 + W0)
    D_bar_w = float(W1 / W_tot)
    S_DD_w = float((W1 * W0) / W_tot)

    if N1 < 1 or N0 < 1:
        flags.append("degeneracy_E1")
        return WeightedResult(
            N=N,
            J=J,
            n_S=n_S,
            W1=W1,
            W0=W0,
            W_tot=W_tot,
            D_bar_w=D_bar_w,
            S_DD_w=S_DD_w,
            alpha=af,
            inference=resolved_inf,
            tau_hat_w=nan,
            V_hc0_w=nan,
            V_cr0_w=nan,
            V_hc2_w=nan,
            C_w=nan,
            V_w_pi=nan,
            V_sharp_w_pi=nan,
            se_hc2_w=nan,
            se_cr0_w=nan,
            se_w_pi=nan,
            se_sharp_w_pi=nan,
            ci_w_pi=nan_ci,
            ci_sharp_w_pi=nan_ci,
            sigma_tau_sq_w=nan,
            sigma_tau_w=nan,
            is_negative=False,
            T_w=nan,
            p_value_w=nan,
            p_value_w_norm=nan,
            p_value_w_t=nan,
            warnings=tuple(flags),
        )

    mask1 = D == 1.0
    Y1_w = float(np.sum(w_obs * D * Y) / W1)
    Y0_w = float(np.sum(w_obs * (1.0 - D) * Y) / W0)
    tau_w = float(Y1_w - Y0_w)

    e_w = Y - np.where(mask1, Y1_w, Y0_w)
    u_raw = (D - D_bar_w) * e_w
    u_w = w_obs * u_raw

    U_raw_i = np.bincount(resp_codes, weights=u_raw, minlength=N)
    sum_uraw2_i = np.bincount(resp_codes, weights=u_raw * u_raw, minlength=N)
    c_raw_i = U_raw_i * U_raw_i - sum_uraw2_i
    c_w_i = (w_resp * w_resp) * c_raw_i

    U_w_i = w_resp * U_raw_i
    sum_uw2_i = (w_resp * w_resp) * sum_uraw2_i
    inv_Sw2 = 1.0 / (S_DD_w * S_DD_w)

    V_hc0_w = float(np.sum(sum_uw2_i) * inv_Sw2)
    V_cr0_w = float(np.dot(U_w_i, U_w_i) * inv_Sw2)
    C_w = float(np.sum(c_w_i) * inv_Sw2)

    # Check N1 >= 2, N0 >= 2, and w_i / W1 < 1, w_i / W0 < 1 (h_ij^w < 1)
    h_w = (w_obs * D) / W1 + (w_obs * (1.0 - D)) / W0
    leverage_ok = (N1 >= 2) and (N0 >= 2) and bool(np.all(w_resp < W1)) and bool(np.all(w_resp < W0)) and bool(np.all(h_w < 1.0 - 1e-12))

    if not leverage_ok:
        if N1 < 2 or N0 < 2:
            flags.append("degeneracy_E2")
        else:
            flags.append("weighted_leverage_one")
        V_hc2_w = nan
        V_w_pi = nan
        V_sharp_w_pi = nan
    else:
        V_hc2_w = float(np.sum((u_w * u_w) / (1.0 - h_w)) * inv_Sw2)
        V_w_pi = float(V_hc2_w + np.sum((1.0 - pi_resp) * c_w_i) * inv_Sw2)
        V_sharp_w_pi = float(
            V_w_pi - (1.0 / (J - 1.0)) * max(float(np.sum(pi_resp * c_w_i) * inv_Sw2), 0.0)
        )

    se_hc2_w = safe_sqrt(V_hc2_w)
    se_cr0_w = safe_sqrt(V_cr0_w)
    se_w_pi = safe_sqrt(V_w_pi)
    se_sharp_w_pi = safe_sqrt(V_sharp_w_pi)

    ci_w_norm, ci_w_t = compute_ci(tau_w, se_w_pi, af, N)
    ci_sh_norm, ci_sh_t = compute_ci(tau_w, se_sharp_w_pi, af, N)
    ci_w_pi = ci_w_t if use_t else ci_w_norm
    ci_sharp_w_pi = ci_sh_t if use_t else ci_sh_norm

    # Linear-weighted Hajek heterogeneity estimator (Section 2.6(3))
    if N < 2:
        flags.append("insufficient_respondents")
        sig2_w = nan
        sig_w = nan
        is_neg = False
        T_w = nan
        p_norm = nan
        p_t = nan
        p_primary = nan
    else:
        z_w = w_resp * c_raw_i
        denom_w = float(np.sum(w_resp) * J * (J - 1.0) * (D_bar_w * (1.0 - D_bar_w)) ** 2)
        sig2_w = float(np.sum(z_w) / denom_w)
        is_neg = bool(sig2_w < 0.0)
        sig_w = float(np.sqrt(max(sig2_w, 0.0)))
        z_bar = float(np.mean(z_w))
        s_z = sample_sd(z_w)
        T_w, p_norm, p_t = studentize_one_sided(
            numerator=float(np.sqrt(N) * z_bar),
            se=s_z,
            n_respondents=N,
            flags=flags,
            zero_se_flag="zero_se",
        )
        p_primary = p_t if use_t else p_norm

    return WeightedResult(
        N=N,
        J=J,
        n_S=n_S,
        W1=W1,
        W0=W0,
        W_tot=W_tot,
        D_bar_w=D_bar_w,
        S_DD_w=S_DD_w,
        alpha=af,
        inference=resolved_inf,
        tau_hat_w=tau_w,
        V_hc0_w=V_hc0_w,
        V_cr0_w=V_cr0_w,
        V_hc2_w=V_hc2_w,
        C_w=C_w,
        V_w_pi=V_w_pi,
        V_sharp_w_pi=V_sharp_w_pi,
        se_hc2_w=se_hc2_w,
        se_cr0_w=se_cr0_w,
        se_w_pi=se_w_pi,
        se_sharp_w_pi=se_sharp_w_pi,
        ci_w_pi=ci_w_pi,
        ci_sharp_w_pi=ci_sharp_w_pi,
        sigma_tau_sq_w=sig2_w,
        sigma_tau_w=sig_w,
        is_negative=is_neg,
        T_w=T_w,
        p_value_w=p_primary,
        p_value_w_norm=p_norm,
        p_value_w_t=p_t,
        warnings=tuple(flags),
    )


# ---------------------------------------------------------------------------
# Section 3 (Task 7): First-Order Interactive Carryover Diagnostic
# ---------------------------------------------------------------------------


def diagnose_carryover(
    df: pd.DataFrame,
    *,
    respondent: str = "respondent",
    round: str = "round",
    treatment: str = "treatment",
    outcome: str = "outcome",
    drop_round1: bool = True,
    alpha: float = 0.05,
    inference: InferenceMode = "normal",
    attributes: Sequence[str] | None = None,
    reference_levels: Mapping[str, Any] | None = None,
    pre_encoded: bool = False,
    forced_choice: bool = False,
    task: str = "task",
    profile: str = "profile",
    task_order: str | None = None,
    weight: str | None = None,
    profile_ipw: str | None = None,
    allow_unbalanced: bool = False,
    allow_incomplete_tasks: bool = False,
) -> CarryoverResult | MultiAttributeCarryoverResult:
    """Lag-stratified diagnostic test for first-order interactive carryover.

    Implements Section 3 of ``theory/spec.md`` for balanced ordered rounds
    ``j = 1, ..., J``, comparing adjacent (``|j - k| = 1``) vs. non-adjacent
    (``|j - k| >= 2``) cross-product heterogeneity estimates (returning
    :class:`CarryoverResult`), and extends seamlessly to multi-attribute
    factorial, forced-choice (``forced_choice=True``), weighted, and
    unbalanced ordered designs (returning :class:`MultiAttributeCarryoverResult`).

    Requires ``J >= 4`` when ``drop_round1=True`` (so ``J' = J - 1 >= 3``) or
    ``J >= 3`` when ``drop_round1=False``.
    """
    use_multi = (
        (attributes is not None)
        or forced_choice
        or (weight is not None)
        or (profile_ipw is not None)
        or (task_order is not None)
        or allow_unbalanced
    )
    if use_multi:
        return _diagnose_multi_carryover(
            df,
            respondent=respondent,
            round_col=round,
            treatment=treatment if attributes is None else None,
            attributes=attributes,
            reference_levels=reference_levels,
            pre_encoded=pre_encoded,
            outcome=outcome,
            forced_choice=forced_choice,
            task=task,
            profile=profile,
            task_order=task_order,
            weight=weight,
            profile_ipw=profile_ipw,
            drop_round1=drop_round1,
            alpha=alpha,
            inference=inference,
            allow_unbalanced=allow_unbalanced,
            allow_incomplete_tasks=allow_incomplete_tasks,
        )

    af = validate_alpha(alpha)
    inf_mode = validate_inference_mode(inference)
    check_dataframe_columns(df, (respondent, round, treatment, outcome))
    check_unique_keys(df, (respondent, round))

    resp_codes, round_pos, N, J, _ = check_balanced_rounds(
        df, respondent, round, require_consecutive_int=True
    )
    min_J = 4 if drop_round1 else 3
    if J < min_J:
        raise ValueError(
            f"Carryover diagnostic with drop_round1={drop_round1} requires J >= {min_J}, got J = {J}."
        )

    D_all = coerce_binary_treatment(df[treatment], treatment)
    Y_all = coerce_float64_finite(df[outcome], outcome)

    resolved_inf = resolve_inference_mode(inf_mode, N)
    use_t = resolved_inf == "t"
    flags: list[str] = []
    nan = float("nan")

    # Reshape into (N, J) matrices ordered by round_pos
    D_mat = np.empty((N, J), dtype=np.float64)
    Y_mat = np.empty((N, J), dtype=np.float64)
    D_mat[resp_codes, round_pos] = D_all
    Y_mat[resp_codes, round_pos] = Y_all

    start_col = 1 if drop_round1 else 0
    D_sub = D_mat[:, start_col:]
    Y_sub = Y_mat[:, start_col:]
    J_prime = J - start_col
    P_adj = 2 * (J_prime - 1)
    P_nonadj = (J_prime - 1) * (J_prime - 2)

    n_sub = N * J_prime
    N1_sub = int(np.sum(D_sub == 1.0))
    N0_sub = n_sub - N1_sub

    if N < 2 or N1_sub < 1 or N0_sub < 1:
        if N < 2:
            flags.append("insufficient_respondents")
        if N1_sub < 1 or N0_sub < 1:
            flags.append("degeneracy_E1")
        return CarryoverResult(
            N=N,
            J_total=J,
            J_used=J_prime,
            drop_round1=drop_round1,
            P_adj=P_adj,
            P_nonadj=P_nonadj,
            alpha=af,
            inference=resolved_inf,
            sigma_tau_sq_adj=nan,
            sigma_tau_sq_nonadj=nan,
            sigma_tau_nonadj=nan,
            delta_lag_mean=nan,
            delta_lag_sd=nan,
            T_carry=nan,
            p_value_carry=nan,
            p_value_carry_norm=nan,
            p_value_carry_t=nan,
            reject_no_carryover=False,
            warnings=tuple(flags),
        )

    D_bar_p = float(N1_sub / n_sub)
    v_p = (D_bar_p * (1.0 - D_bar_p)) ** 2
    mask1 = D_sub == 1.0
    Y1_p = float(np.mean(Y_sub[mask1]))
    Y0_p = float(np.mean(Y_sub[~mask1]))

    e_sub = Y_sub - np.where(mask1, Y1_p, Y0_p)
    u_sub = (D_sub - D_bar_p) * e_sub  # shape (N, J')

    c_adj = 2.0 * np.sum(u_sub[:, :-1] * u_sub[:, 1:], axis=1)
    u_row_sum = np.sum(u_sub, axis=1)
    u_row_sq_sum = np.sum(u_sub * u_sub, axis=1)
    c_nonadj = u_row_sum * u_row_sum - u_row_sq_sum - c_adj

    sig2_adj_i = c_adj / (P_adj * v_p)
    sig2_nonadj_i = c_nonadj / (P_nonadj * v_p)

    sig2_adj = float(np.mean(sig2_adj_i))
    sig2_nonadj = float(np.mean(sig2_nonadj_i))
    sig_nonadj = float(np.sqrt(max(sig2_nonadj, 0.0)))

    delta_i = sig2_adj_i - sig2_nonadj_i
    delta_mean = float(np.mean(delta_i))
    delta_sd = sample_sd(delta_i)

    T_carry, p_norm, p_t = studentize_two_sided(
        numerator=float(np.sqrt(N) * delta_mean),
        se=delta_sd,
        n_respondents=N,
        flags=flags,
        zero_se_flag="zero_se",
    )
    p_primary = p_t if use_t else p_norm
    reject = bool(np.isfinite(p_primary) and p_primary < af)

    return CarryoverResult(
        N=N,
        J_total=J,
        J_used=J_prime,
        drop_round1=drop_round1,
        P_adj=P_adj,
        P_nonadj=P_nonadj,
        alpha=af,
        inference=resolved_inf,
        sigma_tau_sq_adj=sig2_adj,
        sigma_tau_sq_nonadj=sig2_nonadj,
        sigma_tau_nonadj=sig_nonadj,
        delta_lag_mean=delta_mean,
        delta_lag_sd=delta_sd,
        T_carry=T_carry,
        p_value_carry=p_primary,
        p_value_carry_norm=p_norm,
        p_value_carry_t=p_t,
        reject_no_carryover=reject,
        warnings=tuple(flags),
    )
