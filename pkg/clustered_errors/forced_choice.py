"""Forced-choice K-profile cross-task estimators and composite routes.

Implements Section 2.2 (Extension 6b) of theory/spec.md (v1.2) plus the
pre-registered composite routes in audit/analysis_plan.md:
- Respondent survey weights with linear-weighted Hajek heterogeneity (§2.5(2))
- Profile-level IPW WLS (§2.4(2))
- Stratum-conditional combined-score estimation (§2.4(3))
- Per-attribute no-tie profile m_l / (m_l - 1) scaling (§2.3(5), §5.1(3))
- Additive and Lin-interacted pre-treatment covariates (§2.1(3), §6.2(2))
"""

from __future__ import annotations

from typing import Any, Literal, Mapping, Sequence

import numpy as np
import pandas as pd

from .factorial import _resolve_stratum_weights, _solve_wls_bread
from .results import ForcedChoiceResult
from .validation import (
    InferenceMode,
    augment_design_with_covariates,
    build_reference_dummy_matrix_meta,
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
    validate_alpha,
    validate_inference_mode,
    validate_q,
    validate_respondent_constant_positive,
    validate_respondent_constant_prob,
)

NoTieTarget = Literal["amce", "profile_diff"]


def scale_no_tie_profile_diff(
    value: float | np.ndarray,
    n_levels: int,
    *,
    is_variance: bool = False,
) -> float | np.ndarray:
    """Scale a K=2 task-difference estimate (or variance) by m_l / (m_l - 1).

    In a K=2 paired forced-choice conjoint where attribute l has m_l >= 2
    uniformly randomized levels constrained to differ across the two profiles
    (A_{i,t,1}^{(l)} != A_{i,t,2}^{(l)}), the stacked-profile AMCE equals
    ``f_l = m_l / (m_l - 1)`` times the raw profile-difference slope (and
    variances / ``sigma_tau^2`` scale by ``f_l^2``).
    """
    if isinstance(n_levels, bool) or not isinstance(n_levels, (int, np.integer)) or int(n_levels) < 2:
        raise ValueError(f"n_levels must be an integer >= 2, got {n_levels!r}.")
    factor = float(n_levels) / float(n_levels - 1)
    mult = factor * factor if is_variance else factor
    if isinstance(value, np.ndarray):
        return value * mult
    return float(value) * mult


def _detect_zero_tie_attributes(
    df: pd.DataFrame,
    task_codes: np.ndarray,
    profiles_per_task: np.ndarray,
    attr_cols: Sequence[str],
) -> list[str]:
    """Identify attributes with strictly zero within-task ties across all K=2 tasks."""
    pair_mask = profiles_per_task[task_codes] == 2
    if not np.any(pair_mask):
        return []
    sub_codes = task_codes[pair_mask]
    order = np.argsort(sub_codes, kind="mergesort")
    idx_global = np.flatnonzero(pair_mask)[order]
    idx_p1 = idx_global[0::2]
    idx_p2 = idx_global[1::2]
    zero_tie: list[str] = []
    for col in attr_cols:
        vals = df[col].to_numpy()
        if np.all(vals[idx_p1] != vals[idx_p2]):
            zero_tie.append(col)
    return zero_tie


def _resolve_no_tie_factors(
    no_tie_profiles: bool | Sequence[str] | Mapping[str, int],
    *,
    df: pd.DataFrame,
    task_codes: np.ndarray,
    profiles_per_task: np.ndarray,
    K: int,
    attr_cols: Sequence[str],
    term_to_attr: Mapping[str, str],
    attr_n_levels: Mapping[str, int],
    flags: list[str],
) -> tuple[bool, dict[str, float]]:
    """Return (is_active, {term: m_l / (m_l - 1)}) for no_tie_profiles scaling."""
    if no_tie_profiles is False:
        return False, {}

    if isinstance(no_tie_profiles, str):
        raise ValueError(
            "no_tie_profiles must be a bool, sequence of attribute names, or mapping {attr: m_l}; "
            f"got bare string {no_tie_profiles!r}."
        )

    attr_set = set(attr_cols)
    attr_factors: dict[str, float] = {a: 1.0 for a in attr_cols}

    if no_tie_profiles is True:
        if K != 2:
            flags.append("no_tie_scaling_requires_K_equals_2")
            return True, {term: 1.0 for term in term_to_attr}
        zero_tie_attrs = _detect_zero_tie_attributes(df, task_codes, profiles_per_task, attr_cols)
        for a in zero_tie_attrs:
            m_l = attr_n_levels[a]
            if m_l >= 2:
                attr_factors[a] = float(m_l) / float(m_l - 1)
    elif isinstance(no_tie_profiles, Mapping):
        unknown = set(no_tie_profiles.keys()) - attr_set
        if unknown:
            raise ValueError(
                f"no_tie_profiles specified unknown attribute(s): {sorted(unknown)}."
            )
        if K != 2:
            flags.append("no_tie_scaling_requires_K_equals_2")
        for a, m_val in no_tie_profiles.items():
            if isinstance(m_val, bool) or not isinstance(m_val, (int, np.integer)) or int(m_val) < 2:
                raise ValueError(
                    f"no_tie_profiles level count for {a!r} must be an integer >= 2, got {m_val!r}."
                )
            attr_factors[a] = float(m_val) / float(int(m_val) - 1)
    else:
        spec_list = list(no_tie_profiles)
        unknown = set(spec_list) - attr_set
        if unknown:
            raise ValueError(
                f"no_tie_profiles specified unknown attribute(s): {sorted(unknown)}."
            )
        if K != 2:
            flags.append("no_tie_scaling_requires_K_equals_2")
        for a in spec_list:
            m_l = attr_n_levels[a]
            if m_l < 2:
                raise ValueError(f"Attribute {a!r} must have at least 2 levels for no-tie scaling.")
            attr_factors[a] = float(m_l) / float(m_l - 1)

    term_factors = {term: attr_factors.get(attr, 1.0) for term, attr in term_to_attr.items()}
    return True, term_factors


def estimate_forced_choice(
    df: pd.DataFrame,
    *,
    respondent: str = "respondent",
    task: str = "task",
    profile: str = "profile",
    outcome: str = "outcome",
    treatment: str | None = None,
    attributes: Sequence[str] | None = None,
    reference_levels: Mapping[str, Any] | None = None,
    pre_encoded: bool = False,
    weight: str | None = None,
    inclusion_prob: str | None = None,
    profile_ipw: str | None = None,
    stratum: str | None = None,
    stratum_weights: Mapping[Any, float] | None = None,
    no_tie_profiles: bool | Sequence[str] | Mapping[str, int] = False,
    no_tie_target: NoTieTarget = "amce",
    covariates: Sequence[str] | None = None,
    lin: bool = False,
    categorical_covariates: Sequence[str] | None = None,
    covariate_reference_levels: Mapping[str, Any] | None = None,
    q: float | None = None,
    alpha: float = 0.05,
    inference: InferenceMode = "normal",
    include_diagnostic_naive: bool = False,
    allow_incomplete_tasks: bool = False,
) -> ForcedChoiceResult:
    """Forced-choice K-profile cross-task variance and heterogeneity estimator.

    Implements Section 2.2 of ``theory/spec.md`` for ``K >= 2`` profiles per
    choice task (equal or unequal tasks ``T_i >= 1`` per respondent), plus the
    pre-registered composite routes in ``audit/analysis_plan.md``:

    - Respondent survey weights (``weight``, optional ``inclusion_prob``) using
      linear respondent weights ``w_i`` (NEVER ``w_i^2``) for
      ``sigma_tau_task_sq_hat`` and ``T_cross``.
    - Profile-level IPW WLS (``profile_ipw``) for full-support non-uniform
      joint attribute randomization.
    - Stratum-conditional combined-score estimation (``stratum``, optional
      ``stratum_weights``) for restricted conjoints with prohibited combinations.
    - Per-attribute ``no_tie_profiles`` scaling by ``m_l / (m_l - 1)`` (with
      ``no_tie_target="amce"`` retaining stacked AMCE primary columns and
      reporting profile-difference counterparts, or ``no_tie_target="profile_diff"``
      rescaling primary estimates/SEs/variances to the independent-profile scale).
    - Additive (e.g. ``sample_stratum`` FE) and Lin-interacted respondent-level
      covariates (e.g. ``mod_<name>``) for residual heterogeneity estimation.

    Guardrail: NEVER uses naive profile-level ``C`` or profile-level ``V_HC2``
    as primary estimators. Optionally exposes diagnostic naive columns only when
    ``include_diagnostic_naive=True`` for benchmarking.
    """
    if inclusion_prob is not None and q is not None:
        raise ValueError("Specify at most one of 'inclusion_prob' or scalar 'q'.")
    if no_tie_target not in ("amce", "profile_diff"):
        raise ValueError(
            f"no_tie_target must be 'amce' or 'profile_diff', got {no_tie_target!r}."
        )
    if stratum_weights is not None and stratum is None:
        raise ValueError("stratum_weights requires 'stratum' to be specified.")

    qf = validate_q(0.0 if q is None else q)
    af = validate_alpha(alpha)
    inf_mode = validate_inference_mode(inference)

    if (treatment is None) == (attributes is None):
        raise ValueError("Specify exactly one of 'treatment' or 'attributes'.")

    req = [respondent, task, profile, outcome]
    if treatment is not None:
        req.append(treatment)
        attr_cols: list[str] = [treatment]
    else:
        assert attributes is not None
        req.extend(attributes)
        attr_cols = list(attributes)
    if weight is not None:
        req.append(weight)
    if inclusion_prob is not None:
        req.append(inclusion_prob)
    if profile_ipw is not None:
        req.append(profile_ipw)
    if stratum is not None:
        req.append(stratum)
    if covariates is not None:
        req.extend(covariates)

    check_dataframe_columns(df, req)
    check_unique_keys(df, (respondent, task, profile))

    Y = coerce_float64_finite(df[outcome], outcome)
    resp_codes, _ = factorize_ids(df[respondent])
    N = int(resp_codes.max()) + 1
    n_S = int(len(df))

    # Build unique (respondent, task) indices preserving order
    task_keys = pd.MultiIndex.from_arrays([df[respondent].to_numpy(), df[task].to_numpy()])
    task_codes, _ = pd.factorize(task_keys, sort=False)
    task_codes = task_codes.astype(np.int64, copy=False)
    n_T = int(task_codes.max()) + 1

    # Verify profiles per task
    profiles_per_task = np.bincount(task_codes, minlength=n_T)
    K_min = int(profiles_per_task.min())
    K_max = int(profiles_per_task.max())
    flags: list[str] = []
    if not allow_incomplete_tasks:
        if K_min != K_max or K_min < 2:
            raise ValueError(
                f"Forced-choice mode requires a constant number K >= 2 of profiles per (respondent, task); "
                f"observed profile counts range from {K_min} to {K_max}."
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

    # Map each task to its respondent
    task_resp = np.empty(n_T, dtype=np.int64)
    task_resp[task_codes] = resp_codes
    T_i = np.bincount(task_resp, minlength=N).astype(np.int64)
    J_i_prof = np.bincount(resp_codes, minlength=N).astype(np.int64)
    T_min = int(T_i.min())
    T_max = int(T_i.max())
    is_balanced = bool(T_min == T_max)
    P_T = int(np.sum(T_i * (T_i - 1)))

    # Validate weights and inclusion probabilities
    has_resp_weights = weight is not None
    w_resp_vec = np.ones(N, dtype=np.float64)
    if weight is not None:
        _, w_resp_vec = validate_respondent_constant_positive(df[weight], resp_codes, N, weight)
    w_resp_obs = w_resp_vec[resp_codes]
    w_resp_task = w_resp_vec[task_resp]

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

    # Diagnostic check for unit-sum outcomes within complete tasks
    complete_task_mask = profiles_per_task == K
    task_y_sum = np.bincount(task_codes, weights=Y, minlength=n_T)
    if np.any(complete_task_mask) and not np.allclose(task_y_sum[complete_task_mask], 1.0, atol=1e-8):
        flags.append("non_unit_task_outcome_sum")

    # Stratum-conditional vs joint OLS/WLS design & score calculation
    is_stratified = stratum is not None
    u_tilde_prof_raw: np.ndarray | None = None
    u_prof_w_for_naive: np.ndarray | None = None
    H_for_naive: np.ndarray | None = None
    h_prof_for_naive: np.ndarray | None = None
    v_hc2_naive_vec: np.ndarray | None = None

    if not is_stratified:
        if treatment is not None:
            D = coerce_binary_treatment(df[treatment], treatment)
            W = np.column_stack([np.ones(n_S, dtype=np.float64), D])
            base_names = [treatment]
            resolved_refs: dict[str, Any] = {}
            term_to_attr = {treatment: treatment}
            attr_n_levels = {treatment: 2}
        else:
            assert attributes is not None
            W, base_names, resolved_refs, term_to_attr, attr_n_levels = build_reference_dummy_matrix_meta(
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
                w_resp=w_resp_vec if has_resp_weights else None,
            )
            resolved_refs = {**resolved_refs, **cov_refs}

        no_tie_active, no_tie_factors = _resolve_no_tie_factors(
            no_tie_profiles,
            df=df,
            task_codes=task_codes,
            profiles_per_task=profiles_per_task,
            K=K,
            attr_cols=attr_cols,
            term_to_attr=term_to_attr,
            attr_n_levels=attr_n_levels,
            flags=flags,
        )

        p_dim = W.shape[1]
        K_X = p_dim - 1
        H, ok = _solve_wls_bread(W, w_tot)
        if not ok or H is None:
            flags.append("singular_design")
            return _build_nan_fc_result(
                N=N,
                n_T=n_T,
                n_S=n_S,
                P_T=P_T,
                K=K,
                T_min=T_min,
                T_max=T_max,
                is_balanced=is_balanced,
                q=qf,
                alpha=af,
                inference=resolved_inf,
                coef_names=coef_names,
                base_names=base_names,
                reference_levels=resolved_refs,
                p_dim=p_dim,
                K_X=K_X,
                include_diagnostic_naive=include_diagnostic_naive,
                flags=flags,
                respondent_weighted=has_resp_weights,
                weighted_ipw=profile_ipw is not None,
                stratum_conditional=False,
                no_tie_active=no_tie_active,
                no_tie_target=no_tie_target,
                no_tie_factors=no_tie_factors,
            )

        beta_hat = H @ (W.T @ (w_tot * Y))
        e_hat = Y - W @ beta_hat
        u_prof_raw = (w_ipw_vec * e_hat)[:, None] * W
        u_tilde_prof_raw = u_prof_raw @ H

        if include_diagnostic_naive:
            H_for_naive = H
            u_prof_w_for_naive = w_resp_obs[:, None] * u_prof_raw
            h_prof_for_naive = w_tot * np.sum((W @ H) * W, axis=1)
    else:
        assert stratum is not None
        strata_vals = df[stratum].to_numpy()
        omega_map = _resolve_stratum_weights(strata_vals, stratum_weights)
        in_r0_mask = np.isin(strata_vals, list(omega_map.keys()))
        r0_indices = np.flatnonzero(in_r0_mask)
        if r0_indices.size == 0:
            raise ValueError("No rows in df match any stratum key in stratum_weights.")

        df_r0 = df.iloc[r0_indices]
        if treatment is not None:
            D_r0 = coerce_binary_treatment(df_r0[treatment], treatment)
            W_r0 = np.column_stack([np.ones(len(df_r0), dtype=np.float64), D_r0])
            base_names = [treatment]
            resolved_refs = {}
            term_to_attr = {treatment: treatment}
            attr_n_levels = {treatment: 2}
        else:
            assert attributes is not None
            W_r0, base_names, resolved_refs, term_to_attr, attr_n_levels = build_reference_dummy_matrix_meta(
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

        no_tie_active, no_tie_factors = _resolve_no_tie_factors(
            no_tie_profiles,
            df=df,
            task_codes=task_codes,
            profiles_per_task=profiles_per_task,
            K=K,
            attr_cols=attr_cols,
            term_to_attr=term_to_attr,
            attr_n_levels=attr_n_levels,
            flags=flags,
        )

        p_dim = W_r0.shape[1]
        K_X = p_dim - 1
        strata_r0 = strata_vals[r0_indices]
        Y_r0 = Y[r0_indices]

        beta_hat = np.zeros(p_dim, dtype=np.float64)
        u_tilde_prof_raw = np.zeros((n_S, p_dim), dtype=np.float64)
        v_hc2_naive_strat = np.zeros(p_dim, dtype=np.float64)
        naive_lev_ok = True
        design_ok = True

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
            h_s = w_tot_s * np.sum((W_s @ H_s) * W_s, axis=1)
            if not np.all(h_s < 1.0 - 1e-12):
                naive_lev_ok = False
                if "stratum_leverage_one" not in flags:
                    flags.append("stratum_leverage_one")
            elif include_diagnostic_naive:
                u_tilde_w_s = w_resp_s[:, None] * u_tilde_raw_s
                v_hc2_naive_strat += (omega_s * omega_s) * np.sum(
                    (u_tilde_w_s * u_tilde_w_s) / (1.0 - h_s)[:, None], axis=0
                )

            beta_hat += omega_s * beta_s
            u_tilde_prof_raw[global_idx, :] = omega_s * u_tilde_raw_s

        if not design_ok:
            return _build_nan_fc_result(
                N=N,
                n_T=n_T,
                n_S=n_S,
                P_T=P_T,
                K=K,
                T_min=T_min,
                T_max=T_max,
                is_balanced=is_balanced,
                q=qf,
                alpha=af,
                inference=resolved_inf,
                coef_names=coef_names,
                base_names=base_names,
                reference_levels=resolved_refs,
                p_dim=p_dim,
                K_X=K_X,
                include_diagnostic_naive=include_diagnostic_naive,
                flags=flags,
                respondent_weighted=has_resp_weights,
                weighted_ipw=profile_ipw is not None,
                stratum_conditional=True,
                no_tie_active=no_tie_active,
                no_tie_target=no_tie_target,
                no_tie_factors=no_tie_factors,
            )

        if include_diagnostic_naive:
            v_hc2_naive_vec = v_hc2_naive_strat if naive_lev_ok else np.full(p_dim, nan, dtype=np.float64)

    assert u_tilde_prof_raw is not None

    # Aggregate transformed raw scores within each (respondent, task), then across tasks per respondent
    U_tilde_task_raw = np.zeros((n_T, p_dim), dtype=np.float64)
    np.add.at(U_tilde_task_raw, task_codes, u_tilde_prof_raw)
    U_tilde_task_w = w_resp_task[:, None] * U_tilde_task_raw

    U_tilde_resp_raw = np.zeros((N, p_dim), dtype=np.float64)
    np.add.at(U_tilde_resp_raw, task_resp, U_tilde_task_raw)
    U_tilde_resp_w = w_resp_vec[:, None] * U_tilde_resp_raw

    # Task-clustered base variance and cross-task gap C_cross
    V_cr0_task = U_tilde_task_w.T @ U_tilde_task_w
    V_cr0_resp = U_tilde_resp_w.T @ U_tilde_resp_w
    C_cross = V_cr0_resp - V_cr0_task

    if n_T < 2:
        flags.append("insufficient_tasks")
        V_task = np.full((p_dim, p_dim), nan, dtype=np.float64)
        V_fc_q_matrix = np.full((p_dim, p_dim), nan, dtype=np.float64)
    else:
        V_task = (n_T / (n_T - 1.0)) * V_cr0_task
        if pi_resp is None:
            V_fc_q_matrix = V_task + (1.0 - qf) * C_cross
        else:
            one_minus_pi_resp = 1.0 - pi_vec
            one_minus_pi_task = one_minus_pi_resp[task_resp]
            C_pi_mat = (
                (U_tilde_resp_w * one_minus_pi_resp[:, None]).T @ U_tilde_resp_w
                - (U_tilde_task_w * one_minus_pi_task[:, None]).T @ U_tilde_task_w
            )
            V_fc_q_matrix = V_task + C_pi_mat

    # Optional diagnostic naive profile-level quantities (NEVER used as primary)
    C_naive_diag: np.ndarray | None = None
    sig2_naive_arr: np.ndarray | None = None
    p_naive_arr: np.ndarray | None = None
    if include_diagnostic_naive:
        u_tilde_prof_w = w_resp_obs[:, None] * u_tilde_prof_raw
        V_hc0_prof = u_tilde_prof_w.T @ u_tilde_prof_w
        C_naive_diag = V_cr0_resp - V_hc0_prof

        if v_hc2_naive_vec is None:
            assert H_for_naive is not None and u_prof_w_for_naive is not None and h_prof_for_naive is not None
            if np.all(h_prof_for_naive < 1.0 - 1e-12):
                inv_1mh = 1.0 / (1.0 - h_prof_for_naive)
                meat_hc2_n = (u_prof_w_for_naive * inv_1mh[:, None]).T @ u_prof_w_for_naive
                v_hc2_naive_vec = np.diag(H_for_naive @ meat_hc2_n @ H_for_naive)
            else:
                v_hc2_naive_vec = np.full(p_dim, nan, dtype=np.float64)

        sum_uprof_raw2 = np.zeros((N, p_dim), dtype=np.float64)
        np.add.at(sum_uprof_raw2, resp_codes, u_tilde_prof_raw * u_tilde_prof_raw)
        c_i_prof_raw = U_tilde_resp_raw * U_tilde_resp_raw - sum_uprof_raw2
        c_i_prof_raw[J_i_prof == 1, :] = 0.0
        W_S = float(np.sum(w_resp_vec * J_i_prof.astype(np.float64)))
        P_S_w = float(np.sum(w_resp_vec * (J_i_prof * (J_i_prof - 1)).astype(np.float64)))
        sig2_naive_arr = np.full(p_dim, nan, dtype=np.float64)
        p_naive_arr = np.full(p_dim, nan, dtype=np.float64)
        if N >= 2 and P_S_w > 0.0:
            scale_naive = (W_S * W_S) / P_S_w
            for col_i in range(1, p_dim):
                z_n = w_resp_vec * c_i_prof_raw[:, col_i]
                sig2_naive_arr[col_i] = float(scale_naive * np.sum(z_n))
                s_zn = sample_sd(z_n)
                _, pn_norm, pn_t = studentize_one_sided(
                    numerator=float(np.sqrt(N) * np.mean(z_n)),
                    se=s_zn,
                    n_respondents=N,
                    flags=[],
                    zero_se_flag="zero_se_naive",
                )
                p_naive_arr[col_i] = pn_t if use_t else pn_norm

    # Respondent-scaled cross-task sharpening using T_i - 1 (NEVER K*T_i - 1)
    sum_utilde_task_raw2 = np.zeros((N, p_dim), dtype=np.float64)
    np.add.at(sum_utilde_task_raw2, task_resp, U_tilde_task_raw * U_tilde_task_raw)
    c_i_raw_cross = U_tilde_resp_raw * U_tilde_resp_raw - sum_utilde_task_raw2
    c_i_raw_cross[T_i == 1, :] = 0.0
    c_i_w_cross = (w_resp_vec * w_resp_vec)[:, None] * c_i_raw_cross

    # Cross-task heterogeneity estimator (linear respondent weights w_i, NEVER w_i^2)
    W_T = float(np.sum(w_resp_vec * T_i.astype(np.float64)))
    P_T_w = float(np.sum(w_resp_vec * (T_i * (T_i - 1)).astype(np.float64)))
    can_est_het = (N >= 2) and (P_T > 0) and (P_T_w > 0.0)
    if not can_est_het:
        if N < 2:
            flags.append("insufficient_respondents")
        if P_T <= 0:
            flags.append("no_repeated_tasks")
        Sigma_tau_task_hat = np.full((K_X, K_X), nan, dtype=np.float64)
        scale_het = nan
    else:
        scale_het = (W_T * W_T) / P_T_w
        if not has_resp_weights:
            Sigma_tau_task_hat = scale_het * C_cross[1:, 1:]
        else:
            C_lin_cross = (
                (U_tilde_resp_raw * w_resp_vec[:, None]).T @ U_tilde_resp_raw
                - (U_tilde_task_raw * w_resp_task[:, None]).T @ U_tilde_task_raw
            )
            Sigma_tau_task_hat = scale_het * C_lin_cross[1:, 1:]

    # Apply coordinate scaling if no_tie_profiles is active with no_tie_target == "profile_diff"
    coord_div = np.ones(p_dim, dtype=np.float64)
    if no_tie_active and no_tie_target == "profile_diff":
        for idx_k, name in enumerate(coef_names):
            coord_div[idx_k + 1] = no_tie_factors.get(name, 1.0)
        inv_div = 1.0 / coord_div
        beta_hat_out = beta_hat * inv_div
        scale_mat = np.outer(inv_div, inv_div)
        V_cr0_task_out = V_cr0_task * scale_mat
        V_task_out = V_task * scale_mat
        V_cr0_resp_out = V_cr0_resp * scale_mat
        C_cross_out = C_cross * scale_mat
        V_fc_q_matrix_out = V_fc_q_matrix * scale_mat
        Sigma_tau_task_hat_out = Sigma_tau_task_hat * np.outer(inv_div[1:], inv_div[1:])
        C_naive_diag_out = C_naive_diag * scale_mat if C_naive_diag is not None else None
    else:
        beta_hat_out = beta_hat
        V_cr0_task_out = V_cr0_task
        V_task_out = V_task
        V_cr0_resp_out = V_cr0_resp
        C_cross_out = C_cross
        V_fc_q_matrix_out = V_fc_q_matrix
        Sigma_tau_task_hat_out = Sigma_tau_task_hat
        C_naive_diag_out = C_naive_diag

    multi = T_i >= 2
    denom_t = (T_i[multi] - 1.0) if np.any(multi) else None

    rows: list[dict[str, Any]] = []
    for idx_k, name in enumerate(coef_names):
        col = idx_k + 1
        f_nt = no_tie_factors.get(name, 1.0) if no_tie_active else 1.0
        div_lin = f_nt if (no_tie_active and no_tie_target == "profile_diff") else 1.0
        div_var = div_lin * div_lin

        est_amce = float(beta_hat[col])
        est = est_amce / div_lin
        v_cr0_task_k = float(V_cr0_task[col, col]) / div_var
        v_task_k = float(V_task[col, col]) / div_var
        v_cr0_resp_k = float(V_cr0_resp[col, col]) / div_var
        c_w_vec = c_i_w_cross[:, col] / div_var
        c_cross_k = float(np.sum(c_w_vec))

        if P_T > 0 and denom_t is not None:
            c_sharp_k = float(np.sum(c_w_vec[multi] / denom_t))
            c_sharp_pi_k = float(np.sum(pi_vec[multi] * c_w_vec[multi] / denom_t))
        else:
            c_sharp_k = 0.0
            c_sharp_pi_k = 0.0

        if n_T >= 2:
            if pi_resp is None:
                v_fc_q_k = float(v_task_k + (1.0 - qf) * c_cross_k)
                v_fc_sharp_k = float(v_fc_q_k - qf * max(c_sharp_k, 0.0))
                v_fc_lin_k = float(v_fc_q_k - qf * c_sharp_k)
            else:
                v_fc_q_k = float(v_task_k + np.sum((1.0 - pi_vec) * c_w_vec))
                v_fc_sharp_k = float(v_fc_q_k - max(c_sharp_pi_k, 0.0))
                v_fc_lin_k = float(v_fc_q_k - c_sharp_pi_k)
        else:
            v_fc_q_k = nan
            v_fc_sharp_k = nan
            v_fc_lin_k = nan

        se_task_k = safe_sqrt(v_task_k)
        se_cr0_resp_k = safe_sqrt(v_cr0_resp_k)
        se_fc_q_k = safe_sqrt(v_fc_q_k)
        se_fc_sharp_k = safe_sqrt(v_fc_sharp_k)

        ci_q_norm, ci_q_t = compute_ci(est, se_fc_q_k, af, N)
        ci_sh_norm, ci_sh_t = compute_ci(est, se_fc_sharp_k, af, N)
        ci_q_k = ci_q_t if use_t else ci_q_norm
        ci_sh_k = ci_sh_t if use_t else ci_sh_norm

        if can_est_het:
            z_vec = w_resp_vec * c_i_raw_cross[:, col]
            sig2_amce = float(scale_het * np.sum(z_vec))
            sig2_k = sig2_amce / div_var
            is_neg_k = bool(sig2_k < 0.0)
            sig_amce = float(np.sqrt(max(sig2_amce, 0.0)))
            sig_k = sig_amce / div_lin
            z_bar_k = float(np.mean(z_vec))
            s_z_k = sample_sd(z_vec)
            se_sig2_naive_k = float(scale_het * np.sqrt(N) * s_z_k) / div_var
            t_k, p_norm_k, p_t_k = studentize_one_sided(
                numerator=float(np.sqrt(N) * z_bar_k),
                se=s_z_k,
                n_respondents=N,
                flags=flags,
                zero_se_flag="zero_se",
            )
            p_k = p_t_k if use_t else p_norm_k
        else:
            sig2_amce = nan
            sig2_k = nan
            is_neg_k = False
            sig_amce = nan
            sig_k = nan
            se_sig2_naive_k = nan
            t_k = nan
            p_norm_k = nan
            p_t_k = nan
            p_k = nan

        row: dict[str, Any] = {
            "term": name,
            "estimate": est,
            "V_cr0_task": v_cr0_task_k,
            "V_task": v_task_k,
            "V_cr0_resp": v_cr0_resp_k,
            "C_cross": c_cross_k,
            "C_cross_sharp": c_sharp_k,
            "V_fc_q": v_fc_q_k,
            "V_fc_sharp_q": v_fc_sharp_k,
            "V_fc_lin_q": v_fc_lin_k,
            "se_task": se_task_k,
            "se_cr0_resp": se_cr0_resp_k,
            "se_fc_q": se_fc_q_k,
            "se_fc_sharp_q": se_fc_sharp_k,
            "ci_fc_q_low": ci_q_k[0],
            "ci_fc_q_high": ci_q_k[1],
            "ci_fc_sharp_q_low": ci_sh_k[0],
            "ci_fc_sharp_q_high": ci_sh_k[1],
            "sigma_tau_task_sq_hat": sig2_k,
            "sigma_tau_task_hat": sig_k,
            "is_negative": is_neg_k,
            "se_sigma_tau_task_sq_naive": se_sig2_naive_k,
            "T_cross": t_k,
            "p_value_cross": p_k,
            "p_value_cross_norm": p_norm_k,
            "p_value_cross_t": p_t_k,
        }
        if no_tie_active:
            row["no_tie_scale_factor"] = f_nt
            if no_tie_target == "amce":
                row["estimate_profile_diff"] = est_amce / f_nt
                row["sigma_tau_task_sq_profile_diff"] = sig2_amce / (f_nt * f_nt)
                row["sigma_tau_task_profile_diff"] = sig_amce / f_nt
            else:
                row["estimate_amce"] = est_amce
                row["sigma_tau_task_sq_amce"] = sig2_amce
                row["sigma_tau_task_amce"] = sig_amce
        if C_naive_diag_out is not None:
            row["C_naive_diagnostic"] = float(C_naive_diag_out[col, col])
            assert v_hc2_naive_vec is not None and sig2_naive_arr is not None and p_naive_arr is not None
            row["V_hc2_naive"] = float(v_hc2_naive_vec[col]) / div_var
            row["sigma_tau_sq_naive"] = float(sig2_naive_arr[col]) / div_var
            row["p_val_naive"] = float(p_naive_arr[col])
        rows.append(row)

    table = pd.DataFrame(rows).set_index("term")
    return ForcedChoiceResult(
        N=N,
        n_T=n_T,
        n_S=n_S,
        P_T=P_T,
        K=K,
        T_min=T_min,
        T_max=T_max,
        is_balanced=is_balanced,
        q=qf,
        alpha=af,
        inference=resolved_inf,
        coef_names=tuple(coef_names),
        reference_levels=resolved_refs,
        beta_hat=beta_hat_out,
        V_cr0_task=V_cr0_task_out,
        V_task=V_task_out,
        V_cr0_resp=V_cr0_resp_out,
        C_cross=C_cross_out,
        V_fc_q_matrix=V_fc_q_matrix_out,
        Sigma_tau_task_hat=Sigma_tau_task_hat_out,
        table=table,
        C_naive_diagnostic=C_naive_diag_out,
        warnings=tuple(flags),
        respondent_weighted=has_resp_weights,
        weighted_ipw=profile_ipw is not None,
        stratum_conditional=is_stratified,
        no_tie_scale_factors=no_tie_factors,
        attribute_terms=tuple(base_names),
    )


def _build_nan_fc_table(
    coef_names: Sequence[str],
    *,
    include_diagnostic_naive: bool = False,
    no_tie_active: bool = False,
    no_tie_target: NoTieTarget = "amce",
    no_tie_factors: Mapping[str, float] | None = None,
) -> pd.DataFrame:
    nan = float("nan")
    nt_map = no_tie_factors or {}
    rows = []
    for name in coef_names:
        row: dict[str, Any] = {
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
        if no_tie_active:
            row["no_tie_scale_factor"] = nt_map.get(name, 1.0)
            if no_tie_target == "amce":
                row["estimate_profile_diff"] = nan
                row["sigma_tau_task_sq_profile_diff"] = nan
                row["sigma_tau_task_profile_diff"] = nan
            else:
                row["estimate_amce"] = nan
                row["sigma_tau_task_sq_amce"] = nan
                row["sigma_tau_task_amce"] = nan
        if include_diagnostic_naive:
            row["C_naive_diagnostic"] = nan
            row["V_hc2_naive"] = nan
            row["sigma_tau_sq_naive"] = nan
            row["p_val_naive"] = nan
        rows.append(row)
    return pd.DataFrame(rows).set_index("term")


def _build_nan_fc_result(
    *,
    N: int,
    n_T: int,
    n_S: int,
    P_T: int,
    K: int,
    T_min: int,
    T_max: int,
    is_balanced: bool,
    q: float,
    alpha: float,
    inference: str,
    coef_names: list[str],
    base_names: list[str],
    reference_levels: dict[str, Any],
    p_dim: int,
    K_X: int,
    include_diagnostic_naive: bool,
    flags: list[str],
    respondent_weighted: bool,
    weighted_ipw: bool,
    stratum_conditional: bool,
    no_tie_active: bool,
    no_tie_target: NoTieTarget,
    no_tie_factors: dict[str, float],
) -> ForcedChoiceResult:
    nan = float("nan")
    nan_vec = np.full(p_dim, nan, dtype=np.float64)
    nan_mat = np.full((p_dim, p_dim), nan, dtype=np.float64)
    nan_sig = np.full((K_X, K_X), nan, dtype=np.float64)
    table = _build_nan_fc_table(
        coef_names,
        include_diagnostic_naive=include_diagnostic_naive,
        no_tie_active=no_tie_active,
        no_tie_target=no_tie_target,
        no_tie_factors=no_tie_factors,
    )
    return ForcedChoiceResult(
        N=N,
        n_T=n_T,
        n_S=n_S,
        P_T=P_T,
        K=K,
        T_min=T_min,
        T_max=T_max,
        is_balanced=is_balanced,
        q=q,
        alpha=alpha,
        inference=inference,
        coef_names=tuple(coef_names),
        reference_levels=reference_levels,
        beta_hat=nan_vec,
        V_cr0_task=nan_mat,
        V_task=nan_mat,
        V_cr0_resp=nan_mat,
        C_cross=nan_mat,
        V_fc_q_matrix=nan_mat,
        Sigma_tau_task_hat=nan_sig,
        table=table,
        C_naive_diagnostic=nan_mat if include_diagnostic_naive else None,
        warnings=tuple(flags),
        respondent_weighted=respondent_weighted,
        weighted_ipw=weighted_ipw,
        stratum_conditional=stratum_conditional,
        no_tie_scale_factors=no_tie_factors,
        attribute_terms=tuple(base_names),
    )
