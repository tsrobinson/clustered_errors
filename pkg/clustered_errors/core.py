"""Core two-arm repeated-measures variance gap estimators, intervals, and tests.

Implements Section 1 (Claims C1-C4) of theory/spec.md (v1.2).
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from .results import CoreResult
from .validation import (
    InferenceMode,
    check_dataframe_columns,
    check_unique_keys,
    coerce_binary_treatment,
    coerce_float64_finite,
    compute_ci,
    factorize_ids,
    resolve_inference_mode,
    safe_sqrt,
    sample_sd,
    sd_ci_from_var_ci,
    studentize_one_sided,
    validate_alpha,
    validate_inference_mode,
    validate_q,
)


def estimate_two_arm(
    df: pd.DataFrame,
    *,
    respondent: str = "respondent",
    round: str = "round",
    treatment: str = "treatment",
    outcome: str = "outcome",
    q: float = 0.0,
    alpha: float = 0.05,
    inference: InferenceMode = "normal",
) -> CoreResult:
    """Estimate treatment effect, target-population variances, and effect heterogeneity.

    Implements Section 1 (Claims C1-C4) of ``theory/spec.md`` for binary
    round-level treatment assignment under equal or unequal rounds ``J_i >= 1``.

    Parameters
    ----------
    df : pd.DataFrame
        Long-format table with one row per ``(respondent, round)``.
    respondent : str, default "respondent"
        Column identifying respondent ``i``.
    round : str, default "round"
        Column identifying round ``j`` within respondent ``i``.
    treatment : str, default "treatment"
        Binary treatment indicator column taking values in ``{0, 1}``.
    outcome : str, default "outcome"
        Numeric outcome column ``Y_ij``.
    q : float, default 0.0
        Sampled respondent share ``q = N / M`` in ``[0, 1]`` (``0`` for PATE,
        ``1`` for SATE).
    alpha : float, default 0.05
        Significance level in ``(0, 1)`` for two-sided ``(1 - alpha)`` CIs.
    inference : {"normal", "t", "auto"}, default "normal"
        Primary reference distribution for CIs and p-values (``"auto"`` uses
        ``t_{N-1}`` for ``N <= 100`` and standard normal for ``N > 100``).

    Returns
    -------
    CoreResult
        Structured dataclass holding point estimates, HC0/HC2/CR0 variances,
        gap ``C``, sharpening term ``C_sharp``, C2/C3/linear variances at ``q``,
        signed ``sigma_tau_sq_hat``, simple and influence-function heterogeneity
        tests, CIs, and structured warning flags.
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
    J_min = int(J_i.min())
    J_max = int(J_i.max())
    is_balanced = bool(J_min == J_max)
    P_i = J_i * (J_i - 1)
    P_S = int(np.sum(P_i))

    N1 = int(np.sum(D == 1.0))
    N0 = n_S - N1
    D_bar = float(N1 / n_S)
    S_DD = float((N1 * N0) / n_S)

    resolved_inf = resolve_inference_mode(inf_mode, N)
    flags: list[str] = []
    nan = float("nan")
    nan_ci = (nan, nan)

    # Event E1: N1 >= 1 and N0 >= 1
    if N1 < 1 or N0 < 1:
        flags.append("degeneracy_E1")
        return CoreResult(
            N=N,
            n_S=n_S,
            P_S=P_S,
            N1=N1,
            N0=N0,
            J_min=J_min,
            J_max=J_max,
            is_balanced=is_balanced,
            D_bar=D_bar,
            S_DD=S_DD,
            Y1_bar=nan,
            Y0_bar=nan,
            tau_hat=nan,
            V_hc0=nan,
            V_cr0=nan,
            V_hc2=nan,
            C=nan,
            C_sharp=nan,
            q=qf,
            alpha=af,
            inference=resolved_inf,
            V_q=nan,
            V_sharp_q=nan,
            V_lin_q=nan,
            se_hc2=nan,
            se_cr0=nan,
            se_q=nan,
            se_sharp_q=nan,
            se_lin_q=nan,
            ci_q=nan_ci,
            ci_sharp_q=nan_ci,
            ci_lin_q=nan_ci,
            ci_hc2=nan_ci,
            ci_cr0=nan_ci,
            ci_q_norm=nan_ci,
            ci_q_t=nan_ci,
            ci_sharp_q_norm=nan_ci,
            ci_sharp_q_t=nan_ci,
            ci_lin_q_norm=nan_ci,
            ci_lin_q_t=nan_ci,
            sigma_tau_sq_hat=nan,
            sigma_tau_hat=nan,
            is_negative=False,
            c_bar=nan,
            s_c=nan,
            se_sigma_tau_sq_naive=nan,
            T=nan,
            p_value=nan,
            p_value_norm=nan,
            p_value_t=nan,
            kappa_un=nan,
            Gamma_D=nan,
            gamma_D=nan,
            G1=nan,
            G0=nan,
            s_psi=nan,
            se_sigma_tau_sq_if=nan,
            T_if=nan,
            p_value_if=nan,
            p_value_if_norm=nan,
            p_value_if_t=nan,
            ci_sigma_tau_sq=nan_ci,
            ci_sigma_tau=nan_ci,
            ci_sigma_tau_sq_norm=nan_ci,
            ci_sigma_tau_norm=nan_ci,
            ci_sigma_tau_sq_t=nan_ci,
            ci_sigma_tau_t=nan_ci,
            warnings=tuple(flags),
        )

    # Section 1.1: Point estimate, arm-mean residuals, and scores
    mask1 = D == 1.0
    mask0 = ~mask1
    Y1 = Y[mask1]
    Y0 = Y[mask0]
    Y1_bar = float(np.mean(Y1))
    Y0_bar = float(np.mean(Y0))
    tau_hat = float(Y1_bar - Y0_bar)

    e_hat = Y - np.where(mask1, Y1_bar, Y0_bar)
    u = (D - D_bar) * e_hat

    U_i = np.bincount(resp_codes, weights=u, minlength=N)
    sum_u2_i = np.bincount(resp_codes, weights=u * u, minlength=N)
    c_i = U_i * U_i - sum_u2_i
    c_i[J_i == 1] = 0.0

    # Section 1.2: HC0, CR0, C, and HC2
    inv_S_DD2 = 1.0 / (S_DD * S_DD)
    V_hc0 = float(np.sum(sum_u2_i) * inv_S_DD2)
    V_cr0 = float(np.dot(U_i, U_i) * inv_S_DD2)
    C = float(np.sum(c_i) * inv_S_DD2)

    if abs((V_cr0 - V_hc0) - C) > 1e-12 * max(1.0, V_cr0):
        flags.append("numerical_C_identity_drift")

    # Respondent-scaled sharpening term C_sharp (Section 1.3(2))
    if P_S > 0:
        multi = J_i >= 2
        C_sharp = float(np.sum(c_i[multi] / (J_i[multi] - 1.0)) * inv_S_DD2)
    else:
        C_sharp = 0.0

    # Event E2: N1 >= 2 and N0 >= 2 for HC2 and V(q) estimators
    if N1 < 2 or N0 < 2:
        flags.append("degeneracy_E2")
        V_hc2 = nan
        V_q = nan
        V_sharp_q = nan
        V_lin_q = nan
    else:
        d1 = Y1 - Y1_bar
        d0 = Y0 - Y0_bar
        s1_sq = float(np.dot(d1, d1) / (N1 - 1))
        s0_sq = float(np.dot(d0, d0) / (N0 - 1))
        V_hc2 = float(s1_sq / N1 + s0_sq / N0)
        V_q = float(V_hc2 + (1.0 - qf) * C)
        V_sharp_q = float(V_q - qf * max(C_sharp, 0.0))
        V_lin_q = float(V_q - qf * C_sharp)

    se_hc2 = safe_sqrt(V_hc2)
    se_cr0 = safe_sqrt(V_cr0)
    se_q = safe_sqrt(V_q)
    se_sharp_q = safe_sqrt(V_sharp_q)
    se_lin_q = safe_sqrt(V_lin_q)

    ci_q_norm, ci_q_t = compute_ci(tau_hat, se_q, af, N)
    ci_sharp_q_norm, ci_sharp_q_t = compute_ci(tau_hat, se_sharp_q, af, N)
    ci_lin_q_norm, ci_lin_q_t = compute_ci(tau_hat, se_lin_q, af, N)
    ci_hc2_norm, ci_hc2_t = compute_ci(tau_hat, se_hc2, af, N)
    ci_cr0_norm, ci_cr0_t = compute_ci(tau_hat, se_cr0, af, N)

    use_t = resolved_inf == "t"
    ci_q = ci_q_t if use_t else ci_q_norm
    ci_sharp_q = ci_sharp_q_t if use_t else ci_sharp_q_norm
    ci_lin_q = ci_lin_q_t if use_t else ci_lin_q_norm
    ci_hc2 = ci_hc2_t if use_t else ci_hc2_norm
    ci_cr0 = ci_cr0_t if use_t else ci_cr0_norm

    # Section 1.4: Heterogeneity estimation, simple test, and influence-function inference
    if N < 2 or P_S <= 0:
        if N < 2:
            flags.append("insufficient_respondents")
        if P_S <= 0:
            flags.append("no_repeated_rounds")
        sigma_tau_sq_hat = nan
        sigma_tau_hat = nan
        is_negative = False
        c_bar = float(np.mean(c_i)) if N >= 1 else nan
        s_c = nan
        se_sigma_tau_sq_naive = nan
        T_simple = nan
        p_norm = nan
        p_t = nan
        p_primary = nan
        kappa_un = nan
        Gamma_D = nan
        gamma_D = nan
        G1 = nan
        G0 = nan
        s_psi = nan
        se_sigma_tau_sq_if = nan
        T_if = nan
        p_if_norm = nan
        p_if_t = nan
        p_if_primary = nan
        ci_sig2_norm = nan_ci
        ci_sig2_t = nan_ci
        ci_sig2 = nan_ci
        ci_sig_norm = nan_ci
        ci_sig_t = nan_ci
        ci_sig = nan_ci
    else:
        v_D = (D_bar * (1.0 - D_bar)) ** 2
        sigma_tau_sq_hat = float((n_S * n_S / P_S) * C)
        is_negative = bool(sigma_tau_sq_hat < 0.0)
        sigma_tau_hat = float(np.sqrt(max(sigma_tau_sq_hat, 0.0)))

        # Section 1.4(2): Baseline simple heterogeneity test T and naive SE
        c_bar = float(np.mean(c_i))
        s_c = sample_sd(c_i)
        se_sigma_tau_sq_naive = float(np.sqrt(N) * s_c / (P_S * v_D))
        T_simple, p_norm, p_t = studentize_one_sided(
            numerator=float(np.sqrt(N) * c_bar),
            se=s_c,
            n_respondents=N,
            flags=flags,
            zero_se_flag="zero_se",
        )
        p_primary = p_t if use_t else p_norm

        # Section 1.4(3): Full empirical influence function (equal and unequal J_i)
        P_i_f = P_i.astype(np.float64)
        J_i_f = J_i.astype(np.float64)
        P_bar = float(P_S / N)
        K_i = np.bincount(resp_codes, weights=D, minlength=N)
        D_bar_i = K_i / J_i_f

        sum_e_i = np.bincount(resp_codes, weights=e_hat, minlength=N)
        sum_eu_i = np.bincount(resp_codes, weights=e_hat * u, minlength=N)
        sum_De_i = np.bincount(resp_codes, weights=D * e_hat, minlength=N)
        sum_1mDe_i = np.bincount(resp_codes, weights=(1.0 - D) * e_hat, minlength=N)

        kappa_un = float(P_bar * v_D)
        Gamma_D = float((-2.0 / N) * np.sum(sum_e_i * U_i - sum_eu_i))
        gamma_D = float(
            Gamma_D / kappa_un
            - (2.0 * (1.0 - 2.0 * D_bar) / (D_bar * (1.0 - D_bar))) * sigma_tau_sq_hat
        )
        G1 = float((-2.0 * (1.0 - D_bar) / N) * np.dot(K_i, U_i))
        G0 = float((2.0 * D_bar / N) * np.dot(J_i_f - K_i, U_i))

        psi_i = (
            c_i / kappa_un
            - ((P_i_f - P_bar) / P_bar) * sigma_tau_sq_hat
            + gamma_D * (J_i_f * (D_bar_i - D_bar) / (n_S / N))
            + (G1 / kappa_un) * (N / N1) * sum_De_i
            + (G0 / kappa_un) * (N / N0) * sum_1mDe_i
        )

        s_psi = sample_sd(psi_i)
        se_sigma_tau_sq_if = float(s_psi / np.sqrt(N))
        T_if, p_if_norm, p_if_t = studentize_one_sided(
            numerator=sigma_tau_sq_hat,
            se=se_sigma_tau_sq_if,
            n_respondents=N,
            flags=flags,
            zero_se_flag="zero_se",
        )
        p_if_primary = p_if_t if use_t else p_if_norm

        ci_sig2_norm, ci_sig2_t = compute_ci(sigma_tau_sq_hat, se_sigma_tau_sq_if, af, N)
        ci_sig2 = ci_sig2_t if use_t else ci_sig2_norm
        ci_sig_norm = sd_ci_from_var_ci(ci_sig2_norm)
        ci_sig_t = sd_ci_from_var_ci(ci_sig2_t)
        ci_sig = ci_sig_t if use_t else ci_sig_norm

    return CoreResult(
        N=N,
        n_S=n_S,
        P_S=P_S,
        N1=N1,
        N0=N0,
        J_min=J_min,
        J_max=J_max,
        is_balanced=is_balanced,
        D_bar=D_bar,
        S_DD=S_DD,
        Y1_bar=Y1_bar,
        Y0_bar=Y0_bar,
        tau_hat=tau_hat,
        V_hc0=V_hc0,
        V_cr0=V_cr0,
        V_hc2=V_hc2,
        C=C,
        C_sharp=C_sharp,
        q=qf,
        alpha=af,
        inference=resolved_inf,
        V_q=V_q,
        V_sharp_q=V_sharp_q,
        V_lin_q=V_lin_q,
        se_hc2=se_hc2,
        se_cr0=se_cr0,
        se_q=se_q,
        se_sharp_q=se_sharp_q,
        se_lin_q=se_lin_q,
        ci_q=ci_q,
        ci_sharp_q=ci_sharp_q,
        ci_lin_q=ci_lin_q,
        ci_hc2=ci_hc2,
        ci_cr0=ci_cr0,
        ci_q_norm=ci_q_norm,
        ci_q_t=ci_q_t,
        ci_sharp_q_norm=ci_sharp_q_norm,
        ci_sharp_q_t=ci_sharp_q_t,
        ci_lin_q_norm=ci_lin_q_norm,
        ci_lin_q_t=ci_lin_q_t,
        sigma_tau_sq_hat=sigma_tau_sq_hat,
        sigma_tau_hat=sigma_tau_hat,
        is_negative=is_negative,
        c_bar=c_bar,
        s_c=s_c,
        se_sigma_tau_sq_naive=se_sigma_tau_sq_naive,
        T=T_simple,
        p_value=p_primary,
        p_value_norm=p_norm,
        p_value_t=p_t,
        kappa_un=kappa_un,
        Gamma_D=Gamma_D,
        gamma_D=gamma_D,
        G1=G1,
        G0=G0,
        s_psi=s_psi,
        se_sigma_tau_sq_if=se_sigma_tau_sq_if,
        T_if=T_if,
        p_value_if=p_if_primary,
        p_value_if_norm=p_if_norm,
        p_value_if_t=p_if_t,
        ci_sigma_tau_sq=ci_sig2,
        ci_sigma_tau=ci_sig,
        ci_sigma_tau_sq_norm=ci_sig2_norm,
        ci_sigma_tau_norm=ci_sig_norm,
        ci_sigma_tau_sq_t=ci_sig2_t,
        ci_sigma_tau_t=ci_sig_t,
        warnings=tuple(flags),
    )


def estimate_pate(
    df: pd.DataFrame,
    *,
    respondent: str = "respondent",
    round: str = "round",
    treatment: str = "treatment",
    outcome: str = "outcome",
    alpha: float = 0.05,
    inference: InferenceMode = "normal",
) -> CoreResult:
    """Convenience preset for the PATE target (q = 0)."""
    return estimate_two_arm(
        df,
        respondent=respondent,
        round=round,
        treatment=treatment,
        outcome=outcome,
        q=0.0,
        alpha=alpha,
        inference=inference,
    )


def estimate_sate(
    df: pd.DataFrame,
    *,
    respondent: str = "respondent",
    round: str = "round",
    treatment: str = "treatment",
    outcome: str = "outcome",
    alpha: float = 0.05,
    inference: InferenceMode = "normal",
) -> CoreResult:
    """Convenience preset for the SATE target (q = 1)."""
    return estimate_two_arm(
        df,
        respondent=respondent,
        round=round,
        treatment=treatment,
        outcome=outcome,
        q=1.0,
        alpha=alpha,
        inference=inference,
    )
