"""Structured result containers for clustered_errors estimators."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import Any

import numpy as np
import pandas as pd

from .validation import compute_ci, resolve_inference_mode, safe_sqrt, validate_alpha, validate_q


@dataclass(frozen=True)
class CoreResult:
    """Result of Section 1 core two-arm repeated-measures estimation (Claims C1-C4)."""

    # Sample & design counts
    N: int
    n_S: int
    P_S: int
    N1: int
    N0: int
    J_min: int
    J_max: int
    is_balanced: bool
    D_bar: float
    S_DD: float
    Y1_bar: float
    Y0_bar: float

    # Point estimate & variance building blocks (C1)
    tau_hat: float
    V_hc0: float
    V_cr0: float
    V_hc2: float
    C: float
    C_sharp: float

    # Target-population variances & SEs at user q (C2, C3)
    q: float
    alpha: float
    inference: str
    V_q: float
    V_sharp_q: float
    V_lin_q: float
    se_hc2: float
    se_cr0: float
    se_q: float
    se_sharp_q: float
    se_lin_q: float

    # Confidence intervals for tau_hat (primary according to `inference`, plus norm and t)
    ci_q: tuple[float, float]
    ci_sharp_q: tuple[float, float]
    ci_lin_q: tuple[float, float]
    ci_hc2: tuple[float, float]
    ci_cr0: tuple[float, float]
    ci_q_norm: tuple[float, float]
    ci_q_t: tuple[float, float]
    ci_sharp_q_norm: tuple[float, float]
    ci_sharp_q_t: tuple[float, float]
    ci_lin_q_norm: tuple[float, float]
    ci_lin_q_t: tuple[float, float]

    # Heterogeneity point estimate & simple test (C4)
    sigma_tau_sq_hat: float
    sigma_tau_hat: float
    is_negative: bool
    c_bar: float
    s_c: float
    se_sigma_tau_sq_naive: float
    T: float
    p_value: float
    p_value_norm: float
    p_value_t: float

    # Influence-function SE, test, and CIs for sigma_tau^2 and sigma_tau (Section 1.4(3))
    kappa_un: float
    Gamma_D: float
    gamma_D: float
    G1: float
    G0: float
    s_psi: float
    se_sigma_tau_sq_if: float
    T_if: float
    p_value_if: float
    p_value_if_norm: float
    p_value_if_t: float
    ci_sigma_tau_sq: tuple[float, float]
    ci_sigma_tau: tuple[float, float]
    ci_sigma_tau_sq_norm: tuple[float, float]
    ci_sigma_tau_norm: tuple[float, float]
    ci_sigma_tau_sq_t: tuple[float, float]
    ci_sigma_tau_t: tuple[float, float]

    # Diagnostics
    warnings: tuple[str, ...] = field(default_factory=tuple)

    def variance_at(self, q: float, *, sharp: bool = False, linear: bool = False) -> float:
        """Evaluate V(q), V_sharp(q), or V_lin(q) at any q in [0, 1]."""
        qf = validate_q(q)
        if sharp and linear:
            raise ValueError("Specify at most one of sharp=True or linear=True.")
        if not np.isfinite(self.V_hc2) or not np.isfinite(self.C):
            return float("nan")
        v_c2 = float(self.V_hc2 + (1.0 - qf) * self.C)
        if linear:
            return float(v_c2 - qf * self.C_sharp)
        if sharp:
            return float(v_c2 - qf * max(self.C_sharp, 0.0))
        return v_c2

    def se_at(self, q: float, *, sharp: bool = False, linear: bool = False) -> float:
        """Evaluate standard error sqrt(V_*(q)) at any q in [0, 1]."""
        return safe_sqrt(self.variance_at(q, sharp=sharp, linear=linear))

    def ci_at(
        self,
        q: float,
        *,
        sharp: bool = False,
        linear: bool = False,
        alpha: float | None = None,
        inference: str | None = None,
    ) -> tuple[float, float]:
        """Evaluate (1 - alpha) confidence interval for tau_hat at any q in [0, 1]."""
        af = self.alpha if alpha is None else validate_alpha(alpha)
        se = self.se_at(q, sharp=sharp, linear=linear)
        ci_norm, ci_t = compute_ci(self.tau_hat, se, af, self.N)
        mode = self.inference if inference is None else resolve_inference_mode(inference, self.N)  # type: ignore[arg-type]
        return ci_t if mode == "t" else ci_norm

    def to_dict(self) -> dict[str, Any]:
        """Convert result to a plain Python dictionary."""
        return asdict(self)


@dataclass(frozen=True)
class FactorialResult:
    """Result of Section 2.1 multi-attribute factorial / conjoint estimation."""

    N: int
    n_S: int
    P_S: int
    J_min: int
    J_max: int
    is_balanced: bool
    q: float
    alpha: float
    inference: str
    weighted_ipw: bool
    stratum_conditional: bool
    coef_names: tuple[str, ...]
    reference_levels: dict[str, Any]

    # Joint vector / matrix estimates (including intercept at index 0 unless stratum_conditional)
    beta_hat: np.ndarray
    V_hc0: np.ndarray | None
    V_hc2: np.ndarray | None
    V_cr0: np.ndarray | None
    C_matrix: np.ndarray | None
    V_q_matrix: np.ndarray | None
    Sigma_tau_hat: np.ndarray | None

    # Per-coordinate non-intercept summary table
    table: pd.DataFrame
    warnings: tuple[str, ...] = field(default_factory=tuple)
    respondent_weighted: bool = False
    attribute_terms: tuple[str, ...] = field(default_factory=tuple)

    def variance_at(self, q: float, *, sharp: bool = False, linear: bool = False) -> pd.Series:
        """Evaluate coordinate-wise V_k(q), V_sharp_k(q), or V_lin_k(q) at any q in [0, 1]."""
        qf = validate_q(q)
        if sharp and linear:
            raise ValueError("Specify at most one of sharp=True or linear=True.")
        base = self.table["V_hc2"] + (1.0 - qf) * self.table["C"]
        if linear:
            return base - qf * self.table["C_sharp"]
        if sharp:
            return base - qf * np.maximum(self.table["C_sharp"], 0.0)
        return base


@dataclass(frozen=True)
class ForcedChoiceResult:
    """Result of Section 2.2 forced-choice K-profile cross-task estimation."""

    N: int
    n_T: int
    n_S: int
    P_T: int
    K: int
    T_min: int
    T_max: int
    is_balanced: bool
    q: float
    alpha: float
    inference: str
    coef_names: tuple[str, ...]
    reference_levels: dict[str, Any]

    beta_hat: np.ndarray
    V_cr0_task: np.ndarray
    V_task: np.ndarray
    V_cr0_resp: np.ndarray
    C_cross: np.ndarray
    V_fc_q_matrix: np.ndarray
    Sigma_tau_task_hat: np.ndarray

    table: pd.DataFrame
    C_naive_diagnostic: np.ndarray | None = None
    warnings: tuple[str, ...] = field(default_factory=tuple)
    respondent_weighted: bool = False
    weighted_ipw: bool = False
    stratum_conditional: bool = False
    no_tie_scale_factors: dict[str, float] = field(default_factory=dict)
    attribute_terms: tuple[str, ...] = field(default_factory=tuple)

    def variance_at(self, q: float, *, sharp: bool = False, linear: bool = False) -> pd.Series:
        """Evaluate coordinate-wise V_FC,k(q), V_FC,sharp,k(q), or linear variant at q in [0, 1]."""
        qf = validate_q(q)
        if sharp and linear:
            raise ValueError("Specify at most one of sharp=True or linear=True.")
        base = self.table["V_task"] + (1.0 - qf) * self.table["C_cross"]
        if linear:
            return base - qf * self.table["C_cross_sharp"]
        if sharp:
            return base - qf * np.maximum(self.table["C_cross_sharp"], 0.0)
        return base


@dataclass(frozen=True)
class RoundEffectsResult:
    """Result of Section 2.3 additive round FE (RFE) or round-by-treatment (RT) estimation."""

    method: str  # "rfe" or "rt"
    N: int
    J: int
    n_S: int
    q: float
    alpha: float
    inference: str

    tau_hat: float
    round_tau_hats: dict[Any, float] | None
    V_hc0: float
    V_cr0: float
    V_hc2: float
    C: float
    V_q: float
    V_sharp_q: float
    V_lin_q: float
    se_hc2: float
    se_cr0: float
    se_q: float
    se_sharp_q: float
    ci_q: tuple[float, float]
    ci_sharp_q: tuple[float, float]

    sigma_tau_sq_hat: float
    sigma_tau_hat: float
    is_negative: bool
    se_sigma_tau_sq_naive: float
    T: float
    p_value: float
    p_value_norm: float
    p_value_t: float
    warnings: tuple[str, ...] = field(default_factory=tuple)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class RespondentFEResult:
    """Result of Section 2.4(2) respondent fixed-effects (within) estimation."""

    N: int
    J: int | None
    n_S: int
    is_balanced: bool
    q: float
    alpha: float
    inference: str
    status: str

    N_drop: int
    pi_0_hat: float
    pi_0_theoretical: float
    v_p: float
    phi_fe: float

    tau_hat_fe: float
    V_hc0_fe: float
    V_cr0_fe: float
    C_fe_adj: float
    V_fe_sharp_q: float
    se_cr0_fe: float
    se_fe_sharp_q: float
    ci_cr0_fe: tuple[float, float]
    ci_fe_sharp_q: tuple[float, float]

    sigma_tau_sq_fe: float
    sigma_tau_fe: float
    is_negative: bool
    T_fe: float
    p_value_fe: float
    p_value_fe_norm: float
    p_value_fe_t: float
    warnings: tuple[str, ...] = field(default_factory=tuple)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class CR2Result:
    """Result of Section 2.5 small-sample exact scalar CR2 estimation."""

    N: int
    n_S: int
    P_S: int
    N1: int
    N0: int
    q: float
    alpha: float
    inference: str

    tau_hat: float
    V_hc2: float
    V_cr2: float
    C_cr2: float
    C_cr2_sharp: float
    V_cr2_q: float
    V_sharp_cr2_q: float
    se_hc2: float
    se_cr2: float
    se_cr2_q: float
    se_sharp_cr2_q: float
    ci_cr2_q: tuple[float, float]
    ci_sharp_cr2_q: tuple[float, float]
    ci_cr2_q_norm: tuple[float, float]
    ci_cr2_q_t: tuple[float, float]
    ci_sharp_cr2_q_norm: tuple[float, float]
    ci_sharp_cr2_q_t: tuple[float, float]

    sigma_tau_sq_cr2: float
    sigma_tau_cr2: float
    is_negative: bool
    T_cr2: float
    p_value_cr2: float
    p_value_cr2_t: float
    p_value_cr2_norm: float
    warnings: tuple[str, ...] = field(default_factory=tuple)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class WeightedResult:
    """Result of Section 2.6 survey-weighted (Hájek / WLS) estimation."""

    N: int
    J: int
    n_S: int
    W1: float
    W0: float
    W_tot: float
    D_bar_w: float
    S_DD_w: float
    alpha: float
    inference: str

    tau_hat_w: float
    V_hc0_w: float
    V_cr0_w: float
    V_hc2_w: float
    C_w: float
    V_w_pi: float
    V_sharp_w_pi: float
    se_hc2_w: float
    se_cr0_w: float
    se_w_pi: float
    se_sharp_w_pi: float
    ci_w_pi: tuple[float, float]
    ci_sharp_w_pi: tuple[float, float]

    sigma_tau_sq_w: float
    sigma_tau_w: float
    is_negative: bool
    T_w: float
    p_value_w: float
    p_value_w_norm: float
    p_value_w_t: float
    warnings: tuple[str, ...] = field(default_factory=tuple)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class CarryoverResult:
    """Result of Section 3 first-order interactive carryover diagnostic."""

    N: int
    J_total: int
    J_used: int
    drop_round1: bool
    P_adj: int
    P_nonadj: int
    alpha: float
    inference: str

    sigma_tau_sq_adj: float
    sigma_tau_sq_nonadj: float
    sigma_tau_nonadj: float
    delta_lag_mean: float
    delta_lag_sd: float
    T_carry: float
    p_value_carry: float
    p_value_carry_norm: float
    p_value_carry_t: float
    reject_no_carryover: bool
    warnings: tuple[str, ...] = field(default_factory=tuple)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class MultiAttributeRoundEffectsResult:
    """Result of multi-attribute or forced-choice RFE / RT estimation (S3b)."""

    method: str  # "rfe" or "rt"
    forced_choice: bool
    N: int
    J: int  # number of rounds (K=1) or tasks (K>=2)
    n_S: int
    n_T: int | None
    K: int
    q: float
    alpha: float
    inference: str
    respondent_weighted: bool
    coef_names: tuple[str, ...]
    reference_levels: dict[str, Any]
    beta_hat: np.ndarray
    round_beta_hats: dict[Any, np.ndarray] | None
    table: pd.DataFrame
    warnings: tuple[str, ...] = field(default_factory=tuple)


@dataclass(frozen=True)
class MultiAttributeCarryoverResult:
    """Result of multi-attribute or forced-choice lag-1 carryover diagnostic (S3a)."""

    forced_choice: bool
    N: int
    J_total: int
    J_used: int
    drop_round1: bool
    P_adj_total: int
    P_nonadj_total: int
    alpha: float
    inference: str
    respondent_weighted: bool
    coef_names: tuple[str, ...]
    reference_levels: dict[str, Any]
    table: pd.DataFrame
    warnings: tuple[str, ...] = field(default_factory=tuple)

