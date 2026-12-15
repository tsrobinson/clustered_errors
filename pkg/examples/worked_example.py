"""Reproducible worked example for the `clustered_errors` package.

Demonstrates:
1. Core two-arm repeated-measures vignette experiment (C1-C4: PATE, finite-population
   q = 0.25, SATE sharp bound, persistent heterogeneity estimate and IF CI, and
   carryover diagnostic).
2. Paired forced-choice conjoint experiment (Extension 6b: cross-task C_cross,
   task-clustered base variance, and multi-attribute AMCE table).

Note: Uses deterministic synthetic benchmark data (seed=20261207) while A4's
frozen replication datasets (`data/registry.csv`) are being assembled.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

# Allow running directly from the workspace root without pip install
PKG_ROOT = Path(__file__).resolve().parent.parent
if str(PKG_ROOT) not in sys.path:
    sys.path.insert(0, str(PKG_ROOT))

from clustered_errors import (  # noqa: E402
    diagnose_carryover,
    estimate_forced_choice,
    estimate_two_arm,
)


def run_vignette_example() -> None:
    """Run core two-arm repeated-measures vignette workflow."""
    rng = np.random.default_rng(20261207)
    N, J = 400, 6  # e.g., elite survey of N=400 out of M=1,600 => q = 0.25
    alpha_i = rng.normal(0.0, 1.0, size=N)
    tau_i = rng.normal(0.6, 0.5, size=N)  # true ATE = 0.6, true sigma_tau^2 = 0.25
    D = rng.binomial(1, 0.5, size=(N, J))
    Y = alpha_i[:, None] + tau_i[:, None] * D + rng.normal(0.0, 0.8, size=(N, J))

    df = pd.DataFrame(
        {
            "respondent": np.repeat(np.arange(N), J),
            "round": np.tile(np.arange(1, J + 1), N),
            "treatment": D.ravel(),
            "outcome": Y.ravel(),
        }
    )

    res = estimate_two_arm(df, q=0.25, alpha=0.05)
    carry = diagnose_carryover(df, drop_round1=True)

    print("=== 1. Repeated-Measures Vignette Experiment (N=400, J=6, q=0.25) ===")
    print(f"ATE estimate (tau_hat)           : {res.tau_hat:.4f}")
    print(f"SE (HC2 / SATE C2, q=1)          : {res.se_hc2:.4f}")
    print(f"SE (C3 sharp SATE, q=1)          : {res.se_at(1.0, sharp=True):.4f}")
    print(f"SE (C2 finite-pop, q=0.25)       : {res.se_q:.4f}")
    print(f"SE (C3 sharp finite-pop, q=0.25) : {res.se_sharp_q:.4f}")
    print(f"SE (C2 PATE, q=0)                : {res.se_at(0.0):.4f}")
    print(f"SE (CR0 respondent-clustered)    : {res.se_cr0:.4f}")
    print(f"Gap statistic C                  : {res.C:.6f}")
    print(f"sigma_tau^2_hat (true = 0.25)    : {res.sigma_tau_sq_hat:.4f} (SE_IF = {res.se_sigma_tau_sq_if:.4f})")
    print(f"95% IF CI for sigma_tau^2        : [{res.ci_sigma_tau_sq[0]:.4f}, {res.ci_sigma_tau_sq[1]:.4f}]")
    print(f"95% IF CI for sigma_tau          : [{res.ci_sigma_tau[0]:.4f}, {res.ci_sigma_tau[1]:.4f}]")
    print(f"One-sided test (T_simple / T_IF) : {res.T:.3f} (p={res.p_value:.4g}) / {res.T_if:.3f} (p={res.p_value_if:.4g})")
    print(f"Carryover check (T_carry)        : {carry.T_carry:.3f} (two-sided p={carry.p_value_carry:.4f})")
    print()


def run_forced_choice_conjoint_example() -> None:
    """Run paired forced-choice conjoint workflow (Extension 6b)."""
    rng = np.random.default_rng(20261208)
    N, T, K = 350, 5, 2
    rows = []
    for i in range(N):
        b_edu_hi = rng.normal(0.5, 0.4)
        b_exp_mid = rng.normal(0.3, 0.0)   # homogeneous attribute
        b_exp_hi = rng.normal(0.7, 0.5)    # heterogeneous attribute
        for t in range(1, T + 1):
            edus = rng.choice(["HS", "College"], size=K)
            exps = rng.choice(["Low", "Mid", "High"], size=K)
            u = (
                b_edu_hi * (edus == "College")
                + b_exp_mid * (exps == "Mid")
                + b_exp_hi * (exps == "High")
                + rng.normal(0.0, 0.6, size=K)
            )
            chosen = int(np.argmax(u))
            for a in range(K):
                rows.append((i, t, a + 1, edus[a], exps[a], 1.0 if a == chosen else 0.0))

    df_fc = pd.DataFrame(
        rows,
        columns=["respondent", "task", "profile", "education", "experience", "outcome"],
    )
    res_fc = estimate_forced_choice(
        df_fc,
        attributes=["education", "experience"],
        reference_levels={"education": "HS", "experience": "Low"},
        q=0.0,
    )

    print("=== 2. Paired Forced-Choice Conjoint (N=350, T=5, K=2, PATE q=0) ===")
    cols = [
        "estimate",
        "se_task",
        "se_fc_q",
        "se_fc_sharp_q",
        "sigma_tau_task_sq_hat",
        "T_cross",
        "p_value_cross",
    ]
    print(res_fc.table[cols].to_string(float_format=lambda x: f"{x:.4f}"))


if __name__ == "__main__":
    run_vignette_example()
    run_forced_choice_conjoint_example()
