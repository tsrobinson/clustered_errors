#!/usr/bin/env python3
"""Verify all A5 Phase 3 empirical audit deliverables, schemas, and invariants."""
from __future__ import annotations

import hashlib
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
FROZEN_PLAN_SHA = "b67b23771488e635301308dd4fa050de7dc1e3661b721dd117e40e0c5725ed06"

REQUIRED_FILES = [
    "audit/analysis_plan.md",
    "audit/results.parquet",
    "audit/results.csv",
    "audit/study_summary.csv",
    "audit/lme4_comparison.csv",
    "audit/subgroup_comparison.csv",
    "audit/sensitivity_summary.csv",
    "audit/summary.md",
    "audit/README.md",
    "audit/assets/fig1_se_ratios_and_flips.png",
    "audit/assets/fig1_se_ratios_and_flips.svg",
    "audit/assets/fig2_c4_heterogeneity_landscape.png",
    "audit/assets/fig2_c4_heterogeneity_landscape.svg",
    "audit/assets/fig3_lme4_and_moderators.png",
    "audit/assets/fig3_lme4_and_moderators.svg",
    "audit/assets/fig4_sensitivity_and_loso.png",
    "audit/assets/fig4_sensitivity_and_loso.svg",
]


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    # 1. Presence & non-empty check
    for rel in REQUIRED_FILES:
        p = ROOT / rel
        assert p.exists() and p.stat().st_size > 0, f"Missing or empty deliverable: {rel}"

    # 2. Frozen analysis_plan.md immutability check
    plan_sha = sha256_file(ROOT / "audit" / "analysis_plan.md")
    assert plan_sha == FROZEN_PLAN_SHA, f"audit/analysis_plan.md hash mismatch: {plan_sha}"

    # 3. Master table invariants
    pq = pd.read_parquet(ROOT / "audit" / "results.parquet")
    csv = pd.read_csv(ROOT / "audit" / "results.csv")
    assert pq.shape == csv.shape == (426, 135), f"Unexpected shape: pq={pq.shape}, csv={csv.shape}"
    assert pq["study_id"].nunique() == 33, f"Expected 33 studies, got {pq['study_id'].nunique()}"

    ok = pq[pq["est_status"] == "ok"]
    tc = pq[pq["est_status"] == "task_constant_forced_choice"]
    assert len(ok) == 419 and len(tc) == 7, f"Unexpected status split: ok={len(ok)}, tc={len(tc)}"

    req_nonnull = [
        "tau_hat", "V_hc0", "V_base", "V_cr0", "C_gap", "C_sharp",
        "se_q0_c2", "se_q1_c2", "se_q1_c3", "sigma_tau_sq_hat",
        "sigma_tau_hat", "T_c4", "p_val_c4", "q_bh_within_study",
        "lme4_sigma_tau_hat", "lme4_p_val_lrt", "lme4_q_bh_within_study",
    ]
    for col in req_nonnull:
        n_na = int(ok[col].isna().sum())
        assert n_na == 0, f"Column {col} has {n_na} NaNs on estimable rows"

    assert (ok["se_q1_lin"] > 0).all(), "Found non-positive se_q1_lin"

    # 4. Companion table checks
    st = pd.read_csv(ROOT / "audit" / "study_summary.csv")
    lm = pd.read_csv(ROOT / "audit" / "lme4_comparison.csv")
    sg = pd.read_csv(ROOT / "audit" / "subgroup_comparison.csv")
    sn = pd.read_csv(ROOT / "audit" / "sensitivity_summary.csv")
    assert len(st) == 33, f"study_summary rows={len(st)}"
    assert len(lm) == 7, f"lme4_comparison rows={len(lm)}"
    assert len(sg) == 15, f"subgroup_comparison rows={len(sg)}"
    assert len(sn) == 10, f"sensitivity_summary rows={len(sn)}"
    assert not sn["escalation_triggered"].any(), "Unexpected escalation trigger active"

    print(
        f"verify-audit OK: {len(REQUIRED_FILES)}/{len(REQUIRED_FILES)} deliverables present & non-empty; "
        f"results=({pq.shape[0]} rows x {pq.shape[1]} cols, 33 studies, 419 ok + 7 task-constant); "
        f"frozen analysis_plan.md SHA-256 intact; 0/4 escalations triggered."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
