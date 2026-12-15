"""clustered_errors: Variance gap estimators, target-population SEs, and heterogeneity tests.

Implements ``theory/spec.md`` (v1.2) for repeated-measures survey experiments
with round-level within-respondent treatment randomization.
"""

from __future__ import annotations

from .core import estimate_pate, estimate_sate, estimate_two_arm
from .extensions import (
    diagnose_carryover,
    estimate_covariate_adjusted,
    estimate_cr2,
    estimate_respondent_fe,
    estimate_round_by_treatment,
    estimate_round_fe,
    estimate_weighted,
)
from .factorial import estimate_factorial, estimate_stratum_conditional
from .forced_choice import estimate_forced_choice, scale_no_tie_profile_diff
from .results import (
    CarryoverResult,
    CoreResult,
    CR2Result,
    FactorialResult,
    ForcedChoiceResult,
    MultiAttributeCarryoverResult,
    MultiAttributeRoundEffectsResult,
    RespondentFEResult,
    RoundEffectsResult,
    WeightedResult,
)

__version__ = "0.1.0"

__all__ = [
    "__version__",
    # Section 1: Core two-arm estimators (C1-C4)
    "estimate_two_arm",
    "estimate_pate",
    "estimate_sate",
    # Section 2.1: Multi-level factorial & restricted conjoints
    "estimate_factorial",
    "estimate_stratum_conditional",
    # Section 2.2: Forced-choice K-profile cross-task estimators
    "estimate_forced_choice",
    "scale_no_tie_profile_diff",
    # Section 2.3: Round & order effects
    "estimate_round_fe",
    "estimate_round_by_treatment",
    # Section 2.4: Pre-treatment covariates & respondent FE
    "estimate_covariate_adjusted",
    "estimate_respondent_fe",
    # Section 2.5: Small-sample exact scalar CR2
    "estimate_cr2",
    # Section 2.6: Survey weights
    "estimate_weighted",
    # Section 3: First-order interactive carryover diagnostic
    "diagnose_carryover",
    # Result containers
    "CoreResult",
    "FactorialResult",
    "ForcedChoiceResult",
    "RoundEffectsResult",
    "MultiAttributeRoundEffectsResult",
    "RespondentFEResult",
    "CR2Result",
    "WeightedResult",
    "CarryoverResult",
    "MultiAttributeCarryoverResult",
]
