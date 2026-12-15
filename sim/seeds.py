"""Deterministic per-cell seeding for clustered_errors A3 simulations.

Every simulation cell is seeded deterministically from a SHA-256 digest of its
canonical parameter tuple, making all Monte Carlo results strictly invariant to
worker count, sharding, or execution order.
"""

from __future__ import annotations

import hashlib
import json
from typing import Any

import numpy as np

MASTER_SALT = "clustered_errors_A3_v1.2_2026-12-07"


def cell_seed_int(grid_name: str, params: dict[str, Any]) -> int:
    """Return a deterministic 128-bit integer seed for a simulation cell."""
    payload = json.dumps(
        {"salt": MASTER_SALT, "grid": grid_name, "params": params},
        sort_keys=True,
        separators=(",", ":"),
    ).encode("utf-8")
    digest = hashlib.sha256(payload).digest()
    return int.from_bytes(digest[:16], byteorder="big", signed=False)


def cell_rng(grid_name: str, params: dict[str, Any]) -> np.random.Generator:
    """Return an independent numpy Generator (PCG64) seeded for a cell."""
    seed_val = cell_seed_int(grid_name, params)
    return np.random.default_rng(np.random.SeedSequence(seed_val))


def cell_seed_u32(grid_name: str, params: dict[str, Any]) -> int:
    """Return a deterministic 31-bit positive integer seed (for R set.seed)."""
    seed_val = cell_seed_int(grid_name, params)
    return int((seed_val % 2_147_483_646) + 1)
