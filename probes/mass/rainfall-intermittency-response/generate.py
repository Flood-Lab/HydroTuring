"""Paired rainfall intermittency generator under constant demand and conserved block rain."""

from __future__ import annotations

import numpy as np
import pandas as pd

PERIOD_YEARS = 3
SPINUP_DAYS = 365
SCORED_DAYS = PERIOD_YEARS * 365
N_STEPS = SPINUP_DAYS + SCORED_DAYS

BLOCK_DAYS = 45
SPINUP_BLOCKS = 8   # 8 * 45 + 5 rainless tail days = 365
SCORED_BLOCKS = 24  # 24 * 45 + 15 rainless tail days = 1095

DISPERSED_WET_DAYS = 22    # even days 0, 2, ..., 42 inside each 45-day block
CONCENTRATED_WET_DAYS = 6  # consecutive days 0..5 inside each 45-day block

VARIANTS = ("dispersed", "concentrated")


def _fill_blocks(
    n_days: int,
    block_means: np.ndarray,
    variant: str,
) -> np.ndarray:
    pr = np.zeros(n_days, dtype=float)
    for b, b_mean in enumerate(block_means):
        start = b * BLOCK_DAYS
        block_total = float(b_mean) * BLOCK_DAYS
        if variant == "dispersed":
            rate = block_total / DISPERSED_WET_DAYS
            pr[start:start + 2 * DISPERSED_WET_DAYS:2] = rate
        else:
            rate = block_total / CONCENTRATED_WET_DAYS
            pr[start:start + CONCENTRATED_WET_DAYS] = rate
    return pr


def generate(seed: int, variant: str = "dispersed") -> tuple[pd.DataFrame, dict]:
    """Return dispersed vs concentrated rainfall variants with identical block totals.

    All climate, catchment attributes, and per-45-day-block rainfall totals are
    drawn before branching on ``variant``. Both variants share byte-identical
    constant warm ``tas``, constant daily ``pet``, and identical total
    precipitation inside every 45-day block (and over the full scored record).
    """
    if variant not in VARIANTS:
        raise ValueError(f"unknown variant {variant!r}; expected one of {VARIANTS}")

    rng = np.random.default_rng(seed)

    # Constant warm snow-free temperature and constant daily PET eliminate
    # snow dynamics and seasonal rain-demand phase effects.
    tas = float(rng.uniform(16.0, 23.0))
    pet = float(rng.uniform(3.6, 4.1))
    mean_pr = float(rng.uniform(4.2, 4.8))

    soil_capacity_mm = float(rng.uniform(120.0, 180.0))
    canopy_capacity_mm = float(rng.uniform(2.0, 3.5))
    area_km2 = float(rng.uniform(50.0, 250.0))
    baseflow_coefficient = float(rng.uniform(0.02, 0.05))

    spinup_block_means = mean_pr * rng.uniform(0.85, 1.15, size=SPINUP_BLOCKS)
    scored_block_means = mean_pr * rng.uniform(0.85, 1.15, size=SCORED_BLOCKS)

    pr_spinup = _fill_blocks(SPINUP_DAYS, spinup_block_means, variant)
    pr_scored = _fill_blocks(SCORED_DAYS, scored_block_means, variant)
    pr = np.concatenate([pr_spinup, pr_scored])

    time = pd.date_range("2000-01-01", periods=N_STEPS, freq="D")
    forcing = pd.DataFrame({
        "time": time.strftime("%Y-%m-%d"),
        "pr": pr,
        "tas": np.full(N_STEPS, tas),
        "pet": np.full(N_STEPS, pet),
    })

    static = {
        "area_km2": area_km2,
        "soil_capacity_mm": soil_capacity_mm,
        "canopy_capacity_mm": canopy_capacity_mm,
        "degree_day_factor_mm_per_C_day": 3.2,
        "baseflow_coefficient": baseflow_coefficient,
        "snow_threshold_degC": 0.0,
        "latitude_deg": 38.0,
    }
    return forcing, static
