"""Symmetric three-point precipitation scaling across the water-to-energy transition.

Three four-year daily runs share byte-identical spinup, warm snow-free air
temperature, strictly constant daily potential evapotranspiration, catchment
attributes, and wet-day calendar.  Over the scored four-year window, daily
precipitation is scaled symmetrically around ``mid``:

* ``high``: ``1.75 * pr_mid`` (energy-limited humid regime)
* ``mid``:  ``1.00 * pr_mid`` (transitional aridity regime near the Budyko knee)
* ``low``:  ``0.25 * pr_mid`` (water-limited semi-arid regime)

At every timestep, ``pr_high - 2 * pr_mid + pr_low == 0`` identically.
All random draws happen before branching on ``variant``.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

SPINUP_DAYS = 365
PERIOD_YEARS = 4
SCORED_DAYS = PERIOD_YEARS * 365
N_DAYS = SPINUP_DAYS + SCORED_DAYS

DELTA = 0.75
VARIANTS = {
    "high": 1.0 + DELTA,
    "mid": 1.0,
    "low": 1.0 - DELTA,
}


def generate(seed: int, variant: str = "high") -> tuple[pd.DataFrame, dict]:
    if variant not in VARIANTS:
        raise ValueError(
            f"unknown variant {variant!r}; expected one of {tuple(VARIANTS)}"
        )

    rng = np.random.default_rng(seed)

    # Constant warm snow-free temperature and strictly constant daily PET so
    # seasonal phase differences vanish and every period sits at a well-defined
    # aridity index PET / P.
    t_mean = float(rng.uniform(16.0, 22.0))
    pet_rate = float(rng.uniform(3.4, 4.0))
    tas = np.full(N_DAYS, t_mean, dtype=float)
    pet = np.full(N_DAYS, pet_rate, dtype=float)

    # Base rainfall sequence normalized so the scored mid variant sits near the
    # water-to-energy transition (mean P_mid / PET in [1.10, 1.35]).
    wet_prob = float(rng.uniform(0.30, 0.42))
    is_wet = rng.random(N_DAYS) < wet_prob
    raw_pr = np.where(is_wet, rng.gamma(shape=1.6, scale=1.0, size=N_DAYS), 0.0)
    target_ratio = float(rng.uniform(1.10, 1.35))
    scored_raw_mean = float(raw_pr[SPINUP_DAYS:].mean())
    if scored_raw_mean <= 0.0:
        raise RuntimeError(f"seed {seed} produced zero scored precipitation")
    pr_mid = raw_pr * (target_ratio * pet_rate / scored_raw_mean)

    static = {
        "area_km2": float(rng.uniform(80.0, 400.0)),
        "elevation_m": float(rng.uniform(150.0, 600.0)),
        "latitude_deg": float(rng.uniform(28.0, 42.0)),
        "soil_capacity_mm": float(rng.uniform(110.0, 170.0)),
        "canopy_capacity_mm": float(rng.uniform(1.0, 4.0)),
        "degree_day_factor_mm_per_C_day": 3.0,
        "baseflow_coefficient": float(rng.uniform(0.015, 0.035)),
        "snow_threshold_degC": 0.0,
    }

    # Identical spinup across all three variants so every run enters the scored
    # window from the same storage state; scale only the scored window.
    pr = pr_mid.copy()
    pr[SPINUP_DAYS:] *= VARIANTS[variant]

    time = pd.date_range("2001-01-01", periods=N_DAYS, freq="D")
    forcing = pd.DataFrame({
        "time": time.strftime("%Y-%m-%d"),
        "pr": pr,
        "tas": tas,
        "pet": pet,
    })
    return forcing, static
