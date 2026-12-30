"""Forcing generator for mass/evaporative-demand-response.

The same three-year temperate weather is served twice. Everything drawn from
the seed (precipitation and air temperature) is drawn once, before the variant
branch; the only difference between the variants is the prescribed potential
evaporation, scaled by 0.5 in `demand_low` and by 2.0 in `demand_high`. The
air temperature stays identical.

A terminal 90-day dry spell drains available storage so the paired allocation
is over a full recession as well as the wet periods.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

PERIOD_YEARS = 3
SPINUP_DAYS = 365
N_STEPS = PERIOD_YEARS * 365 + SPINUP_DAYS
DRY_TAIL_DAYS = 90

VARIANTS = ("demand_low", "demand_high")
PET_FACTOR = {"demand_low": 0.5, "demand_high": 2.0}

STATIC = {
    "area_km2": 250.0,
    "soil_capacity_mm": 320.0,
    "canopy_capacity_mm": 2.0,
    "degree_day_factor_mm_per_C_day": 3.2,
    "baseflow_coefficient": 0.006,
    "snow_threshold_degC": 0.0,
    "latitude_deg": 38.0,
}


def potential_evaporation(tas: np.ndarray, doy: np.ndarray) -> np.ndarray:
    """Temperature-driven demand with a daylength factor, as other probes use."""
    daylength = 1.0 + 0.35 * np.cos(2 * np.pi * (doy - 172) / 365)
    return np.maximum(0.0, 0.13 * (tas + 5.0)) * daylength


def generate(seed: int, variant: str = "demand_low") -> tuple[pd.DataFrame, dict]:
    if variant not in VARIANTS:
        raise ValueError(f"unknown variant {variant!r}; expected one of {VARIANTS}")

    rng = np.random.default_rng(seed)
    day = np.arange(N_STEPS)
    doy = day % 365

    # Draw everything once, before the variant branch.
    p_wet = 0.25 + 0.12 * np.cos(2 * np.pi * (doy - 30) / 365)
    wet = rng.random(N_STEPS) < p_wet
    pr = np.where(wet, rng.gamma(shape=0.7, scale=13.0, size=N_STEPS), 0.0)
    pr[-DRY_TAIL_DAYS:] = 0.0

    seasonal = 15.0 - 7.0 * np.cos(2 * np.pi * (doy - 15) / 365)
    noise = np.zeros(N_STEPS)
    innovation = rng.normal(0.0, 2.0, N_STEPS)
    for t in range(1, N_STEPS):
        noise[t] = 0.72 * noise[t - 1] + innovation[t]
    tas = seasonal + noise

    pet = potential_evaporation(tas, doy) * PET_FACTOR[variant]

    time = pd.date_range("2000-01-01", periods=N_STEPS, freq="D")
    forcing = pd.DataFrame(
        {
            "time": time.strftime("%Y-%m-%d"),
            "pr": np.round(pr, 6),
            "tas": np.round(tas, 6),
            "pet": np.round(pet, 6),
        }
    )
    return forcing, dict(STATIC)
