"""Continental weather with one shared scored year before winter cooling.

Keep version 1's weather local so changes to snow-cooling-response cannot
change the forcing behind archived scores.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

SPINUP_DAYS = 365
N_STEPS = SPINUP_DAYS + 5 * 365
SPLIT = SPINUP_DAYS + 365

STATIC = {
    "area_km2": 250.0,
    "soil_capacity_mm": 320.0,
    "canopy_capacity_mm": 2.0,
    "degree_day_factor_mm_per_C_day": 3.2,
    "baseflow_coefficient": 0.006,
    "snow_threshold_degC": 0.0,
    "latitude_deg": 44.0,
}


def generate(seed: int, variant: str = "control") -> tuple[pd.DataFrame, dict]:
    if variant not in ("control", "cool4"):
        raise ValueError(f"unknown temperature variant {variant!r}")
    rng = np.random.default_rng(seed)
    day = np.arange(N_STEPS)
    doy = day % 365
    p_wet = 0.25 + 0.12 * np.cos(2 * np.pi * (doy - 30) / 365)
    wet = rng.random(N_STEPS) < p_wet
    pr = np.where(wet, rng.gamma(shape=0.7, scale=13.0, size=N_STEPS), 0.0)
    seasonal = 9.0 - 12.0 * np.cos(2 * np.pi * (doy - 15) / 365)
    noise = np.zeros(N_STEPS)
    innovation = rng.normal(0.0, 2.6, N_STEPS)
    for t in range(1, N_STEPS):
        noise[t] = 0.72 * noise[t - 1] + innovation[t]
    tas = seasonal + noise
    # Potential evaporation is prescribed from the common, uncooled weather.
    daylength = 1.0 + 0.35 * np.cos(2 * np.pi * (doy - 172) / 365)
    pet = np.maximum(0.0, 0.13 * (tas + 5.0)) * daylength
    if variant == "cool4":
        cold = (day >= SPLIT) & ((doy >= 305) | (doy < 120))
        tas[cold] -= 4.0
    time = pd.date_range("2000-01-01", periods=N_STEPS, freq="D")
    return pd.DataFrame({
        "time": time.strftime("%Y-%m-%d"),
        "pr": np.round(pr, 6),
        "tas": np.round(tas, 6),
        "pet": np.round(pet, 6),
    }), dict(STATIC)
