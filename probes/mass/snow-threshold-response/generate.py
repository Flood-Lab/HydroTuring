"""Forcing generator for mass/snow-threshold-response.

Generates five scored calendar years (holding four complete Oct-Sep water
years) after a one-year spinup of daily maritime-montane weather whose winter
(Nov-Mar) temperatures hover inside the mixed-phase transition band around 0 C.
Both variants (`threshold_low` at -2.0 degC and `threshold_high` at +2.0 degC)
receive byte-identical forcing (`pr`, `tas`, `pet`) and differ strictly in
`static.snow_threshold_degC`.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

PERIOD_YEARS = 5
SPINUP_DAYS = 365
N_STEPS = PERIOD_YEARS * 365 + SPINUP_DAYS

VARIANTS = ("threshold_low", "threshold_high")
THRESHOLD_DEGC = {
    "threshold_low": -2.0,
    "threshold_high": 2.0,
}

BASE_STATIC = {
    "area_km2": 250.0,
    "soil_capacity_mm": 220.0,
    "canopy_capacity_mm": 2.0,
    "degree_day_factor_mm_per_C_day": 3.5,
    "baseflow_coefficient": 0.008,
    "latitude_deg": 45.0,
}


def _weather(rng: np.random.Generator, n: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Maritime-montane daily weather with wet near-freezing winters and warm summers."""
    day = np.arange(n)
    doy = day % 365

    # Wet winters (Nov-Mar) so substantial precipitation falls inside (-2, +2) degC.
    p_wet = 0.28 + 0.16 * np.cos(2.0 * np.pi * (doy - 20.0) / 365.0)
    wet = rng.random(n) < p_wet
    pr = np.where(wet, rng.gamma(shape=0.85, scale=12.5, size=n), 0.0)

    # Seasonal temperature: ~-1.5 degC mid-winter trough, staying near (-1.5, +1.5) degC
    # through winter so threshold_high accumulates snow until April meltout (+17.5 degC summer).
    seasonal = 8.0 - 9.5 * np.cos(2.0 * np.pi * (doy - 20.0) / 365.0)
    noise = np.zeros(n)
    innovation = rng.normal(0.0, 1.1, n)
    for t in range(1, n):
        noise[t] = 0.65 * noise[t - 1] + innovation[t]
    tas = seasonal + noise

    daylength = 1.0 + 0.35 * np.cos(2.0 * np.pi * (doy - 172.0) / 365.0)
    pet = np.maximum(0.0, 0.13 * (tas + 5.0)) * daylength
    return pr, tas, pet


def generate(seed: int, variant: str = "threshold_low") -> tuple[pd.DataFrame, dict]:
    if variant not in VARIANTS:
        raise ValueError(f"unknown variant {variant!r}; expected one of {VARIANTS}")
    rng = np.random.default_rng(seed)
    pr, tas, pet = _weather(rng, N_STEPS)
    time = pd.date_range("2000-01-01", periods=N_STEPS, freq="D")
    forcing = pd.DataFrame(
        {
            "time": time.strftime("%Y-%m-%d"),
            "pr": np.round(pr, 6),
            "tas": np.round(tas, 6),
            "pet": np.round(pet, 6),
        }
    )
    static = dict(BASE_STATIC)
    static["snow_threshold_degC"] = THRESHOLD_DEGC[variant]
    return forcing, static


if __name__ == "__main__":
    low_f, low_s = generate(20261228, "threshold_low")
    high_f, high_s = generate(20261228, "threshold_high")
    assert low_f.equals(high_f)
    s = slice(SPINUP_DAYS, None)
    in_band = (low_f["tas"][s] > low_s["snow_threshold_degC"]) & (
        low_f["tas"][s] < high_s["snow_threshold_degC"]
    )
    print(
        f"{N_STEPS} steps; total pr={low_f['pr'][s].sum() / PERIOD_YEARS:.0f} mm/yr, "
        f"mixed-band pr={low_f['pr'][s][in_band].sum() / PERIOD_YEARS:.0f} mm/yr "
        f"({in_band.mean():.1%} of scored days)"
    )
