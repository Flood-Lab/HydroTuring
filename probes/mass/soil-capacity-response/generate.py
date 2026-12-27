"""Forcing generator for mass/soil-capacity-response.

Two variants of the same four-water-year seasonally water-limited temperate
record (one 365-day spinup water year plus three 365-day scored water years),
differing only in `static.soil_capacity_mm`: 100 mm (a shallow root zone) and
320 mm (the suite's standard deep root zone).

Three properties of the generated climate are load-bearing:

1. Weather is drawn once from `seed` before branching on `variant`, so `pr`,
   `tas` and `pet` are byte-identical between `capacity_low` and
   `capacity_high`.
2. Every 365-day water year — the spinup year and all three scored years —
   alternates 290 days of winter/spring storms with a 75-day rainless warm
   late-summer drydown (`_regime == "drydown"`), preceded by three 30 mm
   recharge pulses (15, 10 and 5 days before drydown onset) so both columns
   enter every drydown wetted rather than dry by chance of the storm draw.
   Placing both the end of spinup and the end of scoring after this dry spell
   limits carryover. Neither an annual minimum nor equal endpoint storage is
   assumed. The criterion accounts for measured storage changes in both
   columns.
3. Air temperature stays strictly above freezing (`>= 3.0 degC`) so snow-module
   differences do not confound subsurface root-zone storage buffering.

100 mm -> 320 mm (`Delta cap = 220 mm`) sits strictly above every packaged
adapter's top-horizon floor (including LISFLOOD's 50 mm surface layer and mHM's
87.7 mm tillage horizon) and matches the reference domain of
`mass/ungauged-basin-closure`.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

PERIOD_YEARS = 3
SPINUP_DAYS = 365
WET_DAYS_PER_YEAR = 290
DRYDOWN_DAYS_PER_YEAR = 365 - WET_DAYS_PER_YEAR
N_STEPS = PERIOD_YEARS * 365 + SPINUP_DAYS

CAPACITY_LOW_MM = 100.0
CAPACITY_HIGH_MM = 320.0
VARIANTS = ("capacity_low", "capacity_high")

STATIC = {
    "area_km2": 250.0,
    "soil_capacity_mm": CAPACITY_LOW_MM,
    "canopy_capacity_mm": 2.0,
    "degree_day_factor_mm_per_C_day": 3.2,
    "baseflow_coefficient": 0.008,
    "snow_threshold_degC": 0.0,
    "latitude_deg": 38.0,
    "elevation_m": 400.0,
}


def _weather(rng: np.random.Generator, n: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Out-of-phase wet-winter / dry-summer daily weather across 365-day water years."""
    day = np.arange(n)
    doy = day % 365

    p_wet = 0.30 + 0.14 * np.cos(2.0 * np.pi * (doy - 90.0) / 365.0)
    wet = rng.random(n) < p_wet
    pr = np.where(wet, rng.gamma(shape=1.15, scale=15.0, size=n), 0.0)
    for back in (15, 10, 5):
        pr[doy == WET_DAYS_PER_YEAR - back] += 30.0
    is_drydown = doy >= WET_DAYS_PER_YEAR
    pr[is_drydown] = 0.0

    seasonal_t = 16.0 - 7.0 * np.cos(2.0 * np.pi * (doy - 110.0) / 365.0)
    noise = np.zeros(n)
    innovation = rng.normal(0.0, 1.8, n)
    for t in range(1, n):
        noise[t] = 0.70 * noise[t - 1] + innovation[t]
    tas = np.maximum(seasonal_t + noise, 3.0)

    daylength = 1.0 - 0.32 * np.cos(2.0 * np.pi * (doy - 110.0) / 365.0)
    pet = np.maximum(0.4, 0.15 * (tas + 4.0)) * daylength
    regime = np.where(is_drydown, "drydown", "wet")
    return pr, tas, pet, regime


def generate(seed: int, variant: str = "capacity_low") -> tuple[pd.DataFrame, dict]:
    if variant not in VARIANTS:
        raise ValueError(f"unknown variant {variant!r}; expected one of {VARIANTS}")

    rng = np.random.default_rng(seed)
    pr, tas, pet, regime = _weather(rng, N_STEPS)

    static = dict(STATIC)
    if variant == "capacity_low":
        static["soil_capacity_mm"] = CAPACITY_LOW_MM
    else:
        static["soil_capacity_mm"] = CAPACITY_HIGH_MM

    time = pd.date_range("2001-10-01", periods=N_STEPS, freq="D")
    forcing = pd.DataFrame({
        "time": time.strftime("%Y-%m-%d"),
        "pr": np.round(pr, 6),
        "tas": np.round(tas, 6),
        "pet": np.round(pet, 6),
        "_regime": regime,
    })
    return forcing, static


if __name__ == "__main__":
    low_df, low_static = generate(1720417732, "capacity_low")
    high_df, high_static = generate(1720417732, "capacity_high")
    assert low_df.equals(high_df)
    scored = low_df.iloc[SPINUP_DAYS:]
    dry_mask = scored["_regime"] == "drydown"
    print(
        f"{N_STEPS} rows ({SPINUP_DAYS} spinup + {len(scored)} scored); "
        f"scored rain {scored['pr'].sum():.1f} mm, drydown rain {scored.loc[dry_mask, 'pr'].sum():.1f} mm; "
        f"soil_capacity_mm {low_static['soil_capacity_mm']} -> {high_static['soil_capacity_mm']} mm"
    )
