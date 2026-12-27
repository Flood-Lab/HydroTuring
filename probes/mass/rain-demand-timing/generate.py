"""Forcing generator for mass/rain-demand-timing: the same rain, in step with
evaporative demand or half a year out of it.

Deterministic given a seed and a variant. Both variants share the spinup,
the air temperature and the potential evaporation exactly, and every scored
year carries exactly the same rain: `anti_phase` is `in_phase` with each
scored year's rain rotated by 182 days, a permutation of the same daily
values. What changes is only when the rain falls relative to the demand.

The scored rain is wettest in midsummer, when demand peaks, so in `in_phase`
much of it meets an atmosphere ready to take it back. Rotated, the same
storms fall in the low-demand half of the year, fill the soil and run off.
The spinup rain has no season, so both variants enter the window from the
same state.

Rows, not calendar dates, define the years: the seasonal cycles use
`day % 365` and each scored year is the block of 365 rows after the spinup,
so leap days move the timestamps and nothing else. The catchment is warm
enough that snow cannot shift the timing.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

PERIOD_YEARS = 10
SPINUP_DAYS = 365
N_STEPS = PERIOD_YEARS * 365 + SPINUP_DAYS
ROTATION_DAYS = 182

VARIANTS = ("in_phase", "anti_phase")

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
    """Temperature-driven demand with a daylength factor, as the other probes use."""
    daylength = 1.0 + 0.35 * np.cos(2 * np.pi * (doy - 172) / 365)
    return np.maximum(0.0, 0.13 * (tas + 5.0)) * daylength


def generate(seed: int, variant: str = "in_phase") -> tuple[pd.DataFrame, dict]:
    if variant not in VARIANTS:
        raise ValueError(f"unknown variant {variant!r}; expected one of {VARIANTS}")

    rng = np.random.default_rng(seed)
    day = np.arange(N_STEPS)
    doy = day % 365

    # Everything drawn from the seed happens here, before the branch.
    seasonal_wet = 0.25 + 0.18 * np.cos(2 * np.pi * (doy - 196) / 365)
    p_wet = np.where(day < SPINUP_DAYS, 0.25, seasonal_wet)
    wet = rng.random(N_STEPS) < p_wet
    pr = np.where(wet, rng.gamma(shape=0.7, scale=13.0, size=N_STEPS), 0.0)

    seasonal = 16.0 - 6.0 * np.cos(2 * np.pi * (doy - 15) / 365)
    noise = np.zeros(N_STEPS)
    innovation = rng.normal(0.0, 2.0, N_STEPS)
    for t in range(1, N_STEPS):
        noise[t] = 0.72 * noise[t - 1] + innovation[t]
    tas = seasonal + noise
    pet = potential_evaporation(tas, doy)

    # --- the perturbation ---------------------------------------------------
    # Rotate each scored year's rain within its own block of 365 rows. A
    # permutation keeps every value, so each year's total and the record's
    # total are the same to the last bit; only the timing moves.
    if variant == "anti_phase":
        pr = pr.copy()
        for year in range(PERIOD_YEARS):
            start = SPINUP_DAYS + 365 * year
            pr[start:start + 365] = np.roll(pr[start:start + 365], ROTATION_DAYS)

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


if __name__ == "__main__":
    a, _ = generate(20261215, "in_phase")
    b, _ = generate(20261215, "anti_phase")
    scored = slice(SPINUP_DAYS, None)
    print(f"{N_STEPS} steps; rain {a['pr'][scored].sum() / PERIOD_YEARS:.0f} mm/yr, "
          f"pet {a['pet'][scored].sum() / PERIOD_YEARS:.0f} mm/yr, "
          f"{int((a['tas'] < 0).sum())} sub-zero days")
    assert np.array_equal(np.sort(a["pr"][scored]), np.sort(b["pr"][scored]))
    assert a["pet"].equals(b["pet"]) and a["tas"].equals(b["tas"])
    assert a["pr"][:SPINUP_DAYS].equals(b["pr"][:SPINUP_DAYS])
    print("same rain, same demand, same spinup; only the timing differs")
