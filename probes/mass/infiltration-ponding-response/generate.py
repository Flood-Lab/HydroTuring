"""Synthetic generator for mass/infiltration-ponding-response.

Produces two deterministic daily variants (`ponding` and `sub_ponding`) on a
warm, snow-free catchment. Both variants share identical spin-up (ending with a
45-day rainless drydown to establish a dry soil wetting deficit), identical air
temperature, identical potential evaporation, and identical static parameters.
During the scored 120-day window, an isolated eight-day storm of constant
rainfall intensity is divided into two equal four-day stretches (`early_storm`
and `late_storm`) under minimal evaporative demand, followed by a 102-day
rainless `recession`. Only the constant storm intensity differs between
`ponding` (exceeding soil wetting capacity) and `sub_ponding` (roughly one-fifth
as intense).
"""

from __future__ import annotations

import numpy as np
import pandas as pd

SPINUP_DAYS = 365
PERIOD_DAYS = 120
TOTAL_DAYS = SPINUP_DAYS + PERIOD_DAYS
PRE_STORM_DAYS = 10
EARLY_STORM_DAYS = 4
LATE_STORM_DAYS = 4
VARIANTS = ("ponding", "sub_ponding")


def generate(seed: int, variant: str = "ponding") -> tuple[pd.DataFrame, dict]:
    if variant not in VARIANTS:
        raise ValueError(
            f"unknown variant '{variant}'; expected one of {VARIANTS}"
        )

    rng = np.random.default_rng(seed)

    # Draw every seeded catchment and weather parameter before branching on
    # variant so both counterfactuals see bit-identical background forcing.
    area_km2 = float(rng.uniform(80.0, 300.0))
    soil_cap = float(rng.uniform(160.0, 260.0))
    canopy_cap = float(rng.uniform(0.0, 1.5))
    k_base = float(rng.uniform(0.015, 0.035))
    t_mean = float(rng.uniform(17.0, 23.0))
    t_amp = float(rng.uniform(2.5, 4.0))
    pet_dry = float(rng.uniform(4.0, 5.5))
    pet_storm = float(rng.uniform(0.15, 0.35))
    pet_recess = float(rng.uniform(2.5, 4.0))

    # Spin-up weather: 320 days of intermittent rain followed by a 45-day
    # rainless warm drydown that depletes antecedent soil moisture.
    pr = np.zeros(TOTAL_DAYS, dtype=float)
    wet_mask = rng.random(320) < 0.25
    spinup_rain = rng.uniform(4.0, 14.0, size=320)
    pr[:320] = np.where(wet_mask, spinup_rain, 0.0)
    pr[320:SPINUP_DAYS] = 0.0

    days = np.arange(TOTAL_DAYS, dtype=float)
    tas = t_mean + t_amp * np.sin(2.0 * np.pi * days / 365.0)
    pet = np.full(TOTAL_DAYS, pet_dry, dtype=float)

    storm_start = SPINUP_DAYS + PRE_STORM_DAYS
    late_start = storm_start + EARLY_STORM_DAYS
    recess_start = late_start + LATE_STORM_DAYS

    pet[storm_start:recess_start] = pet_storm
    pet[recess_start:] = pet_recess

    # Constant storm intensities: heavy `ponding` storm delivers 360-520 mm
    # over 8 days (exceeding soil capacity and wetting deficit); `sub_ponding`
    # delivers 18%-24% of that rate over the same duration.
    i_ponding = float(rng.uniform(45.0, 65.0))
    sub_ratio = float(rng.uniform(0.18, 0.24))
    i_sub_ponding = sub_ratio * i_ponding

    storm_rate = i_ponding if variant == "ponding" else i_sub_ponding
    pr[storm_start:recess_start] = storm_rate

    phase = np.full(TOTAL_DAYS, "spinup", dtype=object)
    phase[SPINUP_DAYS:storm_start] = "pre_storm"
    phase[storm_start:late_start] = "early_storm"
    phase[late_start:recess_start] = "late_storm"
    phase[recess_start:] = "recession"

    dates = pd.date_range("2000-01-01", periods=TOTAL_DAYS, freq="D")
    forcing = pd.DataFrame(
        {
            "time": dates.strftime("%Y-%m-%d"),
            "pr": np.round(pr, 6),
            "tas": np.round(tas, 4),
            "pet": np.round(pet, 4),
            "_phase": phase,
        }
    )

    static = {
        "area_km2": round(area_km2, 2),
        "soil_capacity_mm": round(soil_cap, 2),
        "canopy_capacity_mm": round(canopy_cap, 2),
        "degree_day_factor_mm_per_C_day": 3.0,
        "baseflow_coefficient": round(k_base, 4),
        "snow_threshold_degC": 0.0,
        "width_m": 20.0,
        "cross_section_shape": "rectangular",
        "bed_elevation_m": 100.0,
        "slope": 0.0015,
        "manning_n": 0.035,
        "reach_length_m": 5000.0,
    }
    return forcing, static
