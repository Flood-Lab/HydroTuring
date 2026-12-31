"""Three-variant steady-flow generator testing gravity-friction compensation."""

from __future__ import annotations

import numpy as np
import pandas as pd

SPINUP_DAYS = 365
BASEFLOW_COEFFICIENT_PER_DAY = 0.006
STEADY_DAYS = 90
SETTLING_TIME_CONSTANTS = 5.0
SETTLING_DAYS = int(np.ceil(
    SETTLING_TIME_CONSTANTS / BASEFLOW_COEFFICIENT_PER_DAY
))
PLATEAU_DAYS = SETTLING_DAYS + STEADY_DAYS
PERIOD_DAYS = 3 * PLATEAU_DAYS
N_STEPS = PERIOD_DAYS + SPINUP_DAYS

VARIANTS = ("base", "compensated", "steep")
SLOPE_SCALE = 4.0
ROUGHNESS_SCALE = 2.0


def generate(seed: int, variant: str = "base") -> tuple[pd.DataFrame, dict]:
    """Return low, medium and high steady-flow plateaus for one reach variant.

    All forcing and catchment attributes are drawn before branching on
    ``variant`` so the three variants share byte-identical weather, width,
    datum and catchment geometry and differ only in ``(slope, manning_n)``:

    - ``base``: ``(S_0, n_0)``
    - ``compensated``: ``(4 * S_0, 2 * n_0)`` (preserves ``n / sqrt(S_0)``)
    - ``steep``: ``(4 * S_0, n_0)`` (uncompensated slope excitation arm)
    """
    if variant not in VARIANTS:
        raise ValueError(f"unknown variant {variant!r}; expected one of {VARIANTS}")

    rng = np.random.default_rng(seed)
    pet = float(rng.uniform(1.2, 2.4))
    tas = float(rng.uniform(12.0, 19.0))

    effective_low = float(rng.uniform(1.0, 1.8))
    effective = {
        "low": effective_low,
        "medium": 2.0 * effective_low,
        "high": 4.0 * effective_low,
    }
    labels = np.concatenate([
        np.full(SPINUP_DAYS, "spinup", dtype=object),
        np.full(PLATEAU_DAYS, "low", dtype=object),
        np.full(PLATEAU_DAYS, "medium", dtype=object),
        np.full(PLATEAU_DAYS, "high", dtype=object),
    ])
    pr = np.concatenate([
        np.full(SPINUP_DAYS, pet + effective["low"]),
        np.full(PLATEAU_DAYS, pet + effective["low"]),
        np.full(PLATEAU_DAYS, pet + effective["medium"]),
        np.full(PLATEAU_DAYS, pet + effective["high"]),
    ])

    time = pd.date_range("2000-01-01", periods=N_STEPS, freq="D")
    forcing = pd.DataFrame({
        "time": time.strftime("%Y-%m-%d"),
        "pr": pr,
        "tas": np.full(N_STEPS, tas),
        "pet": np.full(N_STEPS, pet),
        "_plateau": labels,
    })

    area_km2 = float(rng.uniform(80.0, 320.0))
    soil_capacity_mm = float(rng.uniform(220.0, 380.0))
    canopy_capacity_mm = float(rng.uniform(1.5, 3.0))
    width_m = float(rng.uniform(90.0, 160.0))
    bed_elevation_m = float(rng.uniform(25.0, 180.0))
    reach_length_m = float(rng.uniform(3000.0, 8000.0))

    # Base hydraulics chosen so 4 * S_0 <= 2.4e-3 keeps even the steepest
    # smooth arm strictly subcritical (Fr < 0.52) across the sampling box.
    base_slope = float(rng.uniform(2.0e-4, 6.0e-4))
    base_roughness = float(rng.uniform(0.025, 0.038))

    if variant == "base":
        slope = base_slope
        manning_n = base_roughness
    elif variant == "compensated":
        slope = SLOPE_SCALE * base_slope
        manning_n = ROUGHNESS_SCALE * base_roughness
    else:  # steep
        slope = SLOPE_SCALE * base_slope
        manning_n = base_roughness

    static = {
        "area_km2": area_km2,
        "soil_capacity_mm": soil_capacity_mm,
        "canopy_capacity_mm": canopy_capacity_mm,
        "degree_day_factor_mm_per_C_day": 3.2,
        "baseflow_coefficient": BASEFLOW_COEFFICIENT_PER_DAY,
        "snow_threshold_degC": 0.0,
        "latitude_deg": 38.0,
        "width_m": width_m,
        "cross_section_shape": "rectangular",
        "bed_elevation_m": bed_elevation_m,
        "slope": slope,
        "manning_n": manning_n,
        "reach_length_m": reach_length_m,
    }
    return forcing, static
