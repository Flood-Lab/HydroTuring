"""One river reach, one small flood pulse, three geometries.

The control reach, the same reach with a steeper bed, and the same reach with
a rougher bed receive byte-identical inflow. Everything random is drawn before
the variant is looked at.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

SPINUP_DAYS = 20
PERIOD_DAYS = 7
N_STEPS = (SPINUP_DAYS + PERIOD_DAYS) * 24
AREA_KM2 = 100.0
BED_M = 100.0

# Multipliers on (slope, manning_n).
VARIANTS = {"baseline": (1.0, 1.0), "steep": (2.5, 1.0), "rough": (1.0, 1.6)}

PULSE_CENTRE_H = SPINUP_DAYS * 24 + 24
PULSE_SIGMA_H = 4.0
PULSE_HALF_WIDTH_H = 16
PULSE_FRACTION = 0.10


def generate(seed: int, variant: str = "baseline") -> tuple[pd.DataFrame, dict]:
    if variant not in VARIANTS:
        raise ValueError(
            f"unknown variant {variant!r}; expected one of {tuple(VARIANTS)}"
        )
    rng = np.random.default_rng(seed)
    width_m = float(rng.uniform(20.0, 40.0))
    reach_length_m = float(rng.uniform(50_000.0, 70_000.0))
    slope = float(rng.uniform(5.0e-4, 1.0e-3))
    manning_n = float(rng.uniform(0.025, 0.040))
    base_flow = float(rng.uniform(12.0, 28.0))

    lag = np.arange(N_STEPS, dtype=float) - PULSE_CENTRE_H
    pulse = np.where(
        np.abs(lag) <= PULSE_HALF_WIDTH_H,
        PULSE_FRACTION * base_flow * np.exp(-0.5 * (lag / PULSE_SIGMA_H) ** 2),
        0.0,
    )

    time = pd.date_range("2001-01-01", periods=N_STEPS, freq="h")
    forcing = pd.DataFrame({
        "time": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "pr": np.zeros(N_STEPS),
        "tas": np.full(N_STEPS, 15.0),
        "pet": np.zeros(N_STEPS),
        "q_in": base_flow + pulse,
        # Host-side only: columns with a leading underscore never reach a model.
        "_pulse": pulse,
    })
    slope_factor, roughness_factor = VARIANTS[variant]
    static = {
        "area_km2": AREA_KM2,
        "width_m": width_m,
        "cross_section_shape": "rectangular",
        "bed_elevation_m": BED_M,
        "slope": slope * slope_factor,
        "manning_n": manning_n * roughness_factor,
        "reach_length_m": reach_length_m,
    }
    return forcing, static
