"""One river reach, one settled base flow, two flood-wave amplitudes.

Both variants share byte-identical reach geometry (width, slope, Manning
roughness, reach length), identical 20-day constant base-flow spinup, and
identical flood-wave shape and timing; only the peak flood amplitude above
base flow changes:

* ``small_wave``: ``0.15 * base_flow`` (near-linear small perturbation)
* ``large_wave``: ``3.00 * base_flow`` (finite-amplitude subcritical flood)

All random draws happen before branching on ``variant``.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

SPINUP_DAYS = 20
PERIOD_DAYS = 7
N_STEPS = (SPINUP_DAYS + PERIOD_DAYS) * 24
AREA_KM2 = 100.0
BED_M = 100.0

# Flood-wave peak amplitude as a multiple of base_flow.
VARIANTS = {
    "small_wave": 0.15,
    "large_wave": 3.00,
}

# Smooth Gaussian wave centred 36 hours into the scored window (12 pre-pulse
# baseline hours, 49-hour support, and > 100 hours of post-wave tail so the
# entire hydrograph exits and storage returns to base flow).
PULSE_CENTRE_H = SPINUP_DAYS * 24 + 36
PULSE_SIGMA_H = 8.0
PULSE_HALF_WIDTH_H = 24


def generate(seed: int, variant: str = "small_wave") -> tuple[pd.DataFrame, dict]:
    if variant not in VARIANTS:
        raise ValueError(
            f"unknown variant {variant!r}; expected one of {tuple(VARIANTS)}"
        )

    rng = np.random.default_rng(seed)
    width_m = float(rng.uniform(22.0, 38.0))
    reach_length_m = float(rng.uniform(25_000.0, 40_000.0))
    slope = float(rng.uniform(5.0e-4, 1.0e-3))
    manning_n = float(rng.uniform(0.025, 0.040))
    base_flow = float(rng.uniform(12.0, 24.0))

    lag = np.arange(N_STEPS, dtype=float) - PULSE_CENTRE_H
    shape = np.where(
        np.abs(lag) <= PULSE_HALF_WIDTH_H,
        np.exp(-0.5 * (lag / PULSE_SIGMA_H) ** 2),
        0.0,
    )
    pulse = VARIANTS[variant] * base_flow * shape

    time = pd.date_range("2001-01-01", periods=N_STEPS, freq="h")
    forcing = pd.DataFrame({
        "time": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "pr": np.zeros(N_STEPS),
        "tas": np.full(N_STEPS, 15.0),
        "pet": np.zeros(N_STEPS),
        "q_in": base_flow + pulse,
        # Host-side only: stripped before staging model inputs.
        "_pulse": pulse,
    })
    static = {
        "area_km2": AREA_KM2,
        "width_m": width_m,
        "cross_section_shape": "rectangular",
        "bed_elevation_m": BED_M,
        "slope": slope,
        "manning_n": manning_n,
        "reach_length_m": reach_length_m,
    }
    return forcing, static
