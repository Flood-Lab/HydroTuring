"""One flood routed through a short and a long reach that add no water.

Both reaches receive byte-identical inflow and differ in length alone.
Everything random is drawn before the variant is looked at.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

SPINUP_DAYS = 20
PERIOD_DAYS = 6
SETTLED_HOURS = 24
N_STEPS = (SPINUP_DAYS + PERIOD_DAYS) * 24
FLOOD_START = SPINUP_DAYS * 24 + SETTLED_HOURS
LENGTHS = {"short": 4_000.0, "long": 20_000.0}
AREA_KM2 = 100.0
BED_M = 100.0


def generate(seed: int, variant: str = "short") -> tuple[pd.DataFrame, dict]:
    if variant not in LENGTHS:
        raise ValueError(f"unknown variant {variant!r}; expected one of {tuple(LENGTHS)}")
    rng = np.random.default_rng(seed)
    width_m = float(rng.uniform(60.0, 90.0))
    slope = float(rng.uniform(8.0e-4, 2.0e-3))
    manning_n = float(rng.uniform(0.028, 0.038))
    base_flow = float(rng.uniform(8.0, 14.0))
    amplitude = float(rng.uniform(20.0, 45.0))
    rise = int(rng.integers(4, 9))
    fall = 2 * rise

    hours = np.arange(N_STEPS, dtype=float) - FLOOD_START
    flood = amplitude * np.clip(np.minimum(hours / rise, (rise + fall - hours) / fall), 0.0, None)

    time = pd.date_range("2001-01-01", periods=N_STEPS, freq="h")
    forcing = pd.DataFrame({
        "time": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "pr": np.zeros(N_STEPS),
        "tas": np.full(N_STEPS, 15.0),
        "pet": np.zeros(N_STEPS),
        "q_in": base_flow + flood,
        # Host-side only: columns with a leading underscore never reach a model.
        "_flood": flood,
    })
    static = {
        "area_km2": AREA_KM2,
        "width_m": width_m,
        "cross_section_shape": "rectangular",
        "bed_elevation_m": BED_M,
        "slope": slope,
        "manning_n": manning_n,
        "reach_length_m": LENGTHS[variant],
    }
    return forcing, static
