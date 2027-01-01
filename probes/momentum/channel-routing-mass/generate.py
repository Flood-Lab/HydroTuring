"""Synthetic generator for momentum/channel-routing-mass.

Produces two deterministic hourly variants (`reference` and `rough`) on one
prismatic rectangular river reach carrying byte-identical prescribed inflow
`q_in`, width, slope, and reach length, differing only in Manning roughness
(`manning_n_rough = 1.8 * manning_n_ref`). Land-surface forcing columns are
kept strictly dry (`pr = 0`, `pet = 0`, `tas = 15.0`) so full-catchment models
with native river-routing paths (such as `wflow_sbm`) isolate the reach control
volume cleanly.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

SPINUP_DAYS = 5
PERIOD_DAYS = 5
SPINUP_HOURS = SPINUP_DAYS * 24
PERIOD_HOURS = PERIOD_DAYS * 24
TOTAL_HOURS = SPINUP_HOURS + PERIOD_HOURS

PRE_FLOOD_HOURS = 12
FLOOD_HOURS = 24
FILL_HOURS = 18

AREA_KM2 = 100.0
BED_ELEVATION_M = 100.0
ROUGHNESS_FACTOR = 1.8
VARIANTS = ("reference", "rough")


def generate(seed: int, variant: str = "reference") -> tuple[pd.DataFrame, dict]:
    if variant not in VARIANTS:
        raise ValueError(f"unknown variant '{variant}'; expected one of {VARIANTS}")

    rng = np.random.default_rng(seed)

    # Draw every random reach and flood parameter before branching on variant
    # so both runs see byte-identical inflow and reach geometry except manning_n.
    width_m = float(rng.uniform(40.0, 65.0))
    slope = float(rng.uniform(6.0e-4, 1.4e-3))
    manning_n_ref = float(rng.uniform(0.024, 0.034))
    reach_length_m = float(rng.uniform(14_000.0, 22_000.0))
    base_flow = float(rng.uniform(15.0, 25.0))
    amplitude = float(rng.uniform(18.0, 32.0))

    flood_start = SPINUP_HOURS + PRE_FLOOD_HOURS
    flood_end = flood_start + FLOOD_HOURS
    fill_end = flood_start + FILL_HOURS

    hours = np.arange(TOTAL_HOURS, dtype=float)
    in_flood = (hours >= flood_start) & (hours < flood_end)
    flood = np.zeros(TOTAL_HOURS, dtype=float)
    flood[in_flood] = 0.5 * amplitude * (
        1.0 - np.cos(2.0 * np.pi * (hours[in_flood] - flood_start) / FLOOD_HOURS)
    )
    q_in = base_flow + flood

    phase = np.full(TOTAL_HOURS, "spinup", dtype=object)
    phase[SPINUP_HOURS:flood_start] = "pre_flood"
    phase[flood_start:fill_end] = "fill"
    phase[fill_end:] = "drain"

    times = pd.date_range("2001-01-01", periods=TOTAL_HOURS, freq="h")
    forcing = pd.DataFrame(
        {
            "time": times.strftime("%Y-%m-%dT%H:%M:%S"),
            "pr": np.zeros(TOTAL_HOURS, dtype=float),
            "tas": np.full(TOTAL_HOURS, 15.0, dtype=float),
            "pet": np.zeros(TOTAL_HOURS, dtype=float),
            "q_in": np.round(q_in, 6),
            "_phase": phase,
        }
    )

    manning_n = manning_n_ref if variant == "reference" else manning_n_ref * ROUGHNESS_FACTOR
    static = {
        "area_km2": AREA_KM2,
        "width_m": round(width_m, 4),
        "cross_section_shape": "rectangular",
        "bed_elevation_m": BED_ELEVATION_M,
        "slope": round(slope, 7),
        "manning_n": round(manning_n, 6),
        "reach_length_m": round(reach_length_m, 2),
    }
    return forcing, static
