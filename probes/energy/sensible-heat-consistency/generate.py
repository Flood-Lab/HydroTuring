"""Seeded hourly forcing for a warm, dry bare-soil sensible-heat exchange case.

Timestamps label interval starts in local solar time (48 h spinup + 72 h scored).
Meteorological forcing fields are constant within each one-hour interval.
Precipitation is zero and canopy capacity is zero so models run on a snow-free,
dry bare-soil surface under varying radiation and wind.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

SPINUP_DAYS = 2
PERIOD_DAYS = 3
STEPS_PER_DAY = 24
N_STEPS = (SPINUP_DAYS + PERIOD_DAYS) * STEPS_PER_DAY


def generate(seed: int) -> tuple[pd.DataFrame, dict]:
    rng = np.random.default_rng(seed)
    time = pd.date_range("2000-07-01T00:00:00", periods=N_STEPS, freq="h")
    hours = np.arange(N_STEPS)

    daylight = np.maximum(np.sin(2.0 * np.pi * ((hours % 24) - 6.0) / 24.0), 0.0)
    peak_sw = float(rng.uniform(450.0, 650.0))
    rsds = peak_sw * daylight

    rlds_const = float(rng.uniform(290.0, 330.0))
    rlds = np.full(N_STEPS, rlds_const, dtype=float)

    t_mean = float(rng.uniform(288.0, 293.0))
    t_amp = float(rng.uniform(3.0, 5.0))
    air_k = t_mean + t_amp * np.sin(2.0 * np.pi * ((hours % 24) - 8.0) / 24.0)
    tas = air_k - 273.15

    wind = rng.uniform(1.0, 6.0, size=N_STEPS)
    ps = np.full(N_STEPS, 100000.0, dtype=float)
    huss = np.full(N_STEPS, 0.003, dtype=float)

    forcing = pd.DataFrame(
        {
            "time": time.strftime("%Y-%m-%dT%H:%M:%S"),
            "pr": 0.0,
            "tas": np.round(tas, 6),
            "pet": 0.0,
            "rsds": np.round(rsds, 6),
            "rlds": np.round(rlds, 6),
            "sfcWind": np.round(wind, 6),
            "huss": huss,
            "ps": ps,
        }
    )
    static = {
        "area_km2": 1.0,
        "canopy_capacity_mm": 0.0,
        "soil_porosity": 0.464,
        "soil_water_content_initial": 0.005,
        "soil_temperature_initial": round(float(air_k[0]), 4),
    }
    return forcing, static


if __name__ == "__main__":
    frame, static = generate(20261101)
    print(f"{len(frame)} hourly rows: {SPINUP_DAYS} spinup + {PERIOD_DAYS} scored days")
    print(f"Air temperature: {frame['tas'].min():.1f} to {frame['tas'].max():.1f} degC")
    print(f"Peak rsds: {frame['rsds'].max():.1f} W/m2, rlds: {frame['rlds'].iloc[0]:.1f} W/m2")
    print(f"Wind: {frame['sfcWind'].min():.2f} to {frame['sfcWind'].max():.2f} m/s")
