"""Synthetic generator for energy/vpd-evaporative-response.

Produces three deterministic hourly (`PT1H`) variants (`windy_dry`, `dry_air`,
and `humid`) over a warm, snow-free bare wet soil surface (`canopy_capacity_mm
= 0.0`). All three variants share byte-identical precipitation, air
temperature, downward shortwave and longwave radiation, surface pressure,
potential evaporation, emissivity, and static parameters, varying only
atmospheric specific humidity (`huss`) via exact Clausius-Clapeyron saturation
vapor pressure and wind speed (`sfcWind`).
"""

from __future__ import annotations

import numpy as np
import pandas as pd

SPINUP_DAYS = 5
PERIOD_DAYS = 10
TOTAL_HOURS = (SPINUP_DAYS + PERIOD_DAYS) * 24

EPSILON_WATER = 0.62198  # Ratio of molecular weights Rv/Rd (water vapor / dry air)

VARIANT_SPECS = {
    "humid": (0.85, 1.5),
    "dry_air": (0.35, 1.5),
    "windy_dry": (0.35, 5.0),
}


def saturation_vapor_pressure_pa(tas_c: np.ndarray) -> np.ndarray:
    """Saturation vapor pressure over liquid water (Pa), Alduchov-Eskridge."""
    return 610.94 * np.exp((17.625 * tas_c) / (tas_c + 243.04))


def generate(seed: int, variant: str = "windy_dry") -> tuple[pd.DataFrame, dict]:
    if variant not in VARIANT_SPECS:
        raise ValueError(
            f"unknown variant '{variant}'; expected one of {tuple(VARIANT_SPECS)}"
        )

    rng = np.random.default_rng(seed)

    # Draw every random surface and meteorological parameter before branching
    # on variant so radiation, temperature, rainfall, pressure, and static
    # properties are bit-identical across all three runs.
    area_km2 = float(rng.uniform(80.0, 250.0))
    eps = float(rng.uniform(0.95, 0.99))
    t_mean = float(rng.uniform(20.0, 26.0))
    t_amp = float(rng.uniform(3.5, 5.5))
    sw_peak = float(rng.uniform(650.0, 850.0))
    lw_base = float(rng.uniform(330.0, 370.0))
    lw_amp = float(rng.uniform(15.0, 30.0))
    ps_pa = float(rng.uniform(98_500.0, 101_800.0))
    night_rain_mm_h = float(rng.uniform(4.5, 5.5))
    n_days = SPINUP_DAYS + PERIOD_DAYS
    cloud_daily = rng.uniform(0.85, 1.0, size=n_days)

    hours = np.arange(TOTAL_HOURS, dtype=float)
    hod = hours % 24.0
    day_idx = (hours // 24.0).astype(int)

    # Diurnal air temperature peaking near 15:00 local solar time (strictly > 14 degC).
    tas = t_mean - t_amp * np.cos(2.0 * np.pi * (hod - 3.0) / 24.0)

    # Daytime shortwave (06:00-18:00) and smooth downward longwave.
    solar = np.sin(np.pi * (hod - 6.0) / 12.0)
    rsds = np.where((hod >= 6.0) & (hod <= 18.0), sw_peak * cloud_daily[day_idx] * np.maximum(solar, 0.0), 0.0)
    rlds = lw_base - lw_amp * np.cos(2.0 * np.pi * (hod - 3.0) / 24.0)

    # Nightly recharge rain during 00:00-03:00 (18-22 mm/day) keeps the bare
    # wet surface well supplied with water across all three demand regimes.
    pr = np.where(hod < 4.0, night_rain_mm_h * 24.0, 0.0)
    ps = np.full(TOTAL_HOURS, ps_pa, dtype=float)
    pet = np.full(TOTAL_HOURS, 6.5, dtype=float)

    rh, wind_ms = VARIANT_SPECS[variant]
    es_pa = saturation_vapor_pressure_pa(tas)
    ea_pa = rh * es_pa
    huss = (EPSILON_WATER * ea_pa) / (ps - (1.0 - EPSILON_WATER) * ea_pa)
    sfc_wind = np.full(TOTAL_HOURS, wind_ms, dtype=float)

    times = pd.date_range("2001-06-01", periods=TOTAL_HOURS, freq="h")
    forcing = pd.DataFrame(
        {
            "time": times.strftime("%Y-%m-%dT%H:%M:%S"),
            "pr": np.round(pr, 6),
            "tas": np.round(tas, 4),
            "pet": np.round(pet, 4),
            "rsds": np.round(rsds, 4),
            "rlds": np.round(rlds, 4),
            "huss": np.round(huss, 7),
            "sfcWind": np.round(sfc_wind, 4),
            "ps": np.round(ps, 2),
        }
    )

    static = {
        "area_km2": round(area_km2, 2),
        "soil_capacity_mm": 300.0,
        "canopy_capacity_mm": 0.0,
        "eps": round(eps, 4),
        "latitude_deg": 35.0,
        "elevation_m": round(max(0.0, (101_325.0 - ps_pa) / 11.8), 1),
        "soil_temperature_initial": round(t_mean + 273.15, 2),
        "soil_water_content_initial": 0.38,
    }
    return forcing, static
