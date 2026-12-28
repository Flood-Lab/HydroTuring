"""Paired bare dry soil-layer counterfactual perturbing areal heat capacity."""

from __future__ import annotations

import numpy as np
import pandas as pd

SPINUP_HOURS = 24
HEATING_HOURS = 12
RECOVERY_HOURS = 60
N_STEPS = SPINUP_HOURS + HEATING_HOURS + RECOVERY_HOURS

VARIANTS = ("low_cap", "high_cap")
CAPACITY_RATIO = 2.5


def generate(seed: int, variant: str = "low_cap") -> tuple[pd.DataFrame, dict]:
    """Return paired bare dry soil heating/recovery cases with 2.5x C_A ratio.

    All forcing and layer geometry/moisture parameters are drawn before
    branching on ``variant`` so ``low_cap`` and ``high_cap`` share
    byte-identical forcing, depth, initial temperature, porosity and initial
    water content; only ``soil_solid_heat_capacity`` (and hence
    ``soil_heat_capacity_areal``) scales by an exact factor of 2.5.
    """
    if variant not in VARIANTS:
        raise ValueError(f"unknown variant {variant!r}; expected one of {VARIANTS}")

    rng = np.random.default_rng(seed)
    depth = float(rng.uniform(0.10, 0.30))
    solid_cap_low = float(rng.uniform(1.2e6, 1.5e6))
    heating = float(rng.uniform(300.0, 450.0))
    temperature = float(rng.uniform(288.15, 298.15))

    porosity, water_content = 0.464, 0.005
    water_capacity, pore_air_capacity = 4.188e6, 1004.64
    vol_low = (
        (1.0 - porosity) * solid_cap_low
        + water_content * water_capacity
        + (porosity - water_content) * pore_air_capacity
    )

    if variant == "low_cap":
        volumetric_capacity = vol_low
        solid_capacity = solid_cap_low
    else:
        volumetric_capacity = CAPACITY_RATIO * vol_low
        solid_capacity = (
            volumetric_capacity
            - water_content * water_capacity
            - (porosity - water_content) * pore_air_capacity
        ) / (1.0 - porosity)

    time = pd.date_range("2000-07-01T06:00:00", periods=N_STEPS, freq="h")
    shortwave = np.zeros(N_STEPS)
    shortwave[SPINUP_HOURS:SPINUP_HOURS + HEATING_HOURS] = heating
    forcing = pd.DataFrame({
        "time": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "pr": 0.0,
        "tas": temperature - 273.15,
        "pet": 0.0,
        "rsds": shortwave,
        "rlds": 5.670374419e-8 * temperature**4,
        "sfcWind": 2.0,
        "huss": 0.0,
        "ps": 101325.0,
        "_phase": (
            ["spinup"] * SPINUP_HOURS
            + ["heating"] * HEATING_HOURS
            + ["recovery"] * RECOVERY_HOURS
        ),
    })
    static = {
        "area_km2": 1.0,
        "canopy_capacity_mm": 0.0,
        "soil_layer_depth_m": depth,
        "soil_heat_capacity_areal": volumetric_capacity * depth,
        "soil_temperature_initial": temperature,
        "soil_solid_heat_capacity": solid_capacity,
        "soil_porosity": porosity,
        "soil_water_content_initial": water_content,
        "soil_water_heat_capacity": water_capacity,
        "soil_pore_air_heat_capacity": pore_air_capacity,
    }
    return forcing, static
