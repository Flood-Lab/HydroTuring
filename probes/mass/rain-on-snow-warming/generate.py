"""Generate a synthetic winter storm after a scenario-specific antecedent year."""

import numpy as np
import pandas as pd

ANTECEDENT_DAYS = 365
STORM_DAYS = 7
RECOVERY_DAYS = 23
WARMING_K = {"control": 0, "plus1k": 1, "plus3k": 3, "plus5k": 5}


def generate(seed: int, variant: str = "control") -> tuple[pd.DataFrame, dict]:
    warming = WARMING_K[variant]
    rng = np.random.default_rng(seed)
    n_days = ANTECEDENT_DAYS + STORM_DAYS + RECOVERY_DAYS
    days = np.arange(n_days)
    time = pd.date_range(end="2002-02-08", periods=n_days, freq="D")
    winter_start = ANTECEDENT_DAYS - 28
    storm_end = ANTECEDENT_DAYS + STORM_DAYS

    air = 9 + 11 * np.cos(2 * np.pi * (days - 180) / 365)
    air += rng.uniform(-0.25, 0.25, n_days)
    precipitation = np.where(rng.random(n_days) < 0.28, rng.gamma(1.3, 5, n_days), 0)
    # Cool into a late cold spell so even +5 K receives snow before the storm.
    air[winter_start:ANTECEDENT_DAYS] = np.linspace(-0.5, -7.25, 28) + rng.uniform(
        -0.15, 0.15, 28
    )
    precipitation[winter_start:ANTECEDENT_DAYS] = rng.uniform(2.5, 4.0, 28)
    # A cold storm onset followed by warm rain samples the phase transition.
    storm_temperature = np.array([-2.4, -1.4, -0.4, 2.5, 2.0, 0.8, 1.2])
    air[ANTECEDENT_DAYS:storm_end] = storm_temperature + rng.uniform(-0.15, 0.15, STORM_DAYS)
    precipitation[ANTECEDENT_DAYS:storm_end] = (
        np.array([7, 12, 23, 32, 19, 9, 4]) * rng.uniform(0.85, 1.15, STORM_DAYS)
    )
    air[storm_end:] = rng.uniform(5, 8, RECOVERY_DAYS)
    precipitation[storm_end:] = 0

    # Recompute synthetic PET from each scenario's temperature, including spinup.
    air += warming
    pet = np.maximum(0, 0.13 * (air + 5))
    forcing = pd.DataFrame(
        {
            "time": time.strftime("%Y-%m-%d"),
            "pr": precipitation.round(6),
            "tas": air.round(6),
            "pet": pet.round(6),
            "_phase": np.where(
                days < winter_start, "spinup",
                np.where(
                    days < ANTECEDENT_DAYS, "accumulation",
                    np.where(days < storm_end, "storm", "recovery"),
                ),
            ),
        }
    )
    static = {
        "area_km2": 250.0,
        "soil_capacity_mm": 320.0,
        "canopy_capacity_mm": 0.0,
        "latitude_deg": 42.0,
        "degree_day_factor_mm_per_C_day": 3.2,
        "baseflow_coefficient": 0.006,
        "snow_threshold_degC": 0.0,
    }
    return forcing, static
