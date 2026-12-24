"""Forcing generator for mass/snow-cooling-response: the same precipitation
under colder and colder winters. Five scored years hold four complete water years.

Deterministic given a seed and a variant. All variants share the spinup, the
precipitation and the potential evaporation exactly; `cool1`, `cool2` and
`cool4` take 1, 2 and 4 degrees off every scored cold-season day (day of
year 305 to 119, early November to April). Colder winters over the same
precipitation turn more of it into snow and hold it longer, so the water
leaves later in the year: averaged over the water years, the runoff has to move later,
and the winter runoff has to fall.

The weather is phase-counterfactual's continental climate, about 850 mm of
precipitation a year with a fifth of the days below freezing. Demand is not
recomputed from the cooler air, so that only the phase and the melt can
change. Rows define the years (`day % 365`), as in the other synthetic probes.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

PERIOD_YEARS = 5
SPINUP_DAYS = 365
N_STEPS = PERIOD_YEARS * 365 + SPINUP_DAYS

VARIANTS = ("control", "cool1", "cool2", "cool4")
COOLING_DEGC = {"control": 0.0, "cool1": 1.0, "cool2": 2.0, "cool4": 4.0}
COLD_SEASON = (305, 120)  # day of year: from early November, to before May

STATIC = {
    "area_km2": 250.0,
    "soil_capacity_mm": 320.0,
    "canopy_capacity_mm": 2.0,
    "degree_day_factor_mm_per_C_day": 3.2,
    "baseflow_coefficient": 0.006,
    "snow_threshold_degC": 0.0,
    "latitude_deg": 44.0,
}


def _weather(rng: np.random.Generator, n: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Continental daily weather with a real winter, as phase-counterfactual uses."""
    day = np.arange(n)
    doy = day % 365
    p_wet = 0.25 + 0.12 * np.cos(2 * np.pi * (doy - 30) / 365)
    wet = rng.random(n) < p_wet
    pr = np.where(wet, rng.gamma(shape=0.7, scale=13.0, size=n), 0.0)
    seasonal = 9.0 - 12.0 * np.cos(2 * np.pi * (doy - 15) / 365)
    noise = np.zeros(n)
    innovation = rng.normal(0.0, 2.6, n)
    for t in range(1, n):
        noise[t] = 0.72 * noise[t - 1] + innovation[t]
    tas = seasonal + noise
    daylength = 1.0 + 0.35 * np.cos(2 * np.pi * (doy - 172) / 365)
    pet = np.maximum(0.0, 0.13 * (tas + 5.0)) * daylength
    return pr, tas, pet


def cold_season(n: int) -> np.ndarray:
    """Scored rows in the cold season, the ones a variant cools."""
    day = np.arange(n)
    doy = day % 365
    return ((doy >= COLD_SEASON[0]) | (doy < COLD_SEASON[1])) & (day >= SPINUP_DAYS)


def generate(seed: int, variant: str = "control") -> tuple[pd.DataFrame, dict]:
    if variant not in VARIANTS:
        raise ValueError(f"unknown variant {variant!r}; expected one of {VARIANTS}")
    rng = np.random.default_rng(seed)
    pr, tas, pet = _weather(rng, N_STEPS)
    tas = tas - COOLING_DEGC[variant] * cold_season(N_STEPS)
    time = pd.date_range("2000-01-01", periods=N_STEPS, freq="D")
    forcing = pd.DataFrame(
        {
            "time": time.strftime("%Y-%m-%d"),
            "pr": np.round(pr, 6),
            "tas": np.round(tas, 6),
            "pet": np.round(pet, 6),
        }
    )
    return forcing, dict(STATIC)


if __name__ == "__main__":
    c, _ = generate(20261215, "control")
    s = slice(SPINUP_DAYS, None)
    print(f"{N_STEPS} steps; precipitation {c['pr'][s].sum() / PERIOD_YEARS:.0f} mm/yr, "
          f"{(c['tas'][s] < 0).mean():.0%} of scored days below freezing")
    for v in VARIANTS[1:]:
        o, _ = generate(20261215, v)
        assert c["pr"].equals(o["pr"]) and c["pet"].equals(o["pet"])
        print(f"{v}: {(o['tas'][s] < 0).mean():.0%} of scored days below freezing")
