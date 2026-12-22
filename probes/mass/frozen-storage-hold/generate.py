"""Forcing generator for mass/frozen-storage-hold: the same added snowfall under
a hard freeze and under a mild spell.

Deterministic given a seed and a variant. One spinup water year, then one scored
water year from 1 October. Early in that winter there is a spell of 65 to 80
days. Four variants cross two prescribed changes inside it:

    cold         every day of the spell at -8 C or colder
    cold_added   the same air, plus 150 mm in five falls early in the spell
    mild         every day of the spell at +4 C
    mild_added   the same mild air, plus the same 150 mm

Nothing else differs. Precipitation is identical between `cold` and `mild` and
between the two added variants, and potential evaporation is identical in all
four: it is computed once, from the cold air, so that the demand cannot carry
any of the signal. Everything is drawn from the seed before the variant is read.

October and November of the scored year are scaled to 400 mm whatever was drawn,
so that the soil is near capacity when the spell starts and added rain has to
show in the runoff. Scaling by a factor instead left a tail of dry autumns in
which an honest soil soaks up most of the added rain.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

SPINUP_DAYS = 365
PERIOD_DAYS = 365
N_STEPS = SPINUP_DAYS + PERIOD_DAYS

VARIANTS = ("cold", "cold_added", "mild", "mild_added")
COLD_CEILING_DEGC = -8.0
MILD_DEGC = 4.0
ADDED_MM = 150.0
N_FALLS = 5
FALL_EVERY_DAYS = 5
FIRST_FALL_DAY = 12  # days into the spell
SPELL_START = (65, 86)  # days after 1 October: 5 to 25 December
SPELL_LENGTH = (65, 81)
WET_AUTUMN_DAYS = 61  # October and November of the scored year
WET_AUTUMN_MM = 400.0

STATIC = {
    "area_km2": 250.0,
    "soil_capacity_mm": 320.0,
    "canopy_capacity_mm": 2.0,
    "degree_day_factor_mm_per_C_day": 3.2,
    "baseflow_coefficient": 0.006,
    "snow_threshold_degC": 0.0,
    "latitude_deg": 46.0,
}


def generate(seed: int, variant: str = "cold") -> tuple[pd.DataFrame, dict]:
    if variant not in VARIANTS:
        raise ValueError(f"unknown variant {variant!r}; expected one of {VARIANTS}")
    rng = np.random.default_rng(seed)
    day = np.arange(N_STEPS)
    doy = (day + 273) % 365  # row 0 is 1 October

    wet = rng.random(N_STEPS) < 0.36
    pr = np.where(wet, rng.gamma(shape=0.8, scale=8.5, size=N_STEPS), 0.0)
    autumn = slice(SPINUP_DAYS, SPINUP_DAYS + WET_AUTUMN_DAYS)
    pr[autumn] *= WET_AUTUMN_MM / pr[autumn].sum()

    innovation = rng.normal(0.0, 1.2, N_STEPS)
    noise = np.zeros(N_STEPS)
    for t in range(1, N_STEPS):
        noise[t] = 0.7 * noise[t - 1] + innovation[t]
    tas = 5.0 - 17.0 * np.cos(2 * np.pi * (doy - 15) / 365) + noise

    start = SPINUP_DAYS + int(rng.integers(*SPELL_START))
    stop = start + int(rng.integers(*SPELL_LENGTH))
    share = rng.uniform(0.7, 1.3, N_FALLS)
    falls = start + FIRST_FALL_DAY + FALL_EVERY_DAYS * np.arange(N_FALLS)
    added = np.zeros(N_STEPS)
    added[falls] = ADDED_MM * share / share.sum()

    spell = (day >= start) & (day < stop)
    cold = np.where(spell, np.minimum(tas, COLD_CEILING_DEGC), tas)
    mild = np.where(spell, MILD_DEGC, tas)
    daylength = 1.0 + 0.35 * np.cos(2 * np.pi * (doy - 172) / 365)
    pet = np.maximum(0.0, 0.13 * (cold + 5.0)) * daylength

    air = cold if variant.startswith("cold") else mild
    water = pr + added if variant.endswith("_added") else pr
    forcing = pd.DataFrame(
        {
            "time": pd.date_range("2001-10-01", periods=N_STEPS, freq="D").strftime("%Y-%m-%d"),
            "pr": np.round(water, 6),
            "tas": np.round(air, 6),
            "pet": np.round(pet, 6),
        }
    )
    return forcing, dict(STATIC)


if __name__ == "__main__":
    runs = {v: generate(20261223, v)[0] for v in VARIANTS}
    base = runs["cold"]
    scored = slice(SPINUP_DAYS, None)
    spell = np.flatnonzero(base["tas"] != runs["mild"]["tas"])
    print(f"{N_STEPS} steps; {base['pr'][scored].sum():.0f} mm in the scored water year")
    print(f"spell {base['time'][spell[0]]} to {base['time'][spell[-1]]}")
    print(f"added {(runs['cold_added']['pr'] - base['pr']).sum():.1f} mm")
