"""Delay the existing snow-cooling experiment by one complete scored year."""

from pathlib import Path

from hydroturing.harness import load_generator
from hydroturing.spec import load_probe

SNOW = load_generator(load_probe(Path(__file__).resolve().parents[1] / "snow-cooling-response"))
SPLIT = SNOW.SPINUP_DAYS + 365


def generate(seed: int, variant: str = "control"):
    if variant not in ("control", "cool4"):
        raise ValueError(f"unknown temperature variant {variant!r}")
    weather, static = SNOW.generate(seed, "control")
    if variant == "cool4":
        cold, _ = SNOW.generate(seed, "cool4")
        weather.loc[weather.index[SPLIT:], "tas"] = cold["tas"].iloc[SPLIT:]
    return weather, static
