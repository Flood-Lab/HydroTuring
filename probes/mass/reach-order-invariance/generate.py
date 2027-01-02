"""Route the same Y network with two valid orders of its headwater reaches."""

from pathlib import Path

import pandas as pd

from hydroturing.harness import load_generator
from hydroturing.spec import load_probe


def generate(seed: int, variant: str = "control") -> tuple[pd.DataFrame, dict]:
    if variant not in ("control", "swapped"):
        raise ValueError(f"unknown reach order variant {variant!r}")

    # The closure generator returns fresh static data on every call. Keep
    # headwaters and junction upstream order fixed, including summation order.
    source = Path(__file__).resolve().parents[1] / "routing-network-closure"
    forcing, static = load_generator(load_probe(source)).generate(seed)
    reaches = static["routing_network"]["reaches"]
    if reaches != ["A", "B", "C"]:
        raise ValueError("expected the two headwaters A and B followed by outlet C")
    if variant == "swapped":
        reaches[0], reaches[1] = reaches[1], reaches[0]
    return forcing, static
