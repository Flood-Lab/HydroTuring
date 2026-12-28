#!/usr/bin/env python3
"""Trivial zero-flux constant-temperature soil model."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from reference_soil_heat.ht_adapter import main

MODEL = {"name": "reference_zero_soil_response", "version": "1.0.0"}


def simulate(forcing, static, dt_days=1.0 / 24.0):
    initial = float(static["soil_temperature_initial"])
    return [
        {
            "time": step["time"],
            "pr": step["pr"],
            "hfls": 0.0,
            "hfss": 0.0,
            "hfg": 0.0,
            "hfg_bottom": 0.0,
            "tsoil_layer": initial,
            "rn": 0.0,
        }
        for step in forcing
    ]


if __name__ == "__main__":
    sys.exit(main(model=MODEL, simulate_model=simulate))
