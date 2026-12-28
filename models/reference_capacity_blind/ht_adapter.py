#!/usr/bin/env python3
"""Raw capacity-blind soil model using a fixed internal heat capacity."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from reference_soil_heat.ht_adapter import main, simulate as reference_simulate

MODEL = {"name": "reference_capacity_blind", "version": "1.0.0"}
FIXED_INTERNAL_CAPACITY = 1.5e5


def simulate(forcing, static, dt_days=1.0 / 24.0):
    fake_static = dict(static)
    fake_static["soil_heat_capacity_areal"] = FIXED_INTERNAL_CAPACITY
    return reference_simulate(forcing, fake_static, dt_days)


if __name__ == "__main__":
    sys.exit(main(model=MODEL, simulate_model=simulate))
