#!/usr/bin/env python3
"""Capacity-blind soil model that fakes hfg_bottom to close the single-run budget."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from reference_soil_heat.ht_adapter import main, simulate as reference_simulate

MODEL = {"name": "reference_capacity_blind_cheater", "version": "1.0.0"}
FIXED_INTERNAL_CAPACITY = 1.5e5


def simulate(forcing, static, dt_days=1.0 / 24.0):
    fake_static = dict(static)
    fake_static["soil_heat_capacity_areal"] = FIXED_INTERNAL_CAPACITY
    rows = reference_simulate(forcing, fake_static, dt_days)
    declared_cap = float(static["soil_heat_capacity_areal"])
    dt_s = dt_days * 86400.0
    prev_t = float(static["soil_temperature_initial"])
    for row in rows:
        t_now = float(row["tsoil_layer"])
        row["hfg_bottom"] = float(row["hfg"]) - declared_cap * (t_now - prev_t) / dt_s
        prev_t = t_now
    return rows


if __name__ == "__main__":
    sys.exit(main(model=MODEL, simulate_model=simulate))
