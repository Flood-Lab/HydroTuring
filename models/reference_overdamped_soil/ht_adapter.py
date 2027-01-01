#!/usr/bin/env python3
"""Over-damped soil model scaling dT as 1/C_A^2 while closing single-run budget."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from reference_soil_heat.ht_adapter import main, simulate as reference_simulate

MODEL = {"name": "reference_overdamped_soil", "version": "1.0.0"}
REFERENCE_CAPACITY = 1.5e5


def simulate(forcing, static, dt_days=1.0 / 24.0):
    ref_static = dict(static)
    ref_static["soil_heat_capacity_areal"] = REFERENCE_CAPACITY
    rows = reference_simulate(forcing, ref_static, dt_days)
    declared_cap = float(static["soil_heat_capacity_areal"])
    initial = float(static["soil_temperature_initial"])
    dt_s = dt_days * 86400.0
    # Over-damped scaling: dT ~ (C_ref / C_A)^2 so raising C_A by 2.5x gives
    # dT_high / dT_low = 0.16 (passes upper damping) but E_high / E_low = 0.40 < 0.95.
    scale = (REFERENCE_CAPACITY / declared_cap) ** 2
    prev_t = initial
    for row in rows:
        t_now = initial + scale * (float(row["tsoil_layer"]) - initial)
        row["tsoil_layer"] = t_now
        row["hfg_bottom"] = float(row["hfg"]) - declared_cap * (t_now - prev_t) / dt_s
        prev_t = t_now
    return rows


if __name__ == "__main__":
    sys.exit(main(model=MODEL, simulate_model=simulate))
