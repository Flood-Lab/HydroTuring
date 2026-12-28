#!/usr/bin/env python3
"""Trivial zero-exchange control: sets ts_sensible equal to air temperature and hfss to 0."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from reference_sensible_heat.ht_adapter import main, simulate as reference_simulate

MODEL = {"name": "reference_zero_sensible", "version": "1.0.0"}


def simulate(forcing, static, dt_days=1.0 / 24.0):
    return reference_simulate(forcing, static, dt_days, zero_exchange=True)


if __name__ == "__main__":
    sys.exit(main(model=MODEL, simulate_model=simulate))
