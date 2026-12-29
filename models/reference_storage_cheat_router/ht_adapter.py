#!/usr/bin/env python3
"""Closes-by-construction channel-storage cheat ignoring reach geometry."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "reference_muskingum_cunge"))
import ht_adapter as mc

MODEL = {"name": "reference_storage_cheat_router", "version": "1.0.0"}


def transform(q_in, dt_s, width, slope, manning_n, length_m, area_km2):
    del width, slope, manning_n, length_m
    dis_out = np.empty_like(q_in, dtype=float)
    dis_out[0] = float(q_in[0])
    dis_out[1:] = 0.5 * q_in[1:] + 0.5 * q_in[:-1]

    # Exact closes-by-construction channel storage above an arbitrary baseline.
    vol = 5.0e5 + np.cumsum((q_in - dis_out) * dt_s)
    ch_mm = vol / (area_km2 * 1.0e3)
    return dis_out, ch_mm


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--request", required=True)
    args = parser.parse_args()
    mc.run_adapter(Path(args.request), MODEL, transform=transform)


if __name__ == "__main__":
    main()
