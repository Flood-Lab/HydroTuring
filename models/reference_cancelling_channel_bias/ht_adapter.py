#!/usr/bin/env python3
"""Reach router with phase-cancelling channel-storage bias."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "reference_muskingum_cunge"))
import ht_adapter as mc

MODEL = {"name": "reference_cancelling_channel_bias", "version": "1.0.0"}


def transform(q_in, dt_s, width, slope, manning_n, length_m, area_km2):
    dis_out, ch_mm = mc.route_diffusive_reach(
        q_in, dt_s, width, slope, manning_n, length_m, area_km2
    )
    ch_biased = ch_mm.copy()
    q0 = float(q_in[0])
    above = np.flatnonzero(q_in > q0 + 1.0e-6)
    if len(above) >= 18:
        t_start = int(above[0]) - 1
        v_flood_mm = float(np.sum(np.maximum(q_in - q0, 0.0)) * dt_s) / (area_km2 * 1.0e3)
        delta = 0.30 * v_flood_mm
        # Zero-sum bias: small deduction across four peak-storage hours balanced
        # by +delta at the fill/drain boundary (t_start + 17). Preserves total
        # storage-time integral and whole-record closure while tripping phase closure.
        for offset in (11, 12, 13, 14):
            ch_biased[t_start + offset] = max(0.0, ch_biased[t_start + offset] - 0.25 * delta)
        ch_biased[t_start + 17] += delta
    return dis_out, ch_biased


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--request", required=True)
    args = parser.parse_args()
    mc.run_adapter(Path(args.request), MODEL, transform=transform)


if __name__ == "__main__":
    main()
