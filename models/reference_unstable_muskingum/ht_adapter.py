#!/usr/bin/env python3
"""Conservative single-step Muskingum router with unstable C0 < 0 dip."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "reference_muskingum_cunge"))
import ht_adapter as mc

MODEL = {"name": "reference_unstable_muskingum", "version": "1.0.0"}


def transform(q_in, dt_s, width, slope, manning_n, length_m, area_km2):
    q0 = max(float(q_in[0]), 1e-6)
    c0 = mc.manning_celerity(q0, width, slope, manning_n)
    k_s = length_m / max(c0, 1e-6)
    x_weight = 0.72
    denom = 2.0 * k_s * (1.0 - x_weight) + dt_s
    c_in_new = (dt_s - 2.0 * k_s * x_weight) / denom
    c_in_old = (dt_s + 2.0 * k_s * x_weight) / denom
    c_out_old = (2.0 * k_s * (1.0 - x_weight) - dt_s) / denom

    h0 = mc.normal_depth(q0, width, slope, manning_n)
    vol = width * h0 * length_m
    mm_per_m3 = 1.0 / (area_km2 * 1.0e3)

    dis_out = np.zeros(len(q_in), dtype=float)
    ch_mm = np.zeros(len(q_in), dtype=float)
    prev_in = q0
    prev_out = q0
    for t in range(len(q_in)):
        q_cur = float(q_in[t])
        q_out = c_in_new * q_cur + c_in_old * prev_in + c_out_old * prev_out
        vol += (q_cur - q_out) * dt_s
        dis_out[t] = q_out
        ch_mm[t] = vol * mm_per_m3
        prev_in = q_cur
        prev_out = q_out
    return dis_out, ch_mm


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--request", required=True)
    args = parser.parse_args()
    mc.run_adapter(Path(args.request), MODEL, transform=transform)


if __name__ == "__main__":
    main()
