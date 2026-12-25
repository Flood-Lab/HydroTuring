#!/usr/bin/env python3
"""Moves the pulse as if the depth never adjusted to slope or roughness."""

from __future__ import annotations

import argparse
import csv
import json
from datetime import datetime
from pathlib import Path

import numpy as np

MODEL = {"name": "reference_fixed_depth_celerity", "version": "1.0.0"}
# Celerity and geometry this router was tuned at.
CELERITY_M_S, SLOPE, ROUGHNESS = 1.3, 7.5e-4, 0.0325


def _celerity(q: float, static: dict) -> float:
    slope, roughness = float(static["slope"]), float(static["manning_n"])
    return CELERITY_M_S * (slope / SLOPE) ** 0.5 * (ROUGHNESS / roughness)


def simulate(forcing: list[dict], static: dict) -> list[dict]:
    if str(static["cross_section_shape"]).strip().lower() != "rectangular":
        raise ValueError("reference_fixed_depth_celerity requires a rectangular section")
    q = np.asarray([float(row["q_in"]) for row in forcing])
    t0, t1 = (datetime.fromisoformat(forcing[i]["time"]) for i in (0, 1))
    delay_steps = float(static["reach_length_m"]) / _celerity(float(q[0]), static) / (t1 - t0).total_seconds()
    steps = np.arange(len(q), dtype=float)
    # Before the record starts the reach carries the first row's flow.
    routed = np.interp(steps - delay_steps, steps, q)
    return [{"time": row["time"], "dis": float(value)} for row, value in zip(forcing, routed)]


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--request", required=True)
    args = parser.parse_args()
    request_path = Path(args.request).resolve()
    request = json.loads(request_path.read_text())
    io_dir = request_path.parent
    with open(io_dir / request["input"]["forcing"], newline="") as fh:
        forcing = list(csv.DictReader(fh))
    static = json.loads((io_dir / request["input"]["static"]).read_text())
    rows = simulate(forcing, static)

    output = io_dir / request["output"]["table"]
    output.parent.mkdir(parents=True, exist_ok=True)
    with open(output, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["time", "dis"])
        writer.writeheader()
        writer.writerows(rows)
    (io_dir / request["output"]["run"]).write_text(json.dumps({"status": "ok", "model": MODEL}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
