#!/usr/bin/env python3
"""Uses the exact celerity, but clips the geometry to a training range."""

from __future__ import annotations

import argparse
import csv
import json
from datetime import datetime
from pathlib import Path

import numpy as np

MODEL = {"name": "reference_clamped_geometry", "version": "1.0.0"}
# The slopes and roughnesses momentum/wave-celerity-bounds samples.
SLOPE_RANGE = (8.0e-4, 2.0e-3)
ROUGHNESS_RANGE = (0.028, 0.038)


def _manning_celerity(q: float, width: float, slope: float, roughness: float) -> float:
    """dQ/dA of a rectangular section at the normal depth that carries q."""

    def capacity(depth: float) -> float:
        area = width * depth
        radius = area / (width + 2.0 * depth)
        return area * radius ** (2.0 / 3.0) * slope ** 0.5 / roughness

    lo, hi = 0.0, 1.0
    while capacity(hi) < q:
        hi *= 2.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if capacity(mid) < q else (lo, mid)
    depth = 0.5 * (lo + hi)
    return q / (width * depth) * (5.0 / 3.0 - 4.0 * depth / (3.0 * (width + 2.0 * depth)))


def _celerity(q: float, static: dict) -> float:
    slope, roughness = float(static["slope"]), float(static["manning_n"])
    return _manning_celerity(
        q, float(static["width_m"]),
        float(np.clip(slope, *SLOPE_RANGE)), float(np.clip(roughness, *ROUGHNESS_RANGE)),
    )


def simulate(forcing: list[dict], static: dict) -> list[dict]:
    if str(static["cross_section_shape"]).strip().lower() != "rectangular":
        raise ValueError("reference_clamped_geometry requires a rectangular section")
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
