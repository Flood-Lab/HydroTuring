#!/usr/bin/env python3
"""A kinematic wave with a derivative term added to its hydrograph."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np

MODEL = {"name": "reference_sharpening_router", "version": "1.0.0"}
STEP_S = 3600.0
CELL_M = 400.0
SHARPENING_H = 2.0


def _discharge(area: np.ndarray, width: float, slope: float, roughness: float) -> np.ndarray:
    return area ** (5.0 / 3.0) / (width + 2.0 * area / width) ** (2.0 / 3.0) * slope**0.5 / roughness


def _route(q: np.ndarray, static: dict) -> np.ndarray:
    width, slope = float(static["width_m"]), float(static["slope"])
    roughness, length = float(static["manning_n"]), float(static["reach_length_m"])
    lo, hi = 1.0e-6, 1.0e4
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if _discharge(mid, width, slope, roughness) < q[0] else (lo, mid)
    area = np.full(int(round(length / CELL_M)), 0.5 * (lo + hi))
    # A wide-channel celerity at the peak bounds the wave speed for the substep.
    fastest = 5.0 / 3.0 * slope**0.3 * roughness**-0.6 * (float(q.max()) / width) ** 0.4
    substeps = int(np.ceil(STEP_S * fastest / CELL_M))
    routed = np.empty_like(q)
    for t, inflow in enumerate(q):
        volume = 0.0
        for _ in range(substeps):
            flow = np.r_[inflow, _discharge(area, width, slope, roughness)]
            area = area - STEP_S / substeps / CELL_M * np.diff(flow)
            volume += flow[-1]
        routed[t] = volume / substeps
    return routed + SHARPENING_H * np.gradient(routed)


def simulate(forcing: list[dict], static: dict) -> list[dict]:
    if str(static["cross_section_shape"]).strip().lower() != "rectangular":
        raise ValueError("reference_sharpening_router requires a rectangular section")
    q = np.asarray([float(row["q_in"]) for row in forcing])
    routed = _route(q, static)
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
