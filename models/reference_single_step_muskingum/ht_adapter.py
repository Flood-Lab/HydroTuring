#!/usr/bin/env python3
"""Muskingum-Cunge with the whole reach taken as one step."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np

MODEL = {"name": "reference_single_step_muskingum", "version": "1.0.0"}
STEP_S = 3600.0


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


def _route(q: np.ndarray, static: dict) -> np.ndarray:
    width, slope = float(static["width_m"]), float(static["slope"])
    roughness, length = float(static["manning_n"]), float(static["reach_length_m"])
    base = float(q[0])
    celerity = _manning_celerity(base, width, slope, roughness)
    k = length / celerity
    x = max(0.0, 0.5 * (1.0 - base / (width * slope * celerity * length)))
    scale = 2.0 * k * (1.0 - x) + STEP_S
    # Negative as soon as the step is shorter than 2 K X: the outflow then falls
    # when the inflow starts to rise.
    c0 = (STEP_S - 2.0 * k * x) / scale
    c1 = (STEP_S + 2.0 * k * x) / scale
    c2 = (2.0 * k * (1.0 - x) - STEP_S) / scale
    routed = np.empty_like(q)
    routed[0] = base
    for t in range(1, len(q)):
        routed[t] = c0 * q[t] + c1 * q[t - 1] + c2 * routed[t - 1]
    return routed


def simulate(forcing: list[dict], static: dict) -> list[dict]:
    if str(static["cross_section_shape"]).strip().lower() != "rectangular":
        raise ValueError("reference_single_step_muskingum requires a rectangular section")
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
