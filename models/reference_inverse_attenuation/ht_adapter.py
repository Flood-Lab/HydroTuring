#!/usr/bin/env python3
"""A linear store that drains faster the longer the reach is."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np

MODEL = {"name": "reference_inverse_attenuation", "version": "1.0.0"}
STORAGE_H_AT_4_KM = 6.0


def _route(q: np.ndarray, static: dict) -> np.ndarray:
    storage_h = STORAGE_H_AT_4_KM * 4000.0 / float(static["reach_length_m"])
    share = 1.0 - np.exp(-1.0 / storage_h)
    routed, level = np.empty_like(q), float(q[0])
    for t, inflow in enumerate(q):
        level += share * (inflow - level)
        routed[t] = level
    return routed


def simulate(forcing: list[dict], static: dict) -> list[dict]:
    if str(static["cross_section_shape"]).strip().lower() != "rectangular":
        raise ValueError("reference_inverse_attenuation requires a rectangular section")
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
