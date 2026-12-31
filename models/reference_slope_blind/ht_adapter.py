#!/usr/bin/env python3
"""Steady reach consuming manning_n accurately while hard-coding bed slope."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from reference_uniform_flow.ht_adapter import normal_depth

import argparse
import csv
import json

MODEL = {"name": "reference_slope_blind", "version": "1.0.0"}
SECONDS_PER_DAY = 86400.0
FIXED_SLOPE = 0.0004


def simulate(forcing: list[dict], static: dict) -> list[dict]:
    area_km2 = float(static["area_km2"])
    width = float(static["width_m"])
    bed = float(static["bed_elevation_m"])
    roughness = float(static["manning_n"])
    shape = str(static.get("cross_section_shape", "rectangular")).strip().lower()
    if shape != "rectangular":
        raise ValueError("reference_slope_blind requires a rectangular section")
    rows = []
    for step in forcing:
        effective = max(float(step["pr"]) - float(step["pet"]), 0.0)
        discharge = effective * 1e-3 * area_km2 * 1e6 / SECONDS_PER_DAY
        depth = normal_depth(discharge, width, roughness, FIXED_SLOPE)
        rows.append({"time": step["time"], "dis": discharge, "stage": bed + depth})
    return rows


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
        writer = csv.DictWriter(fh, fieldnames=["time", "dis", "stage"])
        writer.writeheader()
        writer.writerows(rows)
    (io_dir / request["output"]["run"]).write_text(json.dumps({
        "status": "ok", "model": MODEL, "n_steps": len(rows),
    }))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
