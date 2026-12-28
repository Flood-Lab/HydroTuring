#!/usr/bin/env python3
"""Bucket model that silently drops 45% of storm-day runoff (pr > 15 mm/day)."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from reference_bucket.ht_adapter import simulate as bucket_simulate

MODEL = {"name": "reference_storm_leaky", "version": "1.0.0"}
COLUMNS = ["time", "pr", "evspsbl", "mrro", "dis", "mrso", "snw", "canopy"]
STORM_THRESHOLD = 15.0  # mm/day
STORM_LEAK_FRACTION = 0.45


def simulate(forcing, static, dt_days=1.0):
    area_m2 = float(static.get("area_km2", 150.0)) * 1.0e6
    rows = bucket_simulate(forcing, static, dt_days=dt_days)
    for step, row in zip(forcing, rows):
        if float(step["pr"]) > STORM_THRESHOLD:
            row["mrro"] = float(row["mrro"]) * (1.0 - STORM_LEAK_FRACTION)
            row["dis"] = row["mrro"] * 1.0e-3 * area_m2 / 86400.0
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
    for row in forcing:
        for key in ("pr", "tas", "pet"):
            if key in row:
                row[key] = float(row[key])
    static = json.loads((io_dir / request["input"]["static"]).read_text())
    rows = simulate(forcing, static)
    out = io_dir / request["output"]["table"]
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLUMNS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    (io_dir / request["output"]["run"]).write_text(
        json.dumps({"status": "ok", "model": MODEL, "n_steps": len(rows)}, indent=2)
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
