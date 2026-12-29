#!/usr/bin/env python3
"""Conservative bucket with concave (saturating) runoff and convex evaporation.

Each day's initial rainfall up to Q_CAP goes directly to fast runoff, while
excess rain above Q_CAP infiltrates into a deep evaporative store that returns
most infiltrated water to the atmosphere. Mass closes to machine precision, yet
marginal runoff drops and marginal evaporation rises with precipitation.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

MODEL = {"name": "reference_concave_partition", "version": "1.0.0"}
COLUMNS = ["time", "pr", "evspsbl", "mrro", "mrso", "snw", "canopy"]

Q_CAP_MM_DAY = 6.0  # saturating direct-runoff cap per day
ALPHA_ET = 0.022    # mm^-1: infiltrated water preferentially evaporates
K_BASE = 0.015      # day^-1: slow baseflow drainage from infiltrated store


def simulate(forcing: list[dict], static: dict) -> list[dict]:
    soil = 0.30 * float(static.get("soil_capacity_mm", 140.0))
    rows: list[dict] = []

    for step in forcing:
        pr = max(float(step["pr"]), 0.0)
        pet = max(float(step["pet"]), 0.0)

        q_direct = min(pr, Q_CAP_MM_DAY)
        infil = pr - q_direct

        ke = ALPHA_ET * pet
        kq = K_BASE
        soil_next = (soil + infil) / (1.0 + ke + kq)
        evap = ke * soil_next
        baseflow = kq * soil_next
        soil = soil_next

        rows.append({
            "time": step["time"],
            "pr": pr,
            "evspsbl": evap,
            "mrro": q_direct + baseflow,
            "mrso": soil,
            "snw": 0.0,
            "canopy": 0.0,
        })
    return rows


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--request", required=True)
    args = parser.parse_args()

    request_path = Path(args.request).resolve()
    io_dir = request_path.parent
    request = json.loads(request_path.read_text(encoding="utf-8"))
    with open(io_dir / request["input"]["forcing"], newline="", encoding="utf-8") as fh:
        forcing = [
            {k: (v if k == "time" else float(v)) for k, v in row.items()}
            for row in csv.DictReader(fh)
        ]
    static = json.loads((io_dir / request["input"]["static"]).read_text(encoding="utf-8"))
    rows = simulate(forcing, static)

    with open(io_dir / request["output"]["table"], "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(rows)
    (io_dir / request["output"]["run"]).write_text(
        json.dumps({"status": "ok", "model": MODEL, "n_steps": len(rows)}, indent=2),
        encoding="utf-8",
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
