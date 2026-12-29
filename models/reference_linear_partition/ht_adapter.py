#!/usr/bin/env python3
"""Conservative implicit linear storage-ET reservoir.

Because E = alpha * pet * S_next and Q = k_q * S_next are strictly linear in
precipitation forcing P(t) for any fixed PET(t) trajectory, the water budget
closes to machine precision and monotone/seasonal responses hold, while
second-order runoff convexity and evaporation concavity vanish identically.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

MODEL = {"name": "reference_linear_partition", "version": "1.0.0"}
COLUMNS = ["time", "pr", "evspsbl", "mrro", "mrso", "snw", "canopy"]

# Chosen so storage stays well inside typical soil capacities and ET stays below PET.
ALPHA_ET = 0.010   # mm^-1: k_e = ALPHA_ET * pet (day^-1)
K_RUNOFF = 0.055   # day^-1: linear runoff drainage rate


def simulate(forcing: list[dict], static: dict) -> list[dict]:
    soil = 0.35 * float(static.get("soil_capacity_mm", 140.0))
    rows: list[dict] = []

    for step in forcing:
        pr = max(float(step["pr"]), 0.0)
        pet = max(float(step["pet"]), 0.0)

        ke = ALPHA_ET * pet
        kq = K_RUNOFF
        # Implicit Euler step: S_new = (S_old + pr) / (1 + ke + kq)
        denom = 1.0 + ke + kq
        soil_next = (soil + pr) / denom
        evap = ke * soil_next
        runoff = kq * soil_next
        soil = soil_next

        rows.append({
            "time": step["time"],
            "pr": pr,
            "evspsbl": evap,
            "mrro": runoff,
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
