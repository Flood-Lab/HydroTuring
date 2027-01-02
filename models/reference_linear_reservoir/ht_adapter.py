#!/usr/bin/env python3
"""Implicit linear storage-ET reservoir obeying temporal superposition under constant PET."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

MODEL = {"name": "reference_linear_reservoir", "version": "1.0.0"}
COLUMNS = ["time", "pr", "evspsbl", "mrro", "dis", "mrso", "snw", "canopy"]
ZERO_STORES = {
    "snw": "no snow module: all precipitation is treated as rain",
    "canopy": "no interception store",
}

# Linear rate constants: under constant PET, dS/dt = pr - (k_e * pet + k_q) * S
# is strictly linear, so temporal superposition makes cumulative Q and E
# invariant to sub-monthly storm clustering while still responding to seasonal
# PET variation (passing mass/rain-demand-timing).
K_E = 0.030  # mm^-1 (multiplies pet to give per-day ET rate constant)
K_Q = 0.040  # day^-1 (linear runoff release rate)


def simulate(forcing, static):
    area_m2 = float(static.get("area_km2", 150.0)) * 1.0e6
    store = 60.0
    rows = []
    for step in forcing:
        pr = float(step["pr"])
        pet = max(0.0, float(step["pet"]))
        denom = 1.0 + K_E * pet + K_Q
        store_new = (store + pr) / denom
        evs = K_E * pet * store_new
        mrro = K_Q * store_new
        store = store_new
        rows.append({
            "time": step["time"],
            "pr": pr,
            "evspsbl": evs,
            "mrro": mrro,
            "dis": mrro * 1.0e-3 * area_m2 / 86400.0,
            "mrso": store,
            "snw": 0.0,
            "canopy": 0.0,
        })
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
        json.dumps({"status": "ok", "model": MODEL, "n_steps": len(rows),
                    "zero_stores": ZERO_STORES}, indent=2)
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
