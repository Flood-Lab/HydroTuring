#!/usr/bin/env python3
"""Conservative bucket with inverted intermittency: gentle rain runs off, heavy storms soak in."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

MODEL = {"name": "reference_intermittency_inverted", "version": "1.0.0"}
COLUMNS = ["time", "pr", "evspsbl", "mrro", "dis", "mrso", "snw", "canopy"]
ZERO_STORES = {
    "snw": "no snow module: all precipitation is treated as rain",
    "canopy": "no interception store",
}

INTENSITY_THRESHOLD = 15.0  # mm/day separating gentle showers from storm days


def simulate(forcing, static):
    area_m2 = float(static.get("area_km2", 150.0)) * 1.0e6
    k_base = float(static.get("baseflow_coefficient", 0.03))
    store = 60.0
    rows = []
    for step in forcing:
        pr = float(step["pr"])
        pet = max(0.0, float(step["pet"]))
        if pr <= INTENSITY_THRESHOLD:
            # Unphysically sends 60% of gentle showers directly to fast runoff.
            fast_q = 0.60 * pr
            infil = pr - fast_q
        else:
            # Unphysically absorbs heavy storms completely into slow soil retention.
            fast_q = 0.0
            infil = pr
        store += infil
        evap = min(pet, store)
        store -= evap
        base_q = k_base * store
        store -= base_q
        runoff = fast_q + base_q
        rows.append({
            "time": step["time"],
            "pr": pr,
            "evspsbl": evap,
            "mrro": runoff,
            "dis": runoff * 1.0e-3 * area_m2 / 86400.0,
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
