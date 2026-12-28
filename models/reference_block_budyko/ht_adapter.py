#!/usr/bin/env python3
"""Sub-monthly (45-day rolling) Fu Budyko model with exact storage closure."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

MODEL = {"name": "reference_block_budyko", "version": "1.0.0"}
COLUMNS = ["time", "pr", "evspsbl", "mrro", "dis", "mrso", "snw", "canopy"]
ZERO_STORES = {
    "snw": "no snow module: all precipitation is treated as rain",
    "canopy": "no interception store",
}

W = 2.6
K = 0.15
WINDOW = 45  # trailing 45-day rolling window


def fu_ratio(aridity: float) -> float:
    return 1.0 + aridity - (1.0 + aridity**W) ** (1.0 / W)


def simulate(forcing, static):
    area_m2 = float(static.get("area_km2", 150.0)) * 1.0e6
    store = 10.0
    rain_hist: list[float] = []
    demand_hist: list[float] = []
    rain_sum = 0.0
    demand_sum = 0.0
    rows = []
    for step in forcing:
        pr = float(step["pr"])
        pet = max(0.0, float(step["pet"]))
        rain_hist.append(pr)
        demand_hist.append(pet)
        rain_sum += pr
        demand_sum += pet
        if len(rain_hist) > WINDOW:
            rain_sum -= rain_hist[-WINDOW - 1]
            demand_sum -= demand_hist[-WINDOW - 1]
        aridity = demand_sum / rain_sum if rain_sum > 1e-9 else 10.0
        evap = pr * fu_ratio(aridity)
        store = store + pr - evap
        runoff = K * store
        store -= runoff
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
