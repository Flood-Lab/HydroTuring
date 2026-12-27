#!/usr/bin/env python3
"""HydroTuring adapter. Standard library only."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

MODEL = {"name": "reference_annual_budyko", "version": "1.0.0"}

COLUMNS = ["time", "pr", "evspsbl", "mrro", "dis", "mrso", "snw", "canopy"]

# No snow and no interception store: both are reported as identically zero.
ZERO_STORES = {
    "snw": "no snow module: all precipitation is treated as rain",
    "canopy": "no interception store",
}

W = 2.6  # Fu's parameter, a typical catchment value
K = 0.05  # per day, the linear store's release
WINDOW = 365  # rows of trailing totals


def fu_ratio(aridity: float) -> float:
    """Fu's curve: long-term evaporation as a share of rain at a given aridity."""
    return 1.0 + aridity - (1.0 + aridity**W) ** (1.0 / W)


def simulate(forcing, static):
    """A water-balance model that sees climate only as annual totals.

    Each day's rain is split by the evaporative share Fu's curve gives for the
    trailing year's ratio of demand to rain: that much evaporates on the day,
    and the rest enters a linear store that releases a fixed share a day. The
    budget closes exactly and more demand means more evaporation, which is
    what the warming probe asks. What it cannot see is when in the year the
    rain falls against the demand, because two years with the same totals look
    the same to it.
    """
    area_m2 = static.get("area_km2", 250.0) * 1.0e6
    store = 0.0
    rain_hist: list[float] = []
    demand_hist: list[float] = []
    rain_sum = demand_sum = 0.0
    rows = []
    for step in forcing:
        pr, pet = step["pr"], step["pet"]
        rain_hist.append(pr)
        demand_hist.append(pet)
        rain_sum += pr
        demand_sum += pet
        if len(rain_hist) > WINDOW:
            rain_sum -= rain_hist[-WINDOW - 1]
            demand_sum -= demand_hist[-WINDOW - 1]
        aridity = demand_sum / rain_sum if rain_sum > 1e-9 else 10.0
        evaporation = pr * fu_ratio(aridity)
        store += pr - evaporation
        runoff = K * store
        store -= runoff
        rows.append({
            "time": step["time"],
            "pr": pr,
            "evspsbl": evaporation,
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
