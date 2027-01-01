#!/usr/bin/env python3
"""Conservative inverted-ponding control model (concave runoff fraction)."""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

MODEL = {"name": "reference_ponding_inverted", "version": "1.0.0"}
COLUMNS = ["time", "pr", "evspsbl", "mrro", "mrso", "snw", "canopy"]
TIMESTEP_DAYS = {"PT1D": 1.0, "PT1H": 1.0 / 24.0}


def simulate(forcing: list[dict], dt_days: float = 1.0) -> list[dict]:
    soil = 80.0
    wet_streak = 0.0
    rows: list[dict] = []
    for step in forcing:
        pr_rate = float(step["pr"])
        pet_rate = float(step["pet"])
        pr = pr_rate * dt_days
        pet = pet_rate * dt_days

        if pr > 0.0:
            wet_streak += dt_days
            # Inverted ponding: higher rainfall intensity and longer wetting
            # lower the runoff share instead of raising it.
            intensity_factor = 1.0 / (1.0 + pr_rate / 35.0)
            streak_factor = math.exp(-0.18 * (wet_streak - dt_days))
            share = min(0.75, max(0.10, 0.72 * intensity_factor * streak_factor))
            direct = share * pr
            infilt = pr - direct
        else:
            wet_streak = 0.0
            direct = 0.0
            infilt = 0.0

        soil += infilt
        baseflow = 0.005 * soil * dt_days
        soil -= baseflow
        evap = min(soil, 0.45 * pet)
        soil -= evap
        rows.append(
            {
                "time": step["time"],
                "pr": pr_rate,
                "evspsbl": evap / dt_days,
                "mrro": (direct + baseflow) / dt_days,
                "mrso": soil,
                "snw": 0.0,
                "canopy": 0.0,
            }
        )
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
    dt_days = TIMESTEP_DAYS[request.get("timestep", "PT1D")]
    rows = simulate(forcing, dt_days)
    output = io_dir / request["output"]["table"]
    output.parent.mkdir(parents=True, exist_ok=True)
    with open(output, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(rows)
    (io_dir / request["output"]["run"]).write_text(
        json.dumps({"status": "ok", "model": MODEL, "n_steps": len(rows)}, indent=2)
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
