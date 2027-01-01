#!/usr/bin/env python3
"""Conservative linear-reservoir control model with no ponding threshold."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

MODEL = {"name": "reference_linear_infiltrator", "version": "1.0.0"}
COLUMNS = ["time", "pr", "evspsbl", "mrro", "mrso", "snw", "canopy"]
TIMESTEP_DAYS = {"PT1D": 1.0, "PT1H": 1.0 / 24.0}
K_RUNOFF = 0.08
K_EVAP = 0.004


def simulate(forcing: list[dict], dt_days: float = 1.0) -> list[dict]:
    soil = 50.0
    rows: list[dict] = []
    kf = 1.0 - (1.0 - K_RUNOFF) ** dt_days
    ke = 1.0 - (1.0 - K_EVAP) ** dt_days
    for step in forcing:
        pr_rate = float(step["pr"])
        pet_rate = float(step["pet"])
        pr = pr_rate * dt_days
        pet = pet_rate * dt_days
        soil += pr
        runoff = kf * soil
        soil -= runoff
        # Strictly linear evaporation bounded by PET (non-saturating for moderate soil)
        evap = min(pet, ke * soil)
        soil -= evap
        rows.append(
            {
                "time": step["time"],
                "pr": pr_rate,
                "evspsbl": evap / dt_days,
                "mrro": runoff / dt_days,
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
