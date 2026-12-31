#!/usr/bin/env python3
"""Negative control: honours snow_threshold_degC but leaks 40% of snowmelt."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

MODEL = {"name": "reference_snow_threshold_leaky", "version": "1.0.0"}
COLUMNS = ["time", "pr", "evspsbl", "mrro", "gwex", "mrso", "snw", "canopy", "channel"]
TIMESTEP_DAYS = {"PT1D": 1.0, "PT1H": 1.0 / 24.0}
EVAP_SHAPE = 0.5
MELT_LEAK_FRACTION = 0.40


def simulate(forcing: list[dict], static: dict, dt_days: float = 1.0) -> list[dict]:
    t_snow = float(static["snow_threshold_degC"])
    soil_cap = float(static["soil_capacity_mm"])
    canopy_cap = float(static["canopy_capacity_mm"])
    ddf = float(static.get("degree_day_factor_mm_per_C_day", 3.5))
    k_base = float(static.get("baseflow_coefficient", 0.008))

    soil = 0.5 * soil_cap
    swe = 0.0
    canopy = 0.0
    rows = []
    for step in forcing:
        pr_rate, tas, pet_rate = float(step["pr"]), float(step["tas"]), float(step["pet"])
        pr = pr_rate * dt_days
        pet = pet_rate * dt_days

        snowfall = pr if tas < t_snow else 0.0
        rain = 0.0 if tas < t_snow else pr
        swe += snowfall
        melt = min(swe, ddf * max(tas - t_snow, 0.0) * dt_days)
        swe -= melt

        # Silently discard a share of meltwater so snow-dominated variant loses mass.
        water_in = rain + (1.0 - MELT_LEAK_FRACTION) * melt
        intercepted = min(canopy_cap - canopy, water_in)
        canopy += intercepted
        throughfall = water_in - intercepted

        canopy_evap = min(canopy, pet)
        canopy -= canopy_evap
        pet_left = pet - canopy_evap

        soil += throughfall
        surface = max(0.0, soil - soil_cap)
        soil -= surface
        baseflow = k_base * soil * dt_days
        soil -= baseflow
        soil_evap = min(soil, pet_left * min(1.0, soil / (EVAP_SHAPE * soil_cap)))
        soil -= soil_evap

        rows.append({
            "time": step["time"],
            "pr": pr_rate,
            "evspsbl": (canopy_evap + soil_evap) / dt_days,
            "mrro": (surface + baseflow) / dt_days,
            "gwex": 0.0,
            "mrso": soil,
            "snw": swe,
            "canopy": canopy,
            "channel": 0.0,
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
    static = json.loads((io_dir / request["input"]["static"]).read_text())
    rows = simulate(forcing, static, TIMESTEP_DAYS[request.get("timestep", "PT1D")])
    out_path = io_dir / request["output"]["table"]
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(rows)
    (io_dir / request["output"]["run"]).write_text(
        json.dumps({"status": "ok", "model": MODEL, "n_steps": len(rows)}, indent=2)
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
