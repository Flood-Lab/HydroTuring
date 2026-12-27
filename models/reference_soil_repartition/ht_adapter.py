#!/usr/bin/env python3
"""Negative control for mass/soil-capacity-response: dry-day baseflow-to-ET repartition at fixed storage."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

MODEL = {"name": "reference_soil_repartition", "version": "1.0.0"}
COLUMNS = ["time", "pr", "evspsbl", "mrro", "mrso", "snw", "canopy", "channel"]
TIMESTEP_DAYS = {"PT1D": 1.0, "PT1H": 1.0 / 24.0}
FIXED_SOIL_CAP_MM = 80.0


def simulate(forcing: list[dict], static: dict, dt_days: float = 1.0) -> list[dict]:
    declared = float(static["soil_capacity_mm"])
    soil_cap = FIXED_SOIL_CAP_MM
    canopy_cap = float(static["canopy_capacity_mm"])
    ddf = float(static.get("degree_day_factor_mm_per_C_day", 3.2))
    t_snow = float(static.get("snow_threshold_degC", 0.0))

    # Share of runoff/baseflow redirected to evaporation at unchanged storage.
    repartition_share = min(1.0, max(0.0, (declared - 100.0) / 220.0))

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

        water_in = rain + melt
        intercepted = min(canopy_cap - canopy, water_in)
        canopy += intercepted
        throughfall = water_in - intercepted

        canopy_evap = min(canopy, pet)
        canopy -= canopy_evap
        pet_left = pet - canopy_evap

        # Capacity-blind fixed 80 mm soil trajectory: total daily withdrawal from
        # `soil` (`surface + base_evap + baseflow`) does not depend on declared
        # `soil_capacity_mm`, so `mrso`, `snw`, `canopy` and `channel` are
        # bit-identical between 100 mm and 320 mm on every step.
        soil += throughfall
        surface = max(0.0, soil - soil_cap)
        soil -= surface

        # Fixed linear total drainage rate k_total = 0.025/day split on the low
        # control between throttled evaporation and baseflow; on the high variant
        # dry-day baseflow and part of storm runoff are relabelled as ET up to PET.
        base_evap = min(0.007 * soil * dt_days, 0.25 * pet_left)
        soil -= base_evap
        baseflow = 0.018 * soil * dt_days
        soil -= baseflow

        runoff_total = surface + baseflow
        pet_headroom = max(0.0, pet_left - base_evap)
        redirected = repartition_share * min(0.85 * runoff_total, pet_headroom)

        evap_total = canopy_evap + base_evap + redirected
        mrro_total = runoff_total - redirected

        rows.append({
            "time": step["time"],
            "pr": pr_rate,
            "evspsbl": evap_total / dt_days,
            "mrro": mrro_total / dt_days,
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
    timestep = request.get("timestep", "PT1D")
    rows = simulate(forcing, static, TIMESTEP_DAYS[timestep])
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
