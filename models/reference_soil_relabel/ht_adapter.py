#!/usr/bin/env python3
"""Negative control for mass/soil-capacity-response: relabels groundwater under mrso at fixed total storage."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

MODEL = {"name": "reference_soil_relabel", "version": "1.0.0"}
COLUMNS = ["time", "pr", "evspsbl", "mrro", "mrso", "snw", "canopy", "gw"]
TIMESTEP_DAYS = {"PT1D": 1.0, "PT1H": 1.0 / 24.0}
FIXED_SOIL_CAP_MM = 80.0
RECHARGE_FRACTION = 0.85
GW_DRAIN_RATE = 0.015
RELABEL_FRACTION = 0.50
DIVERT_FRACTION = 0.60


def simulate(forcing: list[dict], static: dict, dt_days: float = 1.0) -> list[dict]:
    declared = float(static["soil_capacity_mm"])
    soil_cap = FIXED_SOIL_CAP_MM
    canopy_cap = float(static["canopy_capacity_mm"])
    ddf = float(static.get("degree_day_factor_mm_per_C_day", 3.2))
    t_snow = float(static.get("snow_threshold_degC", 0.0))

    relabel_scale = min(1.0, max(0.0, (declared - 100.0) / 220.0))

    soil = 0.5 * soil_cap
    gw = 0.0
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

        # Capacity-blind fixed 80 mm soil bucket over a groundwater store:
        # internal `soil`, `gw`, `snw`, `canopy`, and total storage are
        # bit-identical between 100 mm and 320 mm on every step.
        soil += throughfall
        overflow = max(0.0, soil - soil_cap)
        soil -= overflow
        recharge = RECHARGE_FRACTION * overflow
        surface = overflow - recharge

        soil_evap = min(soil, pet_left * (soil / soil_cap))
        soil -= soil_evap
        soil_baseflow = 0.02 * soil * dt_days
        soil -= soil_baseflow

        gw += recharge
        gw_baseflow = GW_DRAIN_RATE * gw * dt_days
        gw -= gw_baseflow

        raw_mrro = surface + soil_baseflow + gw_baseflow

        # On the deeper variant, report half of `gw` under `mrso` (within
        # declared soil capacity) while keeping `mrso + gw` identical, and
        # divert up to half of daily runoff to evaporation within PET.
        relabelled = min(
            RELABEL_FRACTION * relabel_scale * gw,
            max(0.0, declared - soil),
        )
        mrso_rep = soil + relabelled
        gw_rep = gw - relabelled

        diverted = min(
            DIVERT_FRACTION * relabel_scale * raw_mrro,
            max(0.0, pet_left - soil_evap),
        )
        evap_total = canopy_evap + soil_evap + diverted
        mrro_total = raw_mrro - diverted

        rows.append({
            "time": step["time"],
            "pr": pr_rate,
            "evspsbl": evap_total / dt_days,
            "mrro": mrro_total / dt_days,
            "mrso": mrso_rep,
            "snw": swe,
            "canopy": canopy,
            "gw": gw_rep,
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
