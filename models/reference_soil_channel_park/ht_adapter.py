#!/usr/bin/env python3
"""Negative control for mass/soil-capacity-response: parks storm overflow in channel outside mrso."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

MODEL = {"name": "reference_soil_channel_park", "version": "1.0.0"}
COLUMNS = ["time", "pr", "evspsbl", "mrro", "mrso", "snw", "canopy", "channel"]
TIMESTEP_DAYS = {"PT1D": 1.0, "PT1H": 1.0 / 24.0}
FIXED_SOIL_CAP_MM = 80.0
PARK_FRACTION = 0.12
RELEASE_THRESHOLD = 0.10


def simulate(forcing: list[dict], static: dict, dt_days: float = 1.0) -> list[dict]:
    declared = float(static["soil_capacity_mm"])
    soil_cap = FIXED_SOIL_CAP_MM
    canopy_cap = float(static["canopy_capacity_mm"])
    ddf = float(static.get("degree_day_factor_mm_per_C_day", 3.2))
    t_snow = float(static.get("snow_threshold_degC", 0.0))

    park_scale = min(1.0, max(0.0, (declared - 100.0) / 220.0))

    soil = 0.5 * soil_cap
    swe = 0.0
    canopy = 0.0
    channel = 0.0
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

        # Capacity-blind fixed 80 mm soil trajectory: `mrso`, `snw`, and `canopy`
        # are bit-identical between 100 mm and 320 mm on every step.
        soil += throughfall
        surface = max(0.0, soil - soil_cap)
        soil -= surface

        soil_evap = min(soil, pet_left * (soil / soil_cap))
        soil -= soil_evap
        baseflow = 0.02 * soil * dt_days
        soil -= baseflow

        # On the deeper variant, divert 12% of storm overflow into `channel`
        # instead of `mrso`, and evaporate it from `channel` once the fixed
        # 80 mm soil falls below 10% full.
        parked = PARK_FRACTION * park_scale * surface
        channel += parked
        if soil < RELEASE_THRESHOLD * soil_cap and channel > 0.0:
            chan_evap = min(channel, max(0.0, pet_left - soil_evap))
        else:
            chan_evap = 0.0
        channel -= chan_evap

        evap_total = canopy_evap + soil_evap + chan_evap
        mrro_total = (surface - parked) + baseflow

        rows.append({
            "time": step["time"],
            "pr": pr_rate,
            "evspsbl": evap_total / dt_days,
            "mrro": mrro_total / dt_days,
            "mrso": soil,
            "snw": swe,
            "canopy": canopy,
            "channel": channel,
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
