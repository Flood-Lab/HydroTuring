#!/usr/bin/env python3
"""HydroTuring adapter. Standard library only, to show that the /io contract
needs no scientific Python stack and could be written in any language."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

MODEL = {"name": "reference_calendar_melt", "version": "1.0.0"}

COLUMNS = ["time", "mrro"]

# Months in which every fall is stored as snow, and the depth released on each
# day of the others. Both come from the date; neither ever meets the air.
SNOW_MONTHS = (11, 12, 1, 2, 3)
MELT_MM_PER_DAY = 10.0

EVAP_SHAPE = 0.5  # soil moisture at which evaporation reaches its potential rate


# Steps the contract can name, as a fraction of a day. Forcing and reported
# fluxes are rates in mm per day at every step.
TIMESTEP_DAYS = {
    "PT1D": 1.0,
    "PT1H": 1.0 / 24.0,
    "PT15M": 1.0 / 96.0,
    "PT5M": 1.0 / 288.0,
    "PT1M": 1.0 / 1440.0,
}


def simulate(forcing, static, dt_days=1.0):
    """The bucket with a snowpack that keeps the calendar.

    From November to March every fall is stored, and from April the pack is
    released at a fixed rate, whatever the air is doing. Water is conserved,
    the pack fills in winter and empties in spring, and in an ordinary year
    the hydrograph looks right. The one fault is that `tas` is never used, so
    a mild winter holds its rain exactly as a frozen one holds its snow.

    It reports runoff alone, so no pack budget can be asked of it.
    """
    soil_cap = static["soil_capacity_mm"]
    canopy_cap = static["canopy_capacity_mm"]
    k_base = static["baseflow_coefficient"]

    soil = 0.5 * soil_cap
    swe = 0.0
    canopy = 0.0
    rows = []
    for step in forcing:
        pr = step["pr"] * dt_days
        pet = step["pet"] * dt_days
        winter = int(str(step["time"])[5:7]) in SNOW_MONTHS

        snowfall = pr if winter else 0.0
        swe += snowfall
        melt = 0.0 if winter else min(swe, MELT_MM_PER_DAY * dt_days)
        swe -= melt

        water_in = pr - snowfall + melt
        intercepted = min(canopy_cap - canopy, water_in)
        canopy += intercepted
        canopy_evap = min(canopy, pet)
        canopy -= canopy_evap
        pet_left = pet - canopy_evap

        soil += water_in - intercepted
        surface = max(0.0, soil - soil_cap)
        soil -= surface
        baseflow = k_base * soil * dt_days
        soil -= baseflow
        soil -= min(soil, pet_left * min(1.0, soil / (EVAP_SHAPE * soil_cap)))

        rows.append({"time": step["time"], "mrro": (surface + baseflow) / dt_days})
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

    timestep = request.get("timestep", "PT1D")
    if timestep not in TIMESTEP_DAYS:
        raise SystemExit(f"unsupported timestep {timestep!r}")
    rows = simulate(forcing, static, TIMESTEP_DAYS[timestep])

    out = io_dir / request["output"]["table"]
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLUMNS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)

    (io_dir / request["output"]["run"]).write_text(
        json.dumps({"status": "ok", "model": MODEL, "n_steps": len(rows)}, indent=2)
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
