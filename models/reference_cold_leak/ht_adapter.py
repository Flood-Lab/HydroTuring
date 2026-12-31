#!/usr/bin/env python3
"""HydroTuring adapter. Standard library only, to show that the /io contract
needs no scientific Python stack and could be written in any language."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

MODEL = {"name": "reference_cold_leak", "version": "1.0.0"}

COLUMNS = ["time", "mrro"]

# The share of every day's precipitation that reaches the outlet the same day,
# whatever the air temperature. A direct-runoff term is ordinary; leaving it on
# when the precipitation is snow is the fault.
QUICK_FRACTION = 0.10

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
    """The bucket with a direct-runoff term that ignores the phase.

    Everything else is `reference_bucket`: the snowpack is driven by the air
    temperature, the soil fills and spills, and every store closes. The one
    fault is that a tenth of each snowfall is in the river the day it falls.

    It reports runoff alone, as most published rainfall-runoff models do, so a
    probe that needs the pack's own budget cannot be asked of it.
    """
    soil_cap = static["soil_capacity_mm"]
    canopy_cap = static["canopy_capacity_mm"]
    ddf = static["degree_day_factor_mm_per_C_day"]
    k_base = static["baseflow_coefficient"]
    t_snow = static["snow_threshold_degC"]

    soil = 0.5 * soil_cap
    swe = 0.0
    canopy = 0.0
    rows = []
    for step in forcing:
        tas = step["tas"]
        pr = step["pr"] * dt_days
        pet = step["pet"] * dt_days
        quick = QUICK_FRACTION * pr
        rest = pr - quick

        snowfall = rest if tas < t_snow else 0.0
        swe += snowfall
        melt = min(swe, ddf * max(tas - t_snow, 0.0) * dt_days)
        swe -= melt

        water_in = rest - snowfall + melt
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

        rows.append({"time": step["time"], "mrro": (quick + surface + baseflow) / dt_days})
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
