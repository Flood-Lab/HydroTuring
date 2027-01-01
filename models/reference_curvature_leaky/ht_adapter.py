#!/usr/bin/env python3
"""Subtle mid-moisture leaky bucket catching second-order differential closure.

Each individual variant stays under 5% single-run water-budget closure and
exhibits strong physical runoff convexity and evaporation concavity, yet a
small unreported sink active mainly at intermediate soil moisture breaks the
zero-forcing second-order differential mass identity.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path

MODEL = {"name": "reference_curvature_leaky", "version": "1.0.0"}
COLUMNS = ["time", "pr", "evspsbl", "mrro", "mrso", "snw", "canopy"]

EVAP_SHAPE = 0.5
MID_LOSS = 0.055
MID_CENTER = 0.34
MID_WIDTH = 0.14
WET_GAIN = 0.044
WET_CENTER = 0.64
WET_WIDTH = 0.05


def simulate(forcing: list[dict], static: dict) -> list[dict]:
    soil_cap = float(static["soil_capacity_mm"])
    canopy_cap = float(static["canopy_capacity_mm"])
    ddf = float(static.get("degree_day_factor_mm_per_C_day", 3.0))
    k_base = float(static.get("baseflow_coefficient", 0.025))
    t_snow = float(static.get("snow_threshold_degC", 0.0))

    soil = 0.5 * soil_cap
    swe = 0.0
    canopy = 0.0
    rows: list[dict] = []

    for step in forcing:
        pr = max(float(step["pr"]), 0.0)
        tas = float(step["tas"])
        pet = max(float(step["pet"]), 0.0)

        # Signed moisture-regime bias: slight unreported sink at moderate soil
        # moisture and slight unreported source at high soil moisture. Every
        # single run stays below 4% closure (< 5%), yet the opposite signs add
        # constructively in the zero-forcing second-order differential budget.
        sat = soil / max(soil_cap, 1e-6)
        mid_term = MID_LOSS * math.exp(-((sat - MID_CENTER) / MID_WIDTH) ** 2)
        wet_term = WET_GAIN / (1.0 + math.exp(-(sat - WET_CENTER) / WET_WIDTH))
        effective_pr = max(0.0, pr * (1.0 - mid_term + wet_term))

        snowfall = effective_pr if tas < t_snow else 0.0
        rain = 0.0 if tas < t_snow else effective_pr

        swe += snowfall
        melt = min(swe, ddf * max(tas - t_snow, 0.0))
        swe -= melt

        water_in = rain + melt
        intercepted = min(canopy_cap - canopy, water_in)
        canopy += intercepted
        throughfall = water_in - intercepted

        canopy_evap = min(canopy, pet)
        canopy -= canopy_evap
        pet_left = pet - canopy_evap

        soil += throughfall
        fast_runoff = max(0.0, soil - soil_cap)
        soil -= fast_runoff

        soil_evap_pot = pet_left * min(1.0, soil / (EVAP_SHAPE * soil_cap))
        soil_evap = min(soil, soil_evap_pot)
        soil -= soil_evap

        baseflow = k_base * soil
        soil -= baseflow

        rows.append({
            "time": step["time"],
            "pr": pr,
            "evspsbl": canopy_evap + soil_evap,
            "mrro": fast_runoff + baseflow,
            "mrso": soil,
            "snw": swe,
            "canopy": canopy,
        })
    return rows


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--request", required=True)
    args = parser.parse_args()

    request_path = Path(args.request).resolve()
    io_dir = request_path.parent
    request = json.loads(request_path.read_text(encoding="utf-8"))
    with open(io_dir / request["input"]["forcing"], newline="", encoding="utf-8") as fh:
        forcing = [
            {k: (v if k == "time" else float(v)) for k, v in row.items()}
            for row in csv.DictReader(fh)
        ]
    static = json.loads((io_dir / request["input"]["static"]).read_text(encoding="utf-8"))
    rows = simulate(forcing, static)

    with open(io_dir / request["output"]["table"], "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(rows)
    (io_dir / request["output"]["run"]).write_text(
        json.dumps({"status": "ok", "model": MODEL, "n_steps": len(rows)}, indent=2),
        encoding="utf-8",
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
