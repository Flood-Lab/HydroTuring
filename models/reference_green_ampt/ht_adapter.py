#!/usr/bin/env python3
"""Implicit Green-Ampt infiltration-ponding reference adapter.

Solves exact wetting-front infiltration F(t) with suction head psi_f, moisture
deficit delta_theta, and saturated hydraulic conductivity K_s over hourly
sub-steps inside each forcing interval, coupled to canopy interception, snow,
soil-moisture-limited evaporation, and linear baseflow. Conserves mass to
machine precision at every step.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

MODEL = {"name": "reference_green_ampt", "version": "1.0.0"}
COLUMNS = ["time", "pr", "evspsbl", "mrro", "mrso", "snw", "canopy"]
TIMESTEP_DAYS = {"PT1D": 1.0, "PT1H": 1.0 / 24.0}
KS_MM_DAY = 14.0
PSI_DTHETA_MM = 45.0
EVAP_SHAPE = 0.5


def _green_ampt_step(
    rate_mm_day: float,
    dt_days: float,
    cum_f: float,
    soil: float,
    soil_cap: float,
    n_sub: int = 24,
) -> tuple[float, float, float]:
    """Return (infiltration_mm, surface_runoff_mm, new_cum_f) over dt_days."""
    dt_s = dt_days / n_sub
    infilt = 0.0
    surf_q = 0.0
    for _ in range(n_sub):
        deficit = max(soil_cap - (soil + infilt), 0.0)
        if deficit <= 1.0e-12:
            surf_q += rate_mm_day * dt_s
            continue
        dry_frac = max(deficit / max(soil_cap, 1.0), 0.05)
        psi_eff = PSI_DTHETA_MM * dry_frac
        f_cap = KS_MM_DAY * (1.0 + psi_eff / max(cum_f, 1.0))
        if rate_mm_day <= f_cap:
            df_sub = min(rate_mm_day * dt_s, deficit)
        else:
            f0 = max(cum_f, 1.0e-6)
            f1 = f0 + KS_MM_DAY * dt_s
            for _ in range(14):
                res = (
                    (f1 - f0)
                    - psi_eff * math.log((f1 + psi_eff) / (f0 + psi_eff))
                    - KS_MM_DAY * dt_s
                )
                jac = 1.0 - psi_eff / (f1 + psi_eff)
                f1 = max(f0 + 1.0e-12, f1 - res / max(jac, 1.0e-9))
            df_sub = min(f1 - f0, rate_mm_day * dt_s, deficit)
        infilt += df_sub
        cum_f += df_sub
        surf_q += max(0.0, rate_mm_day * dt_s - df_sub)
    return infilt, surf_q, cum_f


def simulate(forcing: list[dict], static: dict, dt_days: float = 1.0) -> list[dict]:
    soil_cap = float(static.get("soil_capacity_mm", 200.0))
    canopy_cap = float(static.get("canopy_capacity_mm", 1.0))
    ddf = float(static.get("degree_day_factor_mm_per_C_day", 3.0))
    k_base = float(static.get("baseflow_coefficient", 0.02))
    t_snow = float(static.get("snow_threshold_degC", 0.0))

    soil = 0.5 * soil_cap
    swe = 0.0
    canopy = 0.0
    cum_f = 0.0
    rows: list[dict] = []

    for step in forcing:
        pr_rate = float(step["pr"])
        tas = float(step["tas"])
        pet_rate = float(step["pet"])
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

        if throughfall <= 1.0e-12:
            cum_f = max(0.0, cum_f * math.exp(-0.25 * dt_days))
            infilt = 0.0
            surface = 0.0
        else:
            infilt, surface, cum_f = _green_ampt_step(
                throughfall / dt_days, dt_days, cum_f, soil, soil_cap
            )
            soil += infilt

        baseflow = k_base * soil * dt_days
        soil -= baseflow
        soil_evap = min(soil, pet_left * min(1.0, soil / (EVAP_SHAPE * soil_cap)))
        soil -= soil_evap

        rows.append(
            {
                "time": step["time"],
                "pr": pr_rate,
                "evspsbl": (canopy_evap + soil_evap) / dt_days,
                "mrro": (surface + baseflow) / dt_days,
                "mrso": soil,
                "snw": swe,
                "canopy": canopy,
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
    static = json.loads((io_dir / request["input"]["static"]).read_text())
    dt_days = TIMESTEP_DAYS[request.get("timestep", "PT1D")]
    rows = simulate(forcing, static, dt_days)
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
