#!/usr/bin/env python3
"""Warm dry bare-soil sensible-heat exchange reference (Python standard library only)."""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path

MODEL = {"name": "reference_sensible_heat", "version": "1.0.0"}
COLUMNS = ["time", "pr", "hfls", "hfss", "hfg", "hfg_bottom", "sensible_heat_conductance", "ts_sensible", "rn"]
TIMESTEP_DAYS = {"PT1H": 1.0 / 24.0}
STEFAN_BOLTZMANN = 5.670374419e-8
ALBEDO = 0.20
EMISSIVITY = 0.96
R_DRY_AIR = 287.05
CP_AIR = 1004.0
BULK_TRANSFER_COEFF = 0.005
SOIL_TOP_CONDUCTANCE = 6.0
SOIL_BOTTOM_CONDUCTANCE = 1.0
SOIL_HEAT_CAPACITY = 4.0e5


def _solve_surface(layer_k: float, air_k: float, sw: float, lw: float, g: float) -> float:
    absorbed = (1.0 - ALBEDO) * sw + EMISSIVITY * lw
    skin = max(200.0, layer_k)
    for _ in range(30):
        res = (
            EMISSIVITY * STEFAN_BOLTZMANN * skin**4
            + g * (skin - air_k)
            + SOIL_TOP_CONDUCTANCE * (skin - layer_k)
            - absorbed
        )
        deriv = (
            4.0 * EMISSIVITY * STEFAN_BOLTZMANN * skin**3
            + g
            + SOIL_TOP_CONDUCTANCE
        )
        delta = res / deriv
        skin -= delta
        if abs(delta) < 1e-11:
            break
    else:
        raise ValueError("sensible-heat reference skin temperature did not converge")
    return skin


def simulate(
    forcing,
    static,
    dt_days: float = 1.0 / 24.0,
    *,
    conductance_report_scale: float = 1.0,
    zero_exchange: bool = False,
    substep_seconds: float = 60.0,
):
    seconds = dt_days * 86400.0
    n_sub = max(1, math.ceil(seconds / substep_seconds))
    step_s = seconds / n_sub

    initial_k = float(static["soil_temperature_initial"])
    deep_k = initial_k
    layer_k = initial_k
    rows = []

    for step in forcing:
        air_k = float(step["tas"]) + 273.15
        sw = float(step["rsds"])
        lw = float(step["rlds"])
        wind = float(step["sfcWind"])
        ps = float(step["ps"])
        huss = float(step["huss"])

        density = ps / (R_DRY_AIR * air_k * (1.0 + 0.61 * huss))
        g_native = density * CP_AIR * BULK_TRANSFER_COEFF * wind

        if zero_exchange:
            rows.append(
                {
                    "time": step["time"],
                    "pr": step["pr"],
                    "hfls": 0.0,
                    "hfss": 0.0,
                    "hfg": 0.0,
                    "hfg_bottom": 0.0,
                    "sensible_heat_conductance": g_native,
                    "ts_sensible": air_k,
                    "rn": 0.0,
                }
            )
            continue

        def rates(temp_k: float):
            skin = _solve_surface(temp_k, air_k, sw, lw, g_native)
            hfss = g_native * (skin - air_k)
            hfg = SOIL_TOP_CONDUCTANCE * (skin - temp_k)
            hfg_bot = SOIL_BOTTOM_CONDUCTANCE * (temp_k - deep_k)
            rn = (1.0 - ALBEDO) * sw + EMISSIVITY * lw - EMISSIVITY * STEFAN_BOLTZMANN * skin**4
            dtemp = (hfg - hfg_bot) / SOIL_HEAT_CAPACITY
            return dtemp, (skin, hfss, hfg, hfg_bot, rn)

        acc = [0.0] * 5
        for _ in range(n_sub):
            k1, f1 = rates(layer_k)
            k2, f2 = rates(layer_k + 0.5 * step_s * k1)
            k3, f3 = rates(layer_k + 0.5 * step_s * k2)
            k4, f4 = rates(layer_k + step_s * k3)
            layer_k += step_s * (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0
            for idx in range(5):
                acc[idx] += step_s * (f1[idx] + 2.0 * f2[idx] + 2.0 * f3[idx] + f4[idx]) / 6.0

        ts_mean, hfss_mean, hfg_mean, hfg_bot_mean, rn_mean = (v / seconds for v in acc)
        rows.append(
            {
                "time": step["time"],
                "pr": step["pr"],
                "hfls": 0.0,
                "hfss": hfss_mean,
                "hfg": hfg_mean,
                "hfg_bottom": hfg_bot_mean,
                "sensible_heat_conductance": g_native * conductance_report_scale,
                "ts_sensible": ts_mean,
                "rn": rn_mean,
            }
        )
    return rows


def main(model=MODEL, simulate_model=simulate) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--request", required=True)
    args = parser.parse_args()
    request_path = Path(args.request).resolve()
    io_dir = request_path.parent
    request = json.loads(request_path.read_text())
    with (io_dir / request["input"]["forcing"]).open(newline="") as fh:
        forcing = list(csv.DictReader(fh))
    for step in forcing:
        for key in ("pr", "tas", "rsds", "rlds", "sfcWind", "huss", "ps"):
            if key in step:
                step[key] = float(step[key])
    static = json.loads((io_dir / request["input"]["static"]).read_text())
    timestep = request["timestep"]
    if timestep not in TIMESTEP_DAYS:
        raise SystemExit(f"unsupported timestep {timestep!r}")
    rows = simulate_model(forcing, static, TIMESTEP_DAYS[timestep])

    output_path = io_dir / request["output"]["table"]
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(rows)
    (io_dir / request["output"]["run"]).write_text(
        json.dumps(
            {
                "status": "ok",
                "model": model,
                "n_steps": len(rows),
                "exchange_scope": "dry snow-free bare surface with wind-dependent bulk conductance",
            },
            indent=2,
        )
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
