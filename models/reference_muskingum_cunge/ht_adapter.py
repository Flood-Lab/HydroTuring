#!/usr/bin/env python3
"""Conservative sub-reached diffusive-wave / Muskingum-Cunge reach router."""

from __future__ import annotations

import argparse
import csv
import json
import math
import time
from pathlib import Path

import numpy as np

MODEL = {"name": "reference_muskingum_cunge", "version": "1.0.0"}
STEP_SECONDS = {"PT1H": 3600.0, "PT15M": 900.0, "PT5M": 300.0, "PT1M": 60.0}


def normal_depth(q: float, width: float, slope: float, manning_n: float) -> float:
    """Rectangular Manning normal depth (m) by bisection."""
    if q <= 0.0:
        return 0.0
    factor = (slope ** 0.5) / manning_n

    def discharge(h: float) -> float:
        area = width * h
        return area * ((area / (width + 2.0 * h)) ** (2.0 / 3.0)) * factor

    lo, hi = 0.0, 1.0
    while discharge(hi) < q:
        hi *= 2.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if discharge(mid) < q:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def manning_celerity(q: float, width: float, slope: float, manning_n: float) -> float:
    h = normal_depth(q, width, slope, manning_n)
    area = width * h
    perim = width + 2.0 * h
    return q * (5.0 / (3.0 * area) - 4.0 / (3.0 * width * perim))


def route_diffusive_reach(
    q_in: np.ndarray,
    dt_s: float,
    width: float,
    slope: float,
    manning_n: float,
    length_m: float,
    area_km2: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Conservative finite-volume diffusive-wave / Muskingum-Cunge solver.

    Solves dA/dt + dQ/dx = d/dx(D dA/dx) with D = Q / (2 B S0) on N equal
    sub-reaches under exact piecewise-constant inflow over each step dt_s.
    Because interior face fluxes cancel telescopically, the reach volume obeys
    exact hourly conservation: V(t) - V(t-1) == (q_in[t] - dis[t]) * dt_s.
    """
    n_cells = max(12, round(length_m / 1000.0))
    dx = length_m / n_cells
    q_max = max(float(np.max(q_in)), 1.0)
    c_max = manning_celerity(q_max, width, slope, manning_n)
    d_max = q_max / (2.0 * width * slope)

    dt_adv = 0.35 * dx / max(c_max, 1e-6)
    dt_diff = 0.18 * (dx ** 2) / max(d_max, 1e-6)
    n_sub = max(1, math.ceil(dt_s / min(dt_adv, dt_diff)))
    dt_sub = dt_s / n_sub

    root_s_over_n = (slope ** 0.5) / manning_n
    h0 = normal_depth(max(float(q_in[0]), 1e-6), width, slope, manning_n)
    vol = np.full(n_cells, width * h0 * dx, dtype=float)
    mm_per_m3 = 1.0 / (area_km2 * 1.0e3)

    dis_out = np.zeros(len(q_in), dtype=float)
    channel_mm = np.zeros(len(q_in), dtype=float)

    for t in range(len(q_in)):
        q_up = float(q_in[t])
        out_sum = 0.0
        for _ in range(n_sub):
            h = np.maximum(vol / (width * dx), 1e-9)
            area = width * h
            hyd_r = area / (width + 2.0 * h)
            q_cell = area * (hyd_r ** (2.0 / 3.0)) * root_s_over_n
            d_cell = q_cell / (2.0 * width * slope)

            # Interior face fluxes: upwind Manning advection + centered Cunge diffusion.
            d_face = 0.5 * (d_cell[:-1] + d_cell[1:])
            q_face = q_cell[:-1] - d_face * (area[1:] - area[:-1]) / dx
            q_face = np.maximum(q_face, 0.0)

            q_out = float(q_cell[-1])
            flux_in = np.empty(n_cells, dtype=float)
            flux_out = np.empty(n_cells, dtype=float)
            flux_in[0] = q_up
            flux_in[1:] = q_face
            flux_out[:-1] = q_face
            flux_out[-1] = q_out

            vol = vol + (flux_in - flux_out) * dt_sub
            out_sum += q_out

        dis_out[t] = out_sum / n_sub
        channel_mm[t] = float(np.sum(vol)) * mm_per_m3

    return dis_out, channel_mm


def run_adapter(
    request_path: Path,
    model_meta: dict,
    transform=None,
) -> None:
    t0 = time.monotonic()
    req_path = request_path.resolve()
    io_dir = req_path.parent
    req = json.loads(req_path.read_text(encoding="utf-8"))
    dt_s = STEP_SECONDS[req["timestep"]]
    static = json.loads((io_dir / req["input"]["static"]).read_text(encoding="utf-8"))

    times: list[str] = []
    q_in_vals: list[float] = []
    with open(io_dir / req["input"]["forcing"], newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            times.append(row["time"])
            q_in_vals.append(float(row["q_in"]))

    q_in = np.asarray(q_in_vals, dtype=float)
    width = float(static["width_m"])
    slope = float(static["slope"])
    manning_n = float(static["manning_n"])
    length_m = float(static["reach_length_m"])
    area_km2 = float(static["area_km2"])

    if transform is None:
        dis_out, channel_mm = route_diffusive_reach(
            q_in, dt_s, width, slope, manning_n, length_m, area_km2
        )
    else:
        dis_out, channel_mm = transform(
            q_in, dt_s, width, slope, manning_n, length_m, area_km2
        )

    out_path = io_dir / req["output"]["table"]
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(["time", "dis", "channel"])
        for t_str, d_val, c_val in zip(times, dis_out, channel_mm, strict=True):
            writer.writerow([t_str, f"{d_val:.10f}", f"{c_val:.10f}"])

    meta = {
        "model": model_meta,
        "case_id": req["case_id"],
        "status": "ok",
        "n_steps": len(times),
        "wall_seconds": round(time.monotonic() - t0, 4),
    }
    (io_dir / req["output"]["run"]).write_text(json.dumps(meta, indent=2), encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--request", required=True)
    args = parser.parse_args()
    run_adapter(Path(args.request), MODEL)


if __name__ == "__main__":
    main()
