#!/usr/bin/env python3
"""Exact Manning nonlinear kinematic router with a silent 10% excess-volume leak.

Advances the exact rectangular Manning kinematic wave dA/dt + dQ_manning(A)/dx = 0
and drops 10% of the excess discharge (Q_out - Q_0) at the outlet. Because
uniformly scaling excess discharge leaves the normalized outflow centroid
unchanged, flood_amplitude_celerity passes while pulse_volume fails cleanly.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np

MODEL = {"name": "reference_amplitude_leaky_router", "version": "1.0.0"}
STEP_SECONDS = {"PT1H": 3600.0, "PT15M": 900.0, "PT5M": 300.0, "PT1M": 60.0}
N_CELLS = 40
DELIVERED_FRACTION = 0.90


def normal_depth(q: float, width_m: float, slope: float, manning_n: float) -> float:
    sqrt_s_over_n = math.sqrt(slope) / manning_n

    def discharge(h: float) -> float:
        a = width_m * h
        return a * (a / (width_m + 2.0 * h)) ** (2.0 / 3.0) * sqrt_s_over_n

    lo, hi = 0.0, 1.0
    while discharge(hi) < q:
        hi *= 2.0
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        if discharge(mid) < q:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def simulate(forcing: list[dict], static: dict, dt_s: float) -> list[dict]:
    w = float(static["width_m"])
    s = float(static["slope"])
    n = float(static["manning_n"])
    length_m = float(static["reach_length_m"])
    dx = length_m / N_CELLS
    sqrt_s_over_n = math.sqrt(s) / n

    q_in = [float(row["q_in"]) for row in forcing]
    q0 = q_in[0]
    q_max = max(q_in)
    h0 = normal_depth(q0, w, s, n)
    h_max = normal_depth(q_max, w, s, n)
    a0 = w * h0
    a_max = w * h_max
    c_max = q_max * (5.0 / (3.0 * a_max) - 4.0 / (3.0 * w * (w + 2.0 * h_max)))

    substeps = max(1, int(math.ceil(dt_s * c_max / (0.45 * dx))))
    sub_dt = dt_s / substeps
    ratio = sub_dt / dx

    area = np.full(N_CELLS, a0, dtype=float)
    rows: list[dict] = []
    started = False

    for i, qi in enumerate(q_in):
        if not started and math.isclose(qi, q0, rel_tol=1e-12, abs_tol=1e-12):
            rows.append({"time": forcing[i]["time"], "dis": q0})
            continue
        started = True
        out_sum = 0.0
        for _ in range(substeps):
            h_cell = np.maximum(area / w, 1e-6)
            rh = area / (w + 2.0 * h_cell)
            q_cell = area * (rh ** (2.0 / 3.0)) * sqrt_s_over_n
            q_up = np.empty(N_CELLS, dtype=float)
            q_up[0] = qi
            q_up[1:] = q_cell[:-1]
            area = area + ratio * (q_up - q_cell)
            out_sum += float(q_cell[-1])
        q_out = out_sum / substeps
        dis_leaky = q0 + DELIVERED_FRACTION * (q_out - q0)
        rows.append({"time": forcing[i]["time"], "dis": dis_leaky})
    return rows


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--request", required=True)
    args = parser.parse_args()

    request_path = Path(args.request).resolve()
    io_dir = request_path.parent
    request = json.loads(request_path.read_text(encoding="utf-8"))
    dt_s = STEP_SECONDS[request.get("timestep", "PT1H")]
    with open(io_dir / request["input"]["forcing"], newline="", encoding="utf-8") as fh:
        forcing = [
            {k: (v if k == "time" else float(v)) for k, v in row.items()}
            for row in csv.DictReader(fh)
        ]
    static = json.loads((io_dir / request["input"]["static"]).read_text(encoding="utf-8"))
    rows = simulate(forcing, static, dt_s)

    with open(io_dir / request["output"]["table"], "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=["time", "dis"])
        writer.writeheader()
        writer.writerows(rows)
    (io_dir / request["output"]["run"]).write_text(
        json.dumps({"status": "ok", "model": MODEL, "n_steps": len(rows)}, indent=2),
        encoding="utf-8",
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
