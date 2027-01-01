#!/usr/bin/env python3
"""Conservative nonlinear kinematic router with inverted amplitude response.

Solves dA/dt + dQ/dx = 0 using a convex A(Q) relation:
    A(Q) - A_0 = (1/c_0) * [(Q - Q_0) + BETA * (Q - Q_0)^2 / Q_0]
so wave celerity c(Q) = dQ/dA = c_0 / (1 + 2 * BETA * (Q - Q_0) / Q_0) strictly
decreases with discharge. Volume is conserved to machine precision, yet larger
flood waves arrive later than smaller ones.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np

MODEL = {"name": "reference_inverted_amplitude_router", "version": "1.0.0"}
STEP_SECONDS = {"PT1H": 3600.0, "PT15M": 900.0, "PT5M": 300.0, "PT1M": 60.0}
N_CELLS = 40
BETA = 0.15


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

    q_in = [float(row["q_in"]) for row in forcing]
    q0 = q_in[0]
    h0 = normal_depth(q0, w, s, n)
    a0 = w * h0
    c0 = q0 * (5.0 / (3.0 * a0) - 4.0 / (3.0 * w * (w + 2.0 * h0)))

    # Maximum wave speed is c0 (since c(Q) <= c0 for Q >= q0).
    substeps = max(1, int(math.ceil(dt_s * c0 / (0.45 * dx))))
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
            u = np.maximum(0.0, (c0 / q0) * (area - a0))
            x = (-1.0 + np.sqrt(1.0 + 4.0 * BETA * u)) / (2.0 * BETA)
            q_cell = q0 * (1.0 + x)
            q_up = np.empty(N_CELLS, dtype=float)
            q_up[0] = qi
            q_up[1:] = q_cell[:-1]
            area = area + ratio * (q_up - q_cell)
            out_sum += float(q_cell[-1])
        rows.append({"time": forcing[i]["time"], "dis": out_sum / substeps})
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
