#!/usr/bin/env python3
"""Linear fixed-base-flow Manning celerity router.

Computes the exact rectangular Manning kinematic celerity c_kin(Q_0) at the
initial base flow and applies an exact volume-conserving fractional-hour
translation delay L / c_kin(Q_0). Because the celerity responds accurately to
slope and roughness at fixed Q_0 and never amplifies or dips a hydrograph, it
passes slope-roughness-monotonicity and passive-reach-attenuation while failing
flood-amplitude-celerity due to linear superposition.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path

MODEL = {"name": "reference_linear_celerity_router", "version": "1.0.0"}
STEP_SECONDS = {"PT1H": 3600.0, "PT15M": 900.0, "PT5M": 300.0, "PT1M": 60.0}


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


def baseflow_celerity(q0: float, static: dict) -> float:
    w = float(static["width_m"])
    s = float(static["slope"])
    n = float(static["manning_n"])
    h = normal_depth(q0, w, s, n)
    area = w * h
    perim = w + 2.0 * h
    return q0 * (5.0 / (3.0 * area) - 4.0 / (3.0 * w * perim))


def simulate(forcing: list[dict], static: dict, dt_s: float) -> list[dict]:
    q_in = [float(row["q_in"]) for row in forcing]
    q0 = q_in[0]
    c0 = baseflow_celerity(q0, static)
    delay_steps = float(static["reach_length_m"]) / c0 / dt_s
    whole = int(math.floor(delay_steps))
    frac = delay_steps - whole

    n_rows = len(q_in)
    rows: list[dict] = []
    for i in range(n_rows):
        idx_a = i - whole
        idx_b = idx_a - 1
        qa = q_in[idx_a] if idx_a >= 0 else q0
        qb = q_in[idx_b] if idx_b >= 0 else q0
        dis = (1.0 - frac) * qa + frac * qb
        rows.append({"time": forcing[i]["time"], "dis": dis})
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
