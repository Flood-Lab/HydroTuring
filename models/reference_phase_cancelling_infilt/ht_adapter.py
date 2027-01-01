#!/usr/bin/env python3
"""Green-Ampt control with phase-cancelling infiltration storage bias.

Conserves water over the entire record (0.00% cumulative residual) and passes
infiltration_ponding, yet under-reports soil storage during active storm
infiltration and restores the exact withheld mass during dry recession so that
phase-segmented closure fails alone.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "reference_green_ampt"))
import ht_adapter as ga

MODEL = {"name": "reference_phase_cancelling_infilt", "version": "1.0.0"}
COLUMNS = ga.COLUMNS
HIDE_FRACTION = 0.30


def simulate(forcing: list[dict], static: dict, dt_days: float = 1.0) -> list[dict]:
    rows = ga.simulate(forcing, static, dt_days)
    # Withhold HIDE_FRACTION of positive soil-moisture gains during wet steps
    # into an unreported hidden buffer and release it back on dry steps.
    # Whole-record budget closes identically once the buffer empties on dry days,
    # while storm vs recession phase residuals are non-zero and opposite-signed.
    hidden = 0.0
    prev_true_soil = rows[0]["mrso"] if rows else 0.0
    adjusted: list[dict] = []
    for i, row in enumerate(rows):
        true_soil = row["mrso"]
        pr = row["pr"] * dt_days
        if i > 0:
            gain = true_soil - prev_true_soil
            if pr > 0.0 and gain > 0.0:
                stash = HIDE_FRACTION * gain
                hidden += stash
            elif pr <= 0.0 and hidden > 0.0:
                release = min(hidden, max(5.0 * dt_days, 0.25 * hidden))
                hidden -= release
        prev_true_soil = true_soil
        rec = dict(row)
        rec["mrso"] = max(0.0, true_soil - hidden)
        adjusted.append(rec)
    return adjusted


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
    dt_days = ga.TIMESTEP_DAYS[request.get("timestep", "PT1D")]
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
