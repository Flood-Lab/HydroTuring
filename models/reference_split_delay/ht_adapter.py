#!/usr/bin/env python3
"""Conservative hourly router with a deliberately fixed slow-path delay."""

from __future__ import annotations

import argparse
import csv
import json
import math
from collections import deque
from datetime import datetime, timedelta
from pathlib import Path

MODEL = {"name": "reference_split_delay", "version": "1.0.0"}
DELAY_HOURS = 28
DELAY_SECONDS = 3600 * DELAY_HOURS


def _normal_area(q: float, width: float, slope: float, n: float) -> float:
    """Invert Q = A R^(2/3) sqrt(S) / n for a rectangular section, in SI."""
    if q == 0.0:
        return 0.0

    def discharge(area: float) -> float:
        radius = area / (width + 2.0 * area / width)
        return area * radius ** (2.0 / 3.0) * math.sqrt(slope) / n

    lo, hi = 0.0, width  # Start with one metre of water.
    while discharge(hi) < q:
        hi *= 2.0
        if not math.isfinite(hi):
            raise ValueError("could not bracket normal flow area")
    for _ in range(64):
        mid = (lo + hi) / 2.0
        if discharge(mid) < q:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2.0


def simulate(forcing: list[dict], static: dict) -> tuple[list[dict], int]:
    if not forcing:
        raise ValueError("expected hourly river inflow")
    if str(static["cross_section_shape"]).strip().lower() != "rectangular":
        raise ValueError("split delay requires a rectangular reach")
    fields = ("width_m", "slope", "manning_n", "reach_length_m")
    geometry = [float(static[key]) for key in fields]
    if not all(math.isfinite(x) and x > 0 for x in geometry):
        raise ValueError("reach parameters must be positive and finite")
    width, slope, n, length = geometry

    queue = deque()
    previous = None
    rows = []
    saturated = 0
    for row in forcing:
        time = datetime.fromisoformat(row["time"])
        if previous is not None and time - previous != timedelta(hours=1):
            raise ValueError("split delay requires consecutive hourly rows")
        previous = time
        q = float(row["q_in"])
        if not math.isfinite(q) or q < 0:
            raise ValueError("q_in must be nonnegative and finite")

        # T F'(Q) = L / (dQ/dA) wherever the bypass is positive.
        slow = length * _normal_area(q, width, slope, n) / DELAY_SECONDS
        if slow > q:
            # An exceptionally slow reach can send at most its entire inflow.
            slow = q
            saturated += 1
        if not queue:
            # Extend the initial flow into the past for a steady start.
            queue.extend([slow] * DELAY_HOURS)
        rows.append({"time": row["time"], "dis": q - slow + queue.popleft()})
        queue.append(slow)
    return rows, saturated


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--request", type=Path, required=True)
    path = parser.parse_args().request.resolve()
    request = json.loads(path.read_text())
    with (path.parent / request["input"]["forcing"]).open(newline="") as fh:
        forcing = list(csv.DictReader(fh))
    if request["timestep"] != "PT1H" or request["n_steps"] != len(forcing):
        raise ValueError("request must match the hourly forcing record")
    static = json.loads((path.parent / request["input"]["static"]).read_text())
    rows, saturated = simulate(forcing, static)

    output = path.parent / request["output"]["table"]
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["time", "dis"])
        writer.writeheader()
        writer.writerows(rows)
    (path.parent / request["output"]["run"]).write_text(json.dumps({
        "status": "ok",
        "model": MODEL,
        "n_steps": len(rows),
        "routing": {"delay_hours": DELAY_HOURS, "saturated_steps": saturated},
    }))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
