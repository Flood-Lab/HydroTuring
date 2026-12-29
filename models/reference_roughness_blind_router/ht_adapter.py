#!/usr/bin/env python3
"""Conservative reach router that ignores static Manning roughness."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "reference_muskingum_cunge"))
import ht_adapter as mc

MODEL = {"name": "reference_roughness_blind_router", "version": "1.0.0"}
FIXED_MANNING_N = 0.029


def transform(q_in, dt_s, width, slope, manning_n, length_m, area_km2):
    del manning_n
    return mc.route_diffusive_reach(
        q_in, dt_s, width, slope, FIXED_MANNING_N, length_m, area_km2
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--request", required=True)
    args = parser.parse_args()
    mc.run_adapter(Path(args.request), MODEL, transform=transform)


if __name__ == "__main__":
    main()
