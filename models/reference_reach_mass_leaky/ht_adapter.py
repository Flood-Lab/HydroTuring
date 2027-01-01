#!/usr/bin/env python3
"""Mass-leaky reach router that loses 8% of routed discharge."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "reference_muskingum_cunge"))
import ht_adapter as mc

MODEL = {"name": "reference_reach_mass_leaky", "version": "1.0.0"}


def transform(q_in, dt_s, width, slope, manning_n, length_m, area_km2):
    dis_out, ch_mm = mc.route_diffusive_reach(
        q_in, dt_s, width, slope, manning_n, length_m, area_km2
    )
    return 0.92 * dis_out, ch_mm


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--request", required=True)
    args = parser.parse_args()
    mc.run_adapter(Path(args.request), MODEL, transform=transform)


if __name__ == "__main__":
    main()
