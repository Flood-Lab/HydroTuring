"""Negative control for mass/temperature-causality. Reuse the exact bucket."""

import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from reference_bucket import ht_adapter as bucket

MODEL = {"name": "reference_future_snow", "version": "1.0.0"}


def simulate(forcing, static):
    # The only defect: later winters influence the very first melt event.
    cold_fraction = sum(row["tas"] < 0 for row in forcing) / len(forcing)
    params = dict(static)
    params["degree_day_factor_mm_per_C_day"] *= 1 + cold_fraction
    return bucket.simulate(forcing, params, 1.0)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--request", type=Path, required=True)
    request, root = bucket.read_request(parser.parse_args().request.resolve())
    forcing = bucket.read_forcing(root / request["input"]["forcing"])
    static = json.loads((root / request["input"]["static"]).read_text())
    rows = simulate(forcing, static)
    bucket.write_result(root / request["output"]["table"], rows)
    (root / request["output"]["run"]).write_text(
        json.dumps({"status": "ok", "model": MODEL, "n_steps": len(rows)})
    )


if __name__ == "__main__":
    main()
