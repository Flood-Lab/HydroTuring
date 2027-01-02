"""Conserve every cubic metre but bind release fractions to list positions."""

import argparse
import csv
import json
from pathlib import Path

DT = 86_400.0


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--request", required=True, type=Path)
    path = parser.parse_args().request
    request = json.loads(path.read_text())
    root = path.parent
    static = json.loads((root / request["input"]["static"]).read_text())
    reaches = static["routing_network"]["reaches"]
    # The sole fault. A correct adapter would key these fractions by ID.
    fraction = dict(zip(reaches, (0.35, 0.80, 0.62), strict=True))
    storage = dict.fromkeys(reaches, 0.0)

    output = request["output"]
    with (
        (root / request["input"]["forcing"]).open(newline="") as forcing,
        (root / output["table"]).open("w", newline="") as table,
        (root / output["routing"]).open("w", newline="") as routing,
    ):
        times = csv.writer(table)
        times.writerow(["time"])
        writer = csv.writer(routing)
        writer.writerow(["time", "reach_id", "reach_q_in", "q_out", "channel_storage"])
        for row in csv.DictReader(forcing):
            times.writerow([row["time"]])
            # Keep the physical solve order and the junction sum fixed.
            outflow = {}
            for reach in ("A", "B", "C"):
                if reach == "C":
                    inflow = outflow["A"] + outflow["B"]
                else:
                    inflow = float(row[f"q_in_{reach}"])
                available = storage[reach] + inflow * DT
                released = fraction[reach] * available
                storage[reach] = available - released
                outflow[reach] = released / DT
                writer.writerow(
                    [row["time"], reach, inflow, outflow[reach], storage[reach]]
                )
    (root / output["run"]).write_text(json.dumps({"status": "ok"}))


if __name__ == "__main__":
    main()
