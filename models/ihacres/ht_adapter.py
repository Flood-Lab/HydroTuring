#!/usr/bin/env python3
"""HydroTuring adapter for MARRMoT's IHACRES (m_05_ihacres_7p_1s), standard library only.

The model is MARRMoT v2.1.2's own MATLAB run under Octave by ihacres_run.m, unmodified.
This file is the units layer and the record of what was fixed before evaluation.

Every process in the model is a rate in mm/d against delta_t in days, so the step is
handed over as delta_t and nothing is rescaled. MARRMoT reports fluxes in mm per step;
they are turned back into mm/day here.

Two quantities need translating, and neither changes what the model computes:

* IHACRES's one store, S1, is a catchment moisture deficit (StoreSigns = -1): 0 when the
  soil is full, growing as it dries, with no upper bound. The contract asks for absolute
  storage, so mrso is soil_capacity_mm - S1. A deficit larger than the soil the case
  declares therefore shows up as a negative mrso, which is the question state_bounds asks.
* Effective rainfall leaves the store as u and reaches the outlet as Qt only after two
  unit hydrographs and a pure delay. The water on its way, which MARRMoT keeps in its
  still-to-flow vectors, is reported as channel. The vectors are rebuilt here step by
  step from MARRMoT's own per-step fluxes and unit hydrographs, exactly as its
  update_uh does, and checked against the totals ihacres_run.m prints from the model
  after the last step. At a daily step this equals cumulative u minus cumulative Qt.
  At a finer step it does not: MARRMoT stores each step's fluxes as depths
  (MARRMoT_model.m, fluxes = f * delta_t), step() adds those depths to the vectors,
  and route() reads the head of a vector back as a rate, so delayed flow is scaled by
  delta_t a second time and the rest disappears. Reporting the vectors as they are
  lets the budget show that, instead of booking the lost water as stored.

No calibration exists for the synthetic catchment. The parameters are the midpoints of
the ranges m_05_ihacres_7p_1s.m declares, which is what MARRMoT_model.calibrate and
workflow_example_4.m start from (par_ini = mean(parRanges,2)), except that the wilting
point and the flow threshold, the two deficits in mm, are set to the case's soil
capacity when static.json provides it, as simhyd does with its capacities. The deficit
starts at zero (a full soil), as the initial stores do in workflow_example_3.m and
workflow_example_4.m. README.md has the sensitivity.
"""

from __future__ import annotations

import argparse
import array
import csv
import json
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

MODEL = {"name": "ihacres", "version": "2.1.2-ht.1"}
COLUMNS = ["time", "pr", "evspsbl", "mrro", "mrso", "snw", "canopy", "gw", "channel"]
STEP_DAYS = {
    "PT1D": 1.0,
    "PT1H": 1.0 / 24.0,
    "PT15M": 1.0 / 96.0,
    "PT5M": 1.0 / 288.0,
    "PT1M": 1.0 / 1440.0,
}
RUNNER = os.environ.get("IHACRES_RUNNER", "/model/ihacres_run.m")

# The order ihacres_run.m writes them in.
OUTPUTS = [
    "Ea", "Q", "u", "uq", "us", "xq", "xs", "Qt",
    "S1", "resnorm", "solver", "iter",
]

# obj.parRanges in m_05_ihacres_7p_1s.m at v2.1.2, in theta's order.
PARAMETER_RANGES = {
    "lp": (1.0, 2000.0),     # wilting point, mm of deficit
    "d": (1.0, 2000.0),      # threshold for flow generation, mm of deficit
    "p": (0.0, 10.0),        # flow response non-linearity, -
    "alpha": (0.0, 1.0),     # fast/slow flow division, -
    "tau_q": (1.0, 700.0),   # fast flow routing delay, d
    "tau_s": (1.0, 700.0),   # slow flow routing delay, d
    "tau_d": (0.0, 119.0),   # pure delay of total flow, d
}
INITIAL_STORES = {"S1": 0.0}


def parameters(static: dict) -> dict:
    """The parameter vector, and where each value came from."""
    theta = {}
    for name, (low, high) in PARAMETER_RANGES.items():
        theta[name] = {"value": 0.5 * (low + high), "source": "midpoint of MARRMoT parRanges"}
    if static.get("soil_capacity_mm") is not None:
        for name in ("lp", "d"):
            theta[name] = {
                "value": float(static["soil_capacity_mm"]),
                "source": "static.json soil_capacity_mm",
            }
    return theta


def soil_capacity(static: dict, theta: dict) -> tuple[float, str]:
    """The capacity the deficit is measured against, and where it came from."""
    if static.get("soil_capacity_mm") is not None:
        return float(static["soil_capacity_mm"]), "static.json soil_capacity_mm"
    return theta["d"]["value"], "the flow threshold d (no soil_capacity_mm in static.json)"


def run_ihacres(forcing, dt_days, theta, seed):
    """Rows of OUTPUTS, and what the model printed."""
    climate = array.array("d")
    for row in forcing:
        climate.append(float(row["pr"]))
        climate.append(float(row["pet"]))
        # Carried by MARRMoT's climate structure, read by none of this model's equations.
        climate.append(float(row.get("tas", 0.0) or 0.0))
    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        with open(tmp_path / "in.bin", "wb") as fh:
            climate.tofile(fh)
        argv = [
            "octave-cli", "--norc", "--no-history", "--no-window-system", RUNNER,
            str(tmp_path / "in.bin"), str(tmp_path / "out.bin"), repr(dt_days), str(int(seed)),
            ",".join(repr(theta[name]["value"]) for name in PARAMETER_RANGES),
            ",".join(repr(value) for value in INITIAL_STORES.values()),
        ]
        done = subprocess.run(argv, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        if done.returncode != 0:
            raise SystemExit(
                f"octave exited {done.returncode}: {done.stderr[-2000:]} {done.stdout[-500:]}"
            )
        values = array.array("d")
        size = os.path.getsize(tmp_path / "out.bin")
        with open(tmp_path / "out.bin", "rb") as fh:
            values.fromfile(fh, size // values.itemsize)
    width = len(OUTPUTS)
    rows = [values[i:i + width].tolist() for i in range(0, len(values), width)]
    if len(rows) != len(forcing):
        raise SystemExit(f"ihacres_run wrote {len(rows)} rows for {len(forcing)} forcing rows")
    return rows, done.stdout


def uh_5_half(d_base, dt):
    """MARRMoT's uh_5_half: exp(-x) on [0, 7] spread over d_base days of steps."""
    delay = d_base / dt
    if delay == 0:
        delay = 1
    n = math.ceil(delay)
    step = 7.0 / delay
    limits = [k * step for k in range(int(math.floor(7.0 / step + 1e-9)) + 1)] + [7.0]
    uh = [math.exp(-limits[t]) - math.exp(-limits[t + 1]) for t in range(n)]
    uh[-1] += 1.0 - sum(uh)
    return uh


def uh_8_delay(t_delay, dt):
    """MARRMoT's uh_8_delay, including its use of t_delay in days for the two ordinates."""
    start = int(math.floor(t_delay / dt))
    uh = [0.0] * (start + 2)
    uh[start] = 1.0 - t_delay + math.floor(t_delay)
    uh[start + 1] = t_delay - math.floor(t_delay)
    return uh


def channel_storage(rows, theta, dt_days):
    """Depth held in MARRMoT's three still-to-flow vectors after each step, in mm.

    Mirrors update_uh: add the step's flux (a depth, as MARRMoT stores it) times the
    hydrograph, then shift the vector by one step, dropping its head.
    """
    index = {name: i for i, name in enumerate(OUTPUTS)}
    hydrographs = [
        uh_5_half(theta["tau_q"]["value"], dt_days),
        uh_5_half(theta["tau_s"]["value"], dt_days),
        uh_8_delay(theta["tau_d"]["value"], dt_days),
    ]
    vectors = [[0.0] * len(h) for h in hydrographs]
    storage = []
    for row in rows:
        inflows = (row[index["uq"]], row[index["us"]], row[index["xq"]] + row[index["xs"]])
        for vec, uh, inflow in zip(vectors, hydrographs, inflows):
            for k in range(len(vec)):
                vec[k] += uh[k] * inflow
            vec.pop(0)
            vec.append(0.0)
        storage.append(sum(sum(v) for v in vectors))
    return storage, [sum(v) for v in vectors]


def water_budget(rows, forcing, dt_days, capacity, channel, uh_content, stdout):
    """What the reported columns do with the water, and what MARRMoT says it did."""
    index = {name: i for i, name in enumerate(OUTPUTS)}
    rain = sum(float(r["pr"]) * dt_days for r in forcing)
    et = sum(r[index["Ea"]] for r in rows)
    q = sum(r[index["Q"]] for r in rows)
    soil_change = -(rows[-1][index["S1"]] - INITIAL_STORES["S1"])
    marrmot = [
        line.split()[1] for line in stdout.splitlines() if line.startswith("MARRMOT_WATER_BALANCE_MM")
    ]
    marrmot_uh = [
        [float(v) for v in line.split()[1:]]
        for line in stdout.splitlines() if line.startswith("MARRMOT_UH_CONTENT")
    ]
    marrmot_uh = marrmot_uh[0] if marrmot_uh else None
    if marrmot_uh is not None and any(
        abs(a - b) > 1e-6 * max(1.0, abs(b)) for a, b in zip(uh_content, marrmot_uh)
    ):
        raise SystemExit(
            f"channel reconstruction {uh_content} disagrees with MARRMoT's vectors {marrmot_uh}"
        )
    solver = [r[index["solver"]] for r in rows]
    deficits = [r[index["S1"]] for r in rows]
    return {
        "reported_columns": {
            "precipitation_mm": rain,
            "evspsbl_mm": et,
            "mrro_mm": q,
            "mrso_change_mm": soil_change,
            "channel_change_mm": channel[-1],
            "residual_mm": rain - et - q - soil_change - channel[-1],
        },
        # check_waterbalance sums the rain rates without delta_t and its fluxes with it,
        # so the number is a balance in mm only at a daily step.
        "marrmot_water_balance_mm": float(marrmot[0]) if marrmot and dt_days == 1.0 else None,
        "solver_steps": {
            "newton_raphson": sum(1 for s in solver if s == 1),
            "fsolve": sum(1 for s in solver if s == 2),
            "lsqnonlin": sum(1 for s in solver if s == 3),
            "worst_resnorm": max(r[index["resnorm"]] for r in rows),
        },
        "deficit_mm": {"smallest": min(deficits), "largest": max(deficits), "capacity": capacity},
        "largest_channel_mm": max(channel),
        "channel_check": {
            "reconstructed_final_mm": uh_content,
            "marrmot_final_mm": marrmot_uh,
        },
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--request", required=True)
    args = parser.parse_args()

    request_path = Path(args.request).resolve()
    io_dir = request_path.parent
    request = json.loads(request_path.read_text())
    with open(io_dir / request["input"]["forcing"], newline="") as fh:
        forcing = list(csv.DictReader(fh))
    static = json.loads((io_dir / request["input"]["static"]).read_text())

    timestep = request.get("timestep", "PT1D")
    if timestep not in STEP_DAYS:
        raise SystemExit(f"unsupported timestep {timestep!r}")
    dt_days = STEP_DAYS[timestep]

    theta = parameters(static)
    capacity, capacity_source = soil_capacity(static, theta)
    rows, stdout = run_ihacres(forcing, dt_days, theta, request.get("seed", 0))
    channel, uh_content = channel_storage(rows, theta, dt_days)

    index = {name: i for i, name in enumerate(OUTPUTS)}
    table = io_dir / request["output"]["table"]
    table.parent.mkdir(parents=True, exist_ok=True)
    with open(table, "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(COLUMNS)
        for source, row, routed in zip(forcing, rows, channel):
            writer.writerow([
                source["time"],
                source["pr"],
                f"{row[index['Ea']] / dt_days:.15g}",
                f"{row[index['Q']] / dt_days:.15g}",
                f"{capacity - row[index['S1']]:.15g}",
                0.0,
                0.0,
                0.0,
                f"{routed:.15g}",
            ])

    (io_dir / request["output"]["run"]).write_text(json.dumps({
        "status": "ok",
        "model": MODEL,
        "n_steps": len(forcing),
        "delta_t_days": dt_days,
        "theta": theta,
        "initial_stores_mm": INITIAL_STORES,
        "soil_capacity_mm": {"value": capacity, "source": capacity_source},
        "mapping": {
            "mrro": "Q (native Qt, the routed and delayed flow)",
            "evspsbl": "Ea",
            "mrso": "soil_capacity_mm - S1 (S1 is a moisture deficit)",
            "channel": "content of MARRMoT's three still-to-flow vectors, rebuilt from its per-step fluxes and checked against the model's final vectors",
        },
        "zero_stores": {
            "snw": "the model has no snow store; all precipitation enters as rain",
            "canopy": "the model has no interception store",
            "gw": "the model has no groundwater store; slow flow is a unit hydrograph",
        },
        "not_reported": {
            "dis": "the model produces a depth of runoff, not a routed discharge",
        },
        "water_budget": water_budget(rows, forcing, dt_days, capacity, channel, uh_content, stdout),
    }, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
