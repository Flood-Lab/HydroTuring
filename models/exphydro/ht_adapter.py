#!/usr/bin/env python3
"""HydroTuring adapter for EXP-HYDRO (sopanpatil/exp-hydro @ b4d29bf).

The equations are upstream's `ExphydroModel.waterbalance`, unmodified. Upstream
`simulate()` discards the states, and its `round(t)` forcing lookup lets an RK4
stage read the next day's forcing. So this file runs the same RK4 scheme row by
row, passing the row index as `t` to every stage: a row only ever sees its own
forcing. Fluxes are the RK4-weighted means over the row (the same weights that
update the stores); stores are the values at the end of the row. Streamflow
therefore differs from upstream `simulate()`.

`snm` is all liquid the snow module delivers to the soil: rain plus melt.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np
from exphydro.lumped import ExphydroModel, ExphydroParameters

# Run_exphydro_lumped_singlerun.py values; not tuned on any probe output.
PARAMETERS = {"f": 0.07, "smax": 200, "qmax": 20, "ddf": 2, "mint": -1, "maxt": 1}
TIMESTEP_DAYS = {"PT1D": 1.0, "PT1H": 1.0 / 24.0}
COLUMNS = ["time", "pr", "evspsbl", "mrro", "snm", "mrso", "snw", "canopy"]
WEIGHTS = (1.0, 2.0, 2.0, 1.0)


def simulate(forcing: list[dict], timestep: str) -> list[dict]:
    h = TIMESTEP_DAYS[timestep]  # upstream rates are per day
    pr = np.array([float(r["pr"]) for r in forcing])
    pet = np.array([float(r["pet"]) for r in forcing])
    tas = np.array([float(r["tas"]) for r in forcing])  # degC, per the lexicon
    model = ExphydroModel(pr, pet, tas)
    par = ExphydroParameters()
    par.assignvalues(*PARAMETERS.values())

    state = np.zeros(2)  # [snow, soil], upstream's initial condition
    rows = []
    for i, step in enumerate(forcing):
        slopes, fluxes = [], []
        stage = state
        for k in range(4):
            if k:
                stage = state + (0.5 if k < 3 else 1.0) * h * slopes[-1]
            slopes.append(model.waterbalance(i, stage, par))
            fluxes.append((model.et[i], model.qsim[i], model.melt[i]))
        state = state + h * sum(w * s for w, s in zip(WEIGHTS, slopes)) / 6.0
        et, q, melt = (sum(w * f[j] for w, f in zip(WEIGHTS, fluxes)) / 6.0 for j in range(3))
        rain = model.rainsnowpartition(pr[i], tas[i], PARAMETERS["mint"])[1]
        rows.append({
            "time": step["time"], "pr": float(pr[i]), "evspsbl": float(et),
            "mrro": float(q), "snm": float(rain + melt),
            "mrso": float(state[1]), "snw": float(state[0]), "canopy": 0.0,
        })
    return rows


def main() -> int:
    request_path = Path(sys.argv[-1]).resolve()
    request = json.loads(request_path.read_text())
    io_dir = request_path.parent
    with open(io_dir / request["input"]["forcing"], newline="") as fh:
        forcing = list(csv.DictReader(fh))
    timestep = request.get("timestep", "PT1D")
    if timestep not in TIMESTEP_DAYS:
        raise SystemExit(f"unsupported timestep {timestep!r}")
    rows = simulate(forcing, timestep)
    out = io_dir / request["output"]["table"]
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(rows)
    (io_dir / request["output"]["run"]).write_text(json.dumps({
        "status": "ok",
        "model": {"name": "exphydro", "version": "b4d29bf",
                  "source": "sopanpatil/exp-hydro@b4d29bf557f6e2a1866da7b7b324806803486ef3"},
        "n_steps": len(rows),
        "zero_stores": {"canopy": "EXP-HYDRO has no canopy interception store"},
        "not_reported": {
            "dis": "lumped depth-based model; no discharge in m3/s is produced",
            "gw": "no separate groundwater store; baseflow drains the soil bucket",
            "channel": "no channel routing or channel storage",
        },
        "notes": {"parameters": PARAMETERS},
    }, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
