#!/usr/bin/env python3
"""HydroLSTM #211 model adapter; no runtime pickle, network, or output clipping.

See README.md for provenance, reproduction steps, and limitations.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np

MODEL = {"name": "hydrolstm", "version": "0.1.0-5b753b6.m6.1"}
COLUMNS = ["time", "mrro", "dis"]
ASSET_DIR = Path(__file__).resolve().parent / "local_assets"
MEMBER_INDEX = 6
UPSTREAM_REV = "5b753b6690d3ca4669e68e21c149087c33f4ef47"


def load_assets(asset_dir: Path | None = None) -> dict:
    """Fail closed on missing, changed, or malformed locally exported weights."""
    asset_dir = ASSET_DIR if asset_dir is None else asset_dir
    weights_path = asset_dir / "member6_runtime.npz"
    metadata_path = asset_dir / "manifest.json"
    if not weights_path.is_file() or not metadata_path.is_file():
        raise RuntimeError(
            "HydroLSTM runtime assets missing. Build the Docker image to generate "
            "pinned model assets; never commit checkpoint files."
        )
    meta = json.loads(metadata_path.read_text(encoding="utf-8"))
    if meta.get("member_index_zero_based") != MEMBER_INDEX or meta.get("upstream_revision") != UPSTREAM_REV:
        raise ValueError("Wrong checkpoint member or upstream source revision")
    actual = hashlib.sha256(weights_path.read_bytes()).hexdigest()
    if actual != meta.get("runtime_npz_sha256"):
        raise ValueError("Local NumPy checkpoint SHA-256 mismatch")
    with np.load(weights_path, allow_pickle=False) as data:
        expected = {
            "weight_input": (4, 66), "weight_recur": (4,), "bias": (4,),
            "reg_weight": (), "reg_bias": (), "x_mean": (66,), "x_range": (66,),
            "y_mean": (), "y_range": (), "member_index": (),
        }
        if set(data.files) != set(expected):
            raise ValueError(f"Incorrect asset keys: {data.files!r}")
        result = {key: np.asarray(data[key]).copy() for key in expected}
    for key, shape in expected.items():
        if result[key].shape != shape:
            raise ValueError(f"{key} must have shape {shape}, got {result[key].shape}")
        if not np.all(np.isfinite(result[key])):
            raise ValueError(f"{key} contains nonfinite values")
    if int(result["member_index"]) != MEMBER_INDEX:
        raise ValueError("Asset contains wrong member index")
    if np.any(result["x_range"] <= 0) or float(result["y_range"]) <= 0:
        raise ValueError("Training normalization range must be strictly positive")
    for key in ("weight_input", "weight_recur", "bias", "reg_weight", "reg_bias"):
        result[key] = result[key].astype(np.float32, copy=False)
    result["manifest"] = meta
    return result


def _sigmoid_float32(x: np.float32) -> np.float32:
    """Numerically stable scalar sigmoid in the recurrent float32 path."""
    v = float(x)
    if v >= 0:
        ans = 1.0 / (1.0 + math.exp(-v))
    else:
        z = math.exp(v)
        ans = z / (1.0 + z)
    return np.float32(ans)


def predict_runoff(pr: np.ndarray, pet: np.ndarray, p: dict) -> np.ndarray:
    """33-row causal features (PP[0..32], PET[0..32]) and zero-state LSTM.

    For missing history preceding the first supplied forcing row, use raw
    zero precipitation and PET. This cold-start convention MUST be stated
    in any scientific interpretation; the scored probes normally include spinup.
    """
    pr = np.asarray(pr, dtype=np.float64)
    pet = np.asarray(pet, dtype=np.float64)
    if pr.ndim != 1 or pet.ndim != 1 or pr.shape != pet.shape or len(pr) == 0:
        raise ValueError("pr and pet must be equally sized, nonempty vectors")
    if not np.all(np.isfinite(pr)) or not np.all(np.isfinite(pet)):
        raise ValueError("Non-finite forcing is not permitted")
    history_pr = np.pad(pr, (32, 0), constant_values=0.0)
    history_pet = np.pad(pet, (32, 0), constant_values=0.0)
    out = np.empty(len(pr), dtype=np.float64)
    h = np.float32(0.0)
    c = np.float32(0.0)
    w, r, b = p["weight_input"], p["weight_recur"], p["bias"]
    xm, xr = p["x_mean"], p["x_range"]
    rw, rb = np.float32(p["reg_weight"]), np.float32(p["reg_bias"])
    for t in range(len(pr)):
        # Feature order is identical to upstream torch_dataset: PP(t..t-32),
        # then PET(t..t-32), NOT interleaved PP/PET by day.
        j = t + 32 - np.arange(33)
        raw = np.concatenate((history_pr[j], history_pet[j]))
        x = np.asarray((raw - xm) / xr, dtype=np.float32)
        gates = np.asarray((w @ x) + (r * h) + b, dtype=np.float32)
        f, i, o, g = gates
        c = np.float32(
            _sigmoid_float32(f) * c +
            _sigmoid_float32(i) * np.float32(math.tanh(float(g)))
        )
        h = np.float32(_sigmoid_float32(o) * np.float32(math.tanh(float(c))))
        normalized_q = np.float32(np.float32(rw * h) + rb)
        # Upstream first emits float32, then de-normalizes using original
        # training response statistics. Never clip negative predictions.
        out[t] = float(normalized_q) * float(p["y_range"]) + float(p["y_mean"])
    if not np.all(np.isfinite(out)):
        raise ValueError("Non-finite HydroLSTM output")
    return out


def simulate(forcing: list[dict], static: dict, p: dict | None = None) -> list[dict]:
    if not forcing:
        raise ValueError("No forcing rows supplied")
    if "area_km2" not in static:
        raise ValueError("area_km2 required to convert runoff depth to discharge")
    area = float(static["area_km2"])
    if not math.isfinite(area) or area <= 0:
        raise ValueError("area_km2 must be positive and finite")
    pr = np.asarray([float(row["pr"]) for row in forcing], dtype=np.float64)
    pet = np.asarray([float(row["pet"]) for row in forcing], dtype=np.float64)
    p = p if p is not None else load_assets()
    runoff = predict_runoff(pr, pet, p)
    # 1 mm over 1 km² = 1000 m³; convert daily volume to m³/s.
    flow = runoff * area * (1000.0 / 86400.0)
    return [
        {"time": row["time"], "mrro": float(q), "dis": float(f)}
        for row, q, f in zip(forcing, runoff, flow)
    ]


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--request", required=True)
    args = parser.parse_args()
    request_path = Path(args.request).resolve()
    request = json.loads(request_path.read_text(encoding="utf-8"))
    timestep = request.get("timestep")
    if timestep not in ("PT1D", "PT1H", "PT15M", "PT5M", "PT1M"):
        raise ValueError(f"Unsupported HydroLSTM evaluation timestep: {timestep!r}")
    # Non-daily requests only stress the daily network at the supplied step.
    # Preserve the trained recurrence and forcing rates without
    # resampling, parameter scaling, or claims of subdaily validity.
    if set(request["request"]["fluxes"]) != {"mrro", "dis"} or request["request"]["states"]:
        raise ValueError("Requested outputs do not match HydroLSTM manifest")
    io_dir = request_path.parent
    with (io_dir / request["input"]["forcing"]).open(newline="", encoding="utf-8") as f:
        forcing = list(csv.DictReader(f))
    static = json.loads((io_dir / request["input"]["static"]).read_text(encoding="utf-8"))
    if len(forcing) != int(request["n_steps"]):
        raise ValueError("Forcing row count differs from request n_steps")
    p = load_assets()
    rows = simulate(forcing, static, p)
    output_csv = io_dir / request["output"]["table"]
    output_csv.parent.mkdir(parents=True, exist_ok=True)
    with output_csv.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(rows)
    run_path = io_dir / request["output"]["run"]
    run_path.write_text(json.dumps({
        "status": "ok", "model": MODEL, "n_steps": len(rows),
        "notes": {
            "upstream_commit": UPSTREAM_REV,
            "member_index_zero_based": MEMBER_INDEX,
            "runtime_npz_sha256": p["manifest"]["runtime_npz_sha256"],
            "cold_start_history": "zero raw pr/pet before first supplied row",
            "normalization": "training-only 1980-10-01 through 2000-09-30",
            "recurrent_initial_state": "zeros per adapter invocation",
            "prediction_clipping": "none",
            "native_timestep": "PT1D",
            "request_timestep": timestep,
            "evaluation_mode": (
                "native" if timestep == "PT1D"
                else "non_native_resolution_stress_test"
            ),
            "input_resampling": "none",
            "trained_at_request_step": timestep == "PT1D",
            "outputs": "mrro mm/day; dis m3/s = mrro*area_km2*1000/86400",
        }
    }, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
