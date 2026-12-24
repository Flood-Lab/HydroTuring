#!/usr/bin/env python3
"""Reproducible BUILD-TIME HydroLSTM member-6 runtime export.

Inputs are pinned upstream Git blobs, not generated model files committed to
HydroTuring. Never load pickle from an unverified provenance. The pickle still
has arbitrary-code-execution semantics: use a dedicated disposable build stage.

Modes:
  --fetch: download exact files from the pinned upstream revision, then export.
  --source-dir DIR: use locally available pinned files; all are hash-verified.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import pickle
import sys
import urllib.request
from pathlib import Path

import numpy as np

REV = "5b753b6690d3ca4669e68e21c149087c33f4ef47"
MEMBER = 6
BASE = f"https://raw.githubusercontent.com/ldelafue/Hydro-LSTM/{REV}/"
ASSETS = {
    "Codes/Hydro_LSTM.py": "13cd8491fafc5c515ac661feba4b71f57f0a1c66",
    "Results/hydro/11473900_C1_L32_hydro_models.pkl": "be2be9550e7dd8c78066957585ba486f50930b0e",
    "Results/hydro/11473900_C1_L32_hydro_summary.csv": "9495056ef93f9dd295b67cffa24fe24e482e93be",
    "data/basin_mean_forcing/maurer_extended/18/11473900_lump_maurer_forcing_leap.txt": "b0f401c1b1808c2bf80cc0c851d86fd3e5ca7802",
    "data/usgs_streamflow/18/11473900_streamflow_qc.txt": "c25b4c6cfb7a6c357277498b28cfb12a79cf479f",
    "data/camels_attributes_v2.0/camels_topo.txt": "037daa38c4c6d8f6e13fc654d1bb18644da7c093",
    "LICENSE": "8a5e1ee3f11392e62b7a19b8ab0eae10a2845424",
}


def blob_oid(raw: bytes) -> str:
    return hashlib.sha1(f"blob {len(raw)}\0".encode() + raw).hexdigest()


def retrieve(source: Path, *, fetch: bool) -> None:
    for path, oid in ASSETS.items():
        target = source / path
        if not target.is_file():
            if not fetch:
                raise FileNotFoundError(f"Pinned upstream asset absent: {target}")
            target.parent.mkdir(parents=True, exist_ok=True)
            with urllib.request.urlopen(BASE + path, timeout=180) as response:
                data = response.read()
            if blob_oid(data) != oid:
                raise RuntimeError(f"Upstream asset integrity failure: {path}")
            target.write_bytes(data)
        actual = blob_oid(target.read_bytes())
        if actual != oid:
            raise ValueError(f"Git blob SHA-1 mismatch: {path}: {actual} != {oid}")
    print(f"Verified {len(ASSETS)} pinned upstream Git blobs at {REV}")


def _normalization(source: Path) -> tuple[np.ndarray, np.ndarray, float, float, dict]:
    """Match original audited training-period normalization, with no test data."""
    import pandas as pd

    forcing_file = source / "data/basin_mean_forcing/maurer_extended/18/11473900_lump_maurer_forcing_leap.txt"
    obs_file = source / "data/usgs_streamflow/18/11473900_streamflow_qc.txt"
    topo_file = source / "data/camels_attributes_v2.0/camels_topo.txt"

    area_m2 = int(forcing_file.read_text(encoding="utf-8").splitlines()[2])
    forcing = pd.read_csv(forcing_file, sep=r"\s+", skiprows=3)
    dates = pd.to_datetime(dict(year=forcing["Year"], month=forcing["Mnth"], day=forcing["Day"]))
    forcing.index = pd.DatetimeIndex(dates)
    pp = forcing["prcp(mm/day)"].to_numpy(dtype=np.float64)

    topo = pd.read_csv(topo_file, sep=";")
    latitude = float(topo.loc[topo.gauge_id == 11473900, "gauge_lat"].iloc[0]) * np.pi / 180
    doy = forcing.index.day_of_year.to_numpy(dtype=np.float64)
    gamma = 0.4093 * np.sin(2 * np.pi * doy / 365 - 1.405)
    hs = np.arccos(-np.tan(latitude) * np.tan(gamma))
    tmax = forcing["tmax(C)"].to_numpy(dtype=np.float64)
    tmin = forcing["tmin(C)"].to_numpy(dtype=np.float64)
    pet = (3.7595 * 10 * (hs * np.sin(latitude) * np.sin(gamma)
           + np.cos(latitude) * np.cos(gamma) * np.sin(hs))
           * (0.408 * 0.0023 * np.sqrt(tmax - tmin) * ((tmax + tmin) / 2 + 17.8)))

    obs = pd.read_csv(obs_file, sep=r"\s+", header=None,
                      names=["basin", "year", "month", "day", "q_cfs", "flag"])
    obs.index = pd.to_datetime(dict(year=obs.year, month=obs.month, day=obs.day))
    q = obs["q_cfs"].reindex(forcing.index).to_numpy(dtype=np.float64)
    q_mm_day = q * (28316846.592 * 86400) / (area_m2 * 1e6)
    index = pd.Series(np.arange(len(forcing.index)), index=forcing.index)
    start = int(index.loc[pd.Timestamp("1980-10-01")])
    end = int(index.loc[pd.Timestamp("2000-09-30")])

    # Fail closed on invalid training observations. Finite negative
    # sentinels and missing-data flags must not enter normalization.
    # Do not drop, clip, or impute records: preserve upstream statistics
    # for valid data and restrict validation to the training period.
    training_dates = forcing.index[start:end+1]
    training_obs = obs.reindex(training_dates)
    negative_q = training_obs["q_cfs"].lt(0).fillna(False)
    missing_flag = training_obs["flag"].eq("M").fillna(False)
    invalid = negative_q | missing_flag

    if invalid.any():
        first_date = training_obs.index[invalid][0]
        raise ValueError(
            "Invalid training streamflow: "
            f"{int(invalid.sum())} invalid record(s); "
            f"negative discharge={int(negative_q.sum())}, "
            f"missing flag M={int(missing_flag.sum())}; "
            f"first invalid date={first_date.date()}"
        )

    raw_x = np.column_stack([pp[start-k:end-k+1] for k in range(33)]
                            + [pet[start-k:end-k+1] for k in range(33)])
    x_mean = raw_x.mean(axis=0)
    x_range = raw_x.max(axis=0) - raw_x.min(axis=0)
    y_train = q_mm_day[start:end+1]
    if not all(np.isfinite(v).all() for v in (raw_x, x_mean, x_range, y_train)):
        raise ValueError("Training normalization contains non-finite values")
    if (x_range <= 0).any():
        raise ValueError("Training feature range must be positive")
    y_mean, y_range = float(y_train.mean()), float(y_train.max() - y_train.min())
    if y_range <= 0:
        raise ValueError("Training response range must be positive")
    return x_mean, x_range, y_mean, y_range, {
        "training_start": "1980-10-01", "training_end": "2000-09-30",
        "training_days": len(y_train),
    }


def export(source: Path, output: Path) -> None:
    import torch  # build-time dependency only; never included in runtime image
    sys.path.insert(0, str((source / "Codes").resolve()))
    import Hydro_LSTM  # noqa: F401; provides class definitions for the pinned pickle

    with (source / "Results/hydro/11473900_C1_L32_hydro_models.pkl").open("rb") as fh:
        # WARNING: pickle is unsafe with untrusted inputs, even after a hash check.
        # Input is pinned to a known published Git object; run in disposable build stage.
        models = pickle.load(fh)
    if len(models) != 20:
        raise ValueError(f"Expected 20 checkpoints, got {len(models)}")
    member = models[MEMBER]
    if member.state_size != 1:
        raise ValueError("Expected exactly one HydroLSTM cell")
    state = member.state_dict()
    def weight(name: str, shape: tuple[int, ...]) -> np.ndarray:
        raw = state[name].detach().cpu().float().numpy()
        if raw.size != int(np.prod(shape)):
            raise ValueError(f"Wrong parameter size: {name}: {raw.shape}")
        return np.asarray(raw, dtype=np.float32).reshape(shape)

    x_mean, x_range, y_mean, y_range, meta = _normalization(source)
    output.mkdir(parents=True, exist_ok=True)
    notice = (source / "LICENSE").read_bytes()
    if blob_oid(notice) != ASSETS["LICENSE"]:
        raise ValueError("Upstream LICENSE mismatch")
    (output / "LICENSE").write_bytes(notice)
    runtime = output / "member6_runtime.npz"
    np.savez_compressed(runtime,
        weight_input=weight("hydro_lstm.weight_input", (4, 66)),
        weight_recur=weight("hydro_lstm.weight_recur", (4,)),
        bias=weight("hydro_lstm.bias", (4,)),
        reg_weight=weight("regression.weight", ()),
        reg_bias=weight("regression.bias", ()),
        x_mean=x_mean, x_range=x_range,
        y_mean=np.asarray(y_mean, dtype=np.float64),
        y_range=np.asarray(y_range, dtype=np.float64),
        member_index=np.asarray(MEMBER, dtype=np.int64),
    )
    sha = hashlib.sha256(runtime.read_bytes()).hexdigest()
    manifest = {
        "purpose": "HydroTuring member-6 inference",
        "source_license_git_blob_sha1": ASSETS["LICENSE"],
        "adapter_version": "0.1.0-5b753b6.m6.1",
        "upstream_revision": REV,
        "member_index_zero_based": MEMBER,
        "source_checkpoint_git_blob_sha1": ASSETS["Results/hydro/11473900_C1_L32_hydro_models.pkl"],
        "runtime_npz_sha256": sha,
        **meta,
        "feature_order": "pr(t..t-32), pet(t..t-32)",
        "normalization": "fixed training period; no test-set statistics",
        "state_reset": "zero at each request",
        "output_clipping": False,
    }
    (output / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"Exported zero-based model member {MEMBER}; NPZ SHA256: {sha}")


def main() -> None:
    p = argparse.ArgumentParser()
    group = p.add_mutually_exclusive_group(required=True)
    group.add_argument("--fetch", action="store_true")
    group.add_argument("--source-dir", type=Path)
    p.add_argument("--out-dir", type=Path, required=True)
    p.add_argument("--download-dir", type=Path, default=Path("/tmp/hydrolstm_upstream"))
    args = p.parse_args()
    source = args.download_dir if args.fetch else args.source_dir
    retrieve(source, fetch=args.fetch)
    export(source, args.out_dir)


if __name__ == "__main__":
    main()
