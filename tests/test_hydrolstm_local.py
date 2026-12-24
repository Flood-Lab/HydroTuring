"""Local synthetic adapter checks. No pretrained weights or network needed."""
from __future__ import annotations

import csv
import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest

ADAPTER = Path(__file__).resolve().parents[1] / "models/hydrolstm/ht_adapter.py"
spec = importlib.util.spec_from_file_location("hydrolstm_local_adapter", ADAPTER)
assert spec and spec.loader
adapter = importlib.util.module_from_spec(spec)
spec.loader.exec_module(adapter)


def write_fake_assets(tmp_path: Path, *, member=6, negative=False) -> Path:
    asset_dir = tmp_path / "local_assets"
    asset_dir.mkdir()
    # Controlled gate design, not a realistic trained model.
    # LSTM input gate senses current rainfall; forget/input/output are biases.
    weights = np.zeros((4, 66), dtype=np.float32)
    weights[3, 0] = 0.1
    wfile = asset_dir / "member6_runtime.npz"
    np.savez_compressed(
        wfile,
        weight_input=weights,
        weight_recur=np.zeros(4, dtype=np.float32),
        bias=np.array([0, 4, 4, 0], dtype=np.float32),
        reg_weight=np.asarray(2., dtype=np.float32),
        reg_bias=np.asarray(-3. if negative else 0., dtype=np.float32),
        x_mean=np.zeros(66, dtype=np.float64),
        x_range=np.ones(66, dtype=np.float64),
        y_mean=np.asarray(0., dtype=np.float64),
        y_range=np.asarray(1., dtype=np.float64),
        member_index=np.asarray(member, dtype=np.int64),
    )
    (asset_dir / "manifest.json").write_text(json.dumps({
        "member_index_zero_based": 6,
        "upstream_revision": adapter.UPSTREAM_REV,
        "runtime_npz_sha256": hashlib.sha256(wfile.read_bytes()).hexdigest(),
    }))
    return asset_dir


def make_forcing(n=95, pulse_at=None):
    out = []
    for t in range(n):
        pr = 0.0 if pulse_at != t else 40.0
        out.append({"time": f"2001-01-{(t%28)+1:02d}", "pr": pr, "tas": 15, "pet": 2.})
    return out


def test_asset_shapes_and_identity(tmp_path):
    p = adapter.load_assets(write_fake_assets(tmp_path))
    assert p["weight_input"].shape == (4, 66)
    assert p["member_index"].item() == 6


def test_wrong_member_is_rejected(tmp_path):
    with pytest.raises(ValueError, match="member index"):
        adapter.load_assets(write_fake_assets(tmp_path, member=17))


def test_missing_assets_are_rejected(tmp_path):
    with pytest.raises(RuntimeError, match="missing"):
        adapter.load_assets(tmp_path)


def test_artifact_mutation_is_detected(tmp_path):
    asset_dir = write_fake_assets(tmp_path)
    with (asset_dir / "member6_runtime.npz").open("ab") as f:
        f.write(b"corruption")
    with pytest.raises(ValueError, match="SHA-256"):
        adapter.load_assets(asset_dir)


def test_same_case_reproducible(tmp_path):
    p = adapter.load_assets(write_fake_assets(tmp_path))
    forcing = make_forcing(pulse_at=40)
    a = adapter.simulate(forcing, {"area_km2": 250.}, p)
    b = adapter.simulate(forcing, {"area_km2": 250.}, p)
    assert a == b
    assert len(a) == len(forcing)


def test_state_is_reset_between_requests(tmp_path):
    p = adapter.load_assets(write_fake_assets(tmp_path))
    pulse = make_forcing(pulse_at=10)
    control = make_forcing()
    before = adapter.simulate(control, {"area_km2": 250.}, p)
    adapter.simulate(pulse, {"area_km2": 250.}, p)
    after = adapter.simulate(control, {"area_km2": 250.}, p)
    assert before == after


def test_pulse_cannot_change_past_outputs(tmp_path):
    p = adapter.load_assets(write_fake_assets(tmp_path))
    x = adapter.simulate(make_forcing(), {"area_km2": 250.}, p)
    y = adapter.simulate(make_forcing(pulse_at=50), {"area_km2": 250.}, p)
    assert [r["mrro"] for r in x[:50]] == [r["mrro"] for r in y[:50]]
    assert any(a["mrro"] != b["mrro"] for a,b in zip(x[50:],y[50:]))


def test_no_output_clipping(tmp_path):
    p = adapter.load_assets(write_fake_assets(tmp_path, negative=True))
    rows = adapter.simulate(make_forcing(), {"area_km2": 250.}, p)
    assert all(row["mrro"] < 0 for row in rows)


def test_discharge_unit_conversion(tmp_path):
    p = adapter.load_assets(write_fake_assets(tmp_path))
    rows = adapter.simulate(make_forcing(pulse_at=2), {"area_km2": 250.}, p)
    for row in rows:
        assert row["dis"] == pytest.approx(row["mrro"] * 250*1000/86400)


def test_area_is_required(tmp_path):
    p = adapter.load_assets(write_fake_assets(tmp_path))
    with pytest.raises(ValueError, match="area_km2 required"):
        adapter.simulate(make_forcing(), {}, p)


@pytest.mark.parametrize("timestep", ["PT1D", "PT1H", "PT15M", "PT5M", "PT1M", "PT0H"])
def test_io_request_writes_correct_schema(tmp_path, monkeypatch, timestep):
    assets = write_fake_assets(tmp_path)
    monkeypatch.setattr(adapter, "ASSET_DIR", assets)
    io_dir = tmp_path / "io"
    (io_dir / "input").mkdir(parents=True)
    (io_dir / "output").mkdir()
    from datetime import datetime, timedelta
    forcing = make_forcing(n=50, pulse_at=33)
    start = datetime(2001, 1, 1)
    minutes = {"PT1D": 1440, "PT1H": 60, "PT15M": 15, "PT5M": 5, "PT1M": 1, "PT0H": 0}
    step = timedelta(minutes=minutes[timestep])
    for i, row in enumerate(forcing):
        row["time"] = (start + i * step).isoformat()
    with (io_dir / "input/forcing.csv").open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["time", "pr", "tas", "pet"])
        writer.writeheader()
        writer.writerows(forcing)
    (io_dir / "input/static.json").write_text('{"area_km2": 250.0}')
    request = {
        "timestep": timestep, "n_steps": len(forcing),
        "request": {"fluxes": ["mrro", "dis"], "states": []},
        "input": {"forcing": "input/forcing.csv", "static": "input/static.json"},
        "output": {"table": "output/result.csv", "run": "output/run.json"},
    }
    (io_dir / "request.json").write_text(json.dumps(request))
    monkeypatch.setattr("sys.argv", ["ht_adapter.py", "--request", str(io_dir / "request.json")])
    if timestep == "PT0H":
        with pytest.raises(ValueError, match="Unsupported HydroLSTM evaluation timestep"):
            adapter.main()
        assert not (io_dir / "output/result.csv").exists()
        return
    assert adapter.main() == 0
    with (io_dir / "output/result.csv").open(newline="") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 50 and set(rows[0]) == {"time", "mrro", "dis"}
    assert [row["time"] for row in rows] == [row["time"] for row in forcing]
    report = json.loads((io_dir / "output/run.json").read_text())
    assert report["status"] == "ok" and report["n_steps"] == 50
    assert report["notes"]["member_index_zero_based"] == 6
    assert report["notes"]["native_timestep"] == "PT1D"
    assert report["notes"]["request_timestep"] == timestep
    assert report["notes"]["input_resampling"] == "none"
    expected_mode = (
        "native" if timestep == "PT1D"
        else "non_native_resolution_stress_test"
    )
    assert report["notes"]["evaluation_mode"] == expected_mode
    assert report["notes"]["trained_at_request_step"] == (timestep == "PT1D")
    expected = adapter.simulate(forcing, {"area_km2": 250.0}, adapter.load_assets(assets))
    for key in ("mrro", "dis"):
        np.testing.assert_array_equal(
            [float(r[key]) for r in rows], [r[key] for r in expected]
        )


def test_manifest_has_only_genuine_outputs():
    import yaml
    manifest = yaml.safe_load((ADAPTER.parent / "model.yaml").read_text())
    assert manifest["emits"] == {"fluxes": ["mrro", "dis"], "states": []}
    assert manifest["needs_forcing"] == ["pr", "pet"]
    assert manifest["needs_static"] == ["area_km2"]
    assert manifest["runner"] == "docker"
