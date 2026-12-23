"""Independent numerical regression for the HydroLSTM adapter.

Expected outputs were generated using torch.nn.LSTMCell
with deterministic synthetic parameters.

Routine testing requires neither PyTorch nor pretrained weights.
"""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
ADAPTER = ROOT / "models/hydrolstm/ht_adapter.py"
FIXTURE = ROOT / "tests/fixtures/hydrolstm/golden_reference.json"

ATOL = 1e-5
RTOL = 0.0

spec = importlib.util.spec_from_file_location(
    "hydrolstm_numerical_adapter", ADAPTER
)
assert spec is not None and spec.loader is not None
adapter = importlib.util.module_from_spec(spec)
spec.loader.exec_module(adapter)


def load_reference():
    data = json.loads(FIXTURE.read_text(encoding="utf-8"))

    float32_keys = {
        "weight_input",
        "weight_recur",
        "bias",
        "reg_weight",
        "reg_bias",
    }

    parameters = {
        key: np.asarray(
            value,
            dtype=np.float32 if key in float32_keys else np.float64,
        )
        for key, value in data["parameters"].items()
    }

    return (
        data,
        parameters,
        np.asarray(data["pr"], dtype=np.float64),
        np.asarray(data["pet"], dtype=np.float64),
        np.asarray(data["expected_mrro"], dtype=np.float64),
    )


def test_independent_reference_fixture():
    data, p, pr, pet, expected = load_reference()
    provenance = data["provenance"]

    assert provenance["reference_engine"] == "torch.nn.LSTMCell"
    assert provenance["synthetic_parameters"] is True
    assert provenance["production_adapter_imported"] is False

    assert pr.shape == pet.shape == expected.shape == (80,)
    assert p["weight_input"].shape == (4, 66)
    assert p["weight_recur"].shape == (4,)
    assert p["bias"].shape == (4,)
    assert p["x_mean"].shape == p["x_range"].shape == (66,)

    assert np.all(np.isfinite(expected))
    assert np.all(p["x_range"] > 0)
    assert float(p["y_range"]) > 0
    assert np.ptp(expected) > 0


def test_runoff_matches_independent_pytorch_reference():
    _, p, pr, pet, expected = load_reference()

    actual = adapter.predict_runoff(pr, pet, p)

    assert actual.shape == expected.shape
    assert np.all(np.isfinite(actual))

    error = np.abs(actual - expected)

    print(f"\nCompared timesteps: {len(expected)}")
    print(f"Maximum absolute error: {error.max():.12e} mm/day")
    print(f"Mean absolute error: {error.mean():.12e} mm/day")
    print(f"Absolute tolerance: {ATOL:.12e} mm/day")

    np.testing.assert_allclose(
        actual,
        expected,
        atol=ATOL,
        rtol=RTOL,
        err_msg="HydroLSTM numerical regression against PyTorch reference",
    )
