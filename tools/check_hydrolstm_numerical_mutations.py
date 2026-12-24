"""Controlled mutation verification for the HydroLSTM numerical oracle.

Production source remains unchanged.
Each mutant is evaluated independently against the same golden fixture.
"""
from pathlib import Path
import argparse
import hashlib
import importlib.util
import json
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "models/hydrolstm/ht_adapter.py"
FIXTURE = ROOT / "tests/fixtures/hydrolstm/golden_reference.json"
TEST = ROOT / "tests/test_hydrolstm_numerical.py"


def load_module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--evidence", type=Path, required=True)
    args = parser.parse_args()

    if args.evidence.exists():
        raise FileExistsError(args.evidence)

    original_hash = sha256(SOURCE)
    fixture_hash = sha256(FIXTURE)
    test_hash = sha256(TEST)
    source = SOURCE.read_text(encoding="utf-8")

    oracle = load_module(TEST, "numerical_oracle")
    _, p, pr, pet, expected = oracle.load_reference()

    atol = oracle.ATOL
    rtol = oracle.RTOL

    baseline = oracle.adapter.predict_runoff(pr, pet, p)

    assert baseline.shape == expected.shape
    assert np.isfinite(baseline).all()

    np.testing.assert_allclose(
        baseline, expected, atol=atol, rtol=rtol
    )

    baseline_error = float(np.max(np.abs(baseline - expected)))

    print(f"BASELINE: PASS | max error={baseline_error:.9e}")

    mutations = [
        (
            "M01", "swap_forget_input_gates",
            "f, i, o, g = gates",
            "i, f, o, g = gates",
        ),
        (
            "M02", "reverse_temporal_lags",
            "j = t + 32 - np.arange(33)",
            "j = t + np.arange(33)",
        ),
        (
            "M03", "swap_precipitation_pet",
            "raw = np.concatenate((history_pr[j], history_pet[j]))",
            "raw = np.concatenate((history_pet[j], history_pr[j]))",
        ),
        (
            "M04", "omit_input_normalization",
            "x = np.asarray((raw - xm) / xr, dtype=np.float32)",
            "x = np.asarray(raw, dtype=np.float32)",
        ),
        (
            "M05", "omit_output_denormalization",
            'out[t] = float(normalized_q) * float(p["y_range"]) + float(p["y_mean"])',
            "out[t] = float(normalized_q)",
        ),
        (
            "M06", "remove_recurrent_feedback",
            "(w @ x) + (r * h) + b",
            "(w @ x) + b",
        ),
        (
            "M07", "clip_negative_runoff",
            "    return out\n",
            "    return np.maximum(out, 0.0)\n",
        ),
        (
            "M08", "reset_cell_state_each_step",
            "_sigmoid_float32(f) * c +",
            "_sigmoid_float32(f) * np.float32(0.0) +",
        ),
    ]

    results = []

    with tempfile.TemporaryDirectory(
        prefix="hydrolstm_mutations_"
    ) as directory:

        for mid, name, old, new in mutations:

            if source.count(old) != 1:
                raise RuntimeError(
                    f"{mid}: mutation anchor missing or ambiguous"
                )

            mutated_source = source.replace(old, new, 1)

            path = Path(directory) / f"{mid}.py"
            path.write_text(mutated_source, encoding="utf-8")

            record = {"id": mid, "mutation": name}

            try:
                module = load_module(path, f"mutant_{mid}")
                actual = module.predict_runoff(pr, pet, p)

                if actual.shape != expected.shape:
                    raise ValueError("Unexpected output shape")

                if not np.isfinite(actual).all():
                    raise ValueError("Nonfinite mutant output")

                error = np.abs(actual - expected)

                try:
                    np.testing.assert_allclose(
                        actual,
                        expected,
                        atol=atol,
                        rtol=rtol,
                    )
                except AssertionError:
                    status = "DETECTED"
                else:
                    status = "SURVIVED"

                record.update({
                    "status": status,
                    "max_abs_error_mm_day": float(error.max()),
                    "mean_abs_error_mm_day": float(error.mean()),
                    "mismatched_timesteps": int(
                        np.count_nonzero(
                            ~np.isclose(
                                actual, expected,
                                atol=atol, rtol=rtol
                            )
                        )
                    ),
                })

                print(
                    f"{mid} {name}: {status} | "
                    f"max error={error.max():.9e} | "
                    f"mismatches={record['mismatched_timesteps']}"
                )

            except Exception as exc:
                record.update({
                    "status": "EXECUTION_ERROR",
                    "error": repr(exc),
                })
                print(f"{mid} {name}: EXECUTION_ERROR: {exc}")

            results.append(record)

    detected = sum(r["status"] == "DETECTED" for r in results)
    survived = sum(r["status"] == "SURVIVED" for r in results)
    errors = sum(r["status"] == "EXECUTION_ERROR" for r in results)

    assert sha256(SOURCE) == original_hash
    assert sha256(FIXTURE) == fixture_hash
    assert sha256(TEST) == test_hash

    report = {
        "experiment": "HydroLSTM independent numerical mutation verification",
        "source_sha256": original_hash,
        "fixture_sha256": fixture_hash,
        "test_sha256": test_hash,
        "numpy_version": np.__version__,
        "timesteps": len(expected),
        "absolute_tolerance_mm_day": atol,
        "relative_tolerance": rtol,
        "baseline_max_abs_error_mm_day": baseline_error,
        "mutations_total": len(results),
        "detected": detected,
        "survived": survived,
        "execution_errors": errors,
        "detection_rate": detected / len(results),
        "production_source_unchanged": True,
        "fixture_unchanged": True,
        "test_unchanged": True,
        "results": results,
    }

    args.evidence.parent.mkdir(parents=True, exist_ok=True)
    args.evidence.write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )

    print()
    print(f"Detected: {detected}/{len(results)}")
    print(f"Survived: {survived}")
    print(f"Execution errors: {errors}")
    print(f"Detection rate: {detected/len(results):.1%}")
    print("Production source unchanged: True")
    print("Evidence:", args.evidence)

    return 0 if detected == len(results) else 1


if __name__ == "__main__":
    raise SystemExit(main())
