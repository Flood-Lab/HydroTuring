"""Tests for mass/snow-threshold-response probe and snow_threshold_response criterion."""

from __future__ import annotations

import importlib.util

import numpy as np
import pytest

from hydroturing.harness import gate_seeds, run_probe
from hydroturing.criteria import get
from hydroturing.protocol import Case, RunResult
from hydroturing.spec import REPO_ROOT, load_model, load_probe

PROBE_PATH = REPO_ROOT / "probes" / "mass" / "snow-threshold-response" / "probe.yaml"
GEN_PATH = REPO_ROOT / "probes" / "mass" / "snow-threshold-response" / "generate.py"


def _load_gen():
    spec = importlib.util.spec_from_file_location("snow_threshold_gen", GEN_PATH)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


def test_generator_deterministic_and_identical_weather():
    gen = _load_gen()
    low1, s_low1 = gen.generate(42, "threshold_low")
    low2, s_low2 = gen.generate(42, "threshold_low")
    high, s_high = gen.generate(42, "threshold_high")

    assert low1.equals(low2)
    assert s_low1 == s_low2
    assert low1.equals(high)
    assert s_low1["snow_threshold_degC"] == -2.0
    assert s_high["snow_threshold_degC"] == 2.0

    # All non-threshold static attributes must match exactly.
    for k in s_low1:
        if k != "snow_threshold_degC":
            assert s_low1[k] == s_high[k]

    # Substantial winter precipitation must fall inside (-2, +2) degC.
    scored = low1.iloc[gen.SPINUP_DAYS:]
    in_band = (scored["tas"] > -2.0) & (scored["tas"] < 2.0)
    assert scored.loc[in_band, "pr"].sum() / gen.PERIOD_YEARS > 150.0


def test_reference_bucket_passes_gate_seeds():
    probe = load_probe(PROBE_PATH)
    model = load_model(REPO_ROOT / "models" / "reference_bucket" / "model.yaml")
    out = run_probe(model, probe, seeds=gate_seeds(probe.id, probe.n_seeds))
    assert out.verdict == "PASS"
    diag = out.criteria[0].diagnostics
    assert diag["winter_drop_share"] >= 0.05
    assert diag["peak_snw_share"] >= 0.20
    assert diag["timing_shift_days"] >= 5.0
    assert diag["spring_release_share"] >= 0.30
    assert abs(diag["residual_mm"]) < 1e-6


@pytest.mark.parametrize(
    "model_name,expected_check",
    [
        ("reference_snow_threshold_blind", "winter_runoff_drop"),
        ("reference_snow_threshold_inverted", "spring_release"),
        ("reference_snow_threshold_leaky", "paired_budget"),
        ("reference_snow_threshold_soil_park", "peak_snw_gain"),
        ("reference_snow_threshold_gwex_escape", "gwex_escape"),
    ],
)
def test_broken_references_fail_on_intended_check(model_name: str, expected_check: str):
    probe = load_probe(PROBE_PATH)
    model = load_model(REPO_ROOT / "models" / model_name / "model.yaml")
    out = run_probe(model, probe, seeds=gate_seeds(probe.id, 2))
    assert out.verdict == "FAIL"
    assert out.criteria[0].status == "fail"
    assert out.criteria[0].diagnostics["failing_check"] == expected_check


def test_unknown_variant_raises():
    gen = _load_gen()
    with pytest.raises(ValueError, match="unknown variant"):
        gen.generate(42, "nonexistent")


def _pair():
    """One complete scored water year; 40 mm moves from winter to spring."""
    import pandas as pd

    pair = {}
    for high in (False, True):
        # A 273-day spinup puts row 273 at the start of the first water year.
        n = 273 + 365
        winter, spring = 273 + 31, 273 + 182
        forcing = pd.DataFrame({"pr": np.zeros(n), "tas": np.zeros(n)})
        forcing.loc[winter, "pr"] = 100.
        table = pd.DataFrame(0., index=range(n), columns=["mrro", "evspsbl", "mrso", "snw"])
        table.loc[winter, "mrro"] = 60. if high else 100.
        if high:
            table.loc[winter:spring - 1, "snw"] = 40.
            table.loc[spring, "mrro"] = 40.
        case = Case("mass/snow-threshold-response", 0, forcing,
                    {"snow_threshold_degC": 2. if high else -2., "area_km2": 250.}, 273)
        pair["threshold_high" if high else "threshold_low"] = RunResult(case, table, {}, 0.)
    return pair


def _score(pair):
    probe = load_probe(PROBE_PATH)
    return get("snow_threshold_response")(pair, probe, probe.criteria[0].params)


def test_exact_transfer_and_budget_boundary():
    pair = _pair()
    result = _score(pair)
    assert result.passed
    assert result.diagnostics["timing_shift_days"] == pytest.approx(60.4)
    assert result.diagnostics["spring_release_share"] == pytest.approx(1.)
    assert result.diagnostics["budget_allowance_mm"] == pytest.approx(2.)
    for run in pair.values():
        run.table["gw"] = 7.
    gw = pair["threshold_high"].table
    gw.loc[gw.index[-1], "gw"] = 9.
    assert _score(pair).passed
    gw.loc[gw.index[-1], "gw"] = 9.01
    assert _score(pair).diagnostics["failing_check"] == "paired_budget"


@pytest.mark.parametrize("column", ["gw", "gwex"])
def test_unpaired_budget_terms_fail(column):
    pair = _pair()
    pair["threshold_high"].table[column] = 20.
    assert not _score(pair).passed


@pytest.mark.parametrize("column", ["mrso", "gwex"])
def test_nonfinite_budget_terms_fail(column):
    pair = _pair()
    for run in pair.values():
        run.table[column] = 0.
    pair["threshold_high"].table.loc[637, column] = np.nan
    assert not _score(pair).passed


def test_second_static_change_invalidates_pair():
    pair = _pair()
    pair["threshold_high"].case.static["area_km2"] = 500.
    with pytest.raises(ValueError, match="area_km2"):
        _score(pair)


def test_zero_winter_denominator_fails_without_nan():
    pair = _pair()
    low = pair["threshold_low"].table
    low.loc[304, "mrro"] = 0.
    low.loc[455, "mrro"] = 100.
    result = _score(pair)
    assert not result.passed
    assert result.diagnostics["failing_check"] == "undefined_winter_drop"
