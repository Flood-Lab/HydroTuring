"""Tests for mass/snow-cooling-response: colder winters must delay the runoff.

These check that the generator cools only the scored cold season, that the
criterion reads water years by row and refuses a case whose precipitation or
demand changed, that a declared snow-free model is N/A while one whose snow is
merely zero is scored, and that the exact model delays its runoff while a
temperature-blind one does not, although it passes phase-counterfactual.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from hydroturing import registry
from hydroturing.harness import build_case, run_probe
from hydroturing.scoring import FAIL, PASS
from hydroturing.seeds import gate_seeds


@pytest.fixture(scope="module")
def probe():
    return registry.find_probe("mass/snow-cooling-response")


@pytest.mark.parametrize("variant, cooling", [("cool1", 1.0), ("cool2", 2.0), ("cool4", 4.0)])
def test_only_the_cold_season_cools(probe, variant, cooling):
    c = build_case(probe, 3, "control")
    v = build_case(probe, 3, variant)
    assert c.forcing["pr"].equals(v.forcing["pr"])
    assert c.forcing["pet"].equals(v.forcing["pet"])
    spinup = c.spinup_steps
    assert c.forcing["tas"][:spinup].equals(v.forcing["tas"][:spinup])
    delta = (c.forcing["tas"] - v.forcing["tas"]).to_numpy()[spinup:]
    doy = (spinup + np.arange(len(delta))) % 365
    cold = (doy >= 305) | (doy < 120)
    np.testing.assert_allclose(delta[cold], cooling, atol=1e-5)
    np.testing.assert_allclose(delta[~cold], 0.0, atol=1e-9)


def test_generator_is_deterministic(probe):
    a = build_case(probe, 9, "cool2")
    b = build_case(probe, 9, "cool2")
    pd.testing.assert_frame_equal(a.forcing, b.forcing)


def test_exact_model_delays_its_runoff(probe):
    outcome = run_probe(registry.find_model("reference_bucket"), probe, gate_seeds(probe.id, 1))
    assert outcome.verdict == PASS, outcome.failing
    result = next(c for c in outcome.criteria if c.name == "cooling_response")
    assert result.value > 3.0
    d = result.diagnostics
    assert d["winter_runoff_drop"] > 0.01
    assert d["reports_snow"] is True
    assert d["water_years"] == 4
    ct = d["centre_of_timing"]
    # Later and later down the ladder on average, and no year earlier than the control.
    means = [np.mean(ct[n]) for n in ("control", "cool1", "cool2", "cool4")]
    assert all(b >= a - 0.5 for a, b in zip(means, means[1:]))
    for n in ("cool1", "cool2", "cool4"):
        assert all(y >= x - 2.0 for x, y in zip(ct["control"], ct[n]))


def test_temperature_blind_model_is_caught_here_and_not_by_phase(probe):
    model = registry.find_model("reference_climatology")
    outcome = run_probe(model, probe, gate_seeds(probe.id, 1))
    assert outcome.verdict == FAIL
    assert outcome.failing == ["cooling_response"], outcome.failing
    phase = registry.find_probe("mass/phase-counterfactual")
    assert run_probe(model, phase, gate_seeds(phase.id, 1)).verdict == PASS


def test_declared_snow_free_model_is_not_applicable(probe):
    outcome = run_probe(registry.find_model("flex_lumped"), probe, gate_seeds(probe.id, 1))
    assert outcome.verdict not in (PASS, FAIL)
    assert "no snow module" in str(outcome.__dict__)


def test_zero_snow_without_a_declaration_is_scored(probe):
    """reference_snowless reports snw and never builds any; it has not said it
    has no snow store, so it is held to the timing and fails."""
    outcome = run_probe(registry.find_model("reference_snowless"), probe, gate_seeds(probe.id, 1))
    assert outcome.verdict == FAIL
    assert "cooling_response" in outcome.failing


def _synthetic_runs(probe, q_by_variant, meta=None):
    from hydroturing.protocol import RunResult

    runs = {}
    for name, q in q_by_variant.items():
        case = build_case(probe, 3, name)
        table = pd.DataFrame({"time": case.forcing["time"], "mrro": q})
        runs[name] = RunResult(case=case, table=table, meta=meta or {}, wall_seconds=0.0)
    return runs


def test_notes_that_are_not_an_object_are_ignored():
    from hydroturing.criteria.snow_response import _declares_no_snow
    from hydroturing.protocol import RunResult

    def run(meta):
        return RunResult(case=None, table=pd.DataFrame(), meta=meta, wall_seconds=0.0)

    assert _declares_no_snow(run({"notes": "a free-text note"})) is False
    assert _declares_no_snow(run({"zero_stores": {"snw": "no snow module"}})) is True
    assert _declares_no_snow(run({"zero_stores": ["snw", "canopy"]})) is True
    assert _declares_no_snow(run({"notes": {"snw": "identically zero; no snow module"}})) is True


def test_a_water_year_without_runoff_fails(probe):
    """A year with no runoff has no centre of timing; it must not be skipped."""
    from hydroturing.criteria import FAIL as CRIT_FAIL
    from hydroturing.criteria import get

    n = len(build_case(probe, 3, "control").forcing)
    spinup = build_case(probe, 3, "control").spinup_steps
    base = np.full(n, 0.5)
    later = np.full(n, 0.5)
    doy = np.arange(n) % 365
    later[(doy >= 120) & (doy < 200)] += 1.0  # more spring runoff when colder
    emptied = later.copy()
    first = spinup + int(np.flatnonzero((np.arange(spinup, n) % 365) == 273)[0])
    emptied[first:first + 365] = 0.0
    runs = _synthetic_runs(probe, {"control": base, "cool1": later, "cool2": emptied, "cool4": emptied})
    result = get("cooling_response")(runs, probe, {})
    assert result.status == CRIT_FAIL
    assert "undefined" in result.message
