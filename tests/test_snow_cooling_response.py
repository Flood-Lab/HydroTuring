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
    assert result.value > 6.0
    d = result.diagnostics
    assert d["winter_runoff_drop"] > 0.05
    assert d["reports_snow"] is True
    assert d["water_years"] == 4
    ct = d["centre_of_timing"]
    assert result.value == pytest.approx(np.mean(ct["cool4"]) - np.mean(ct["control"]))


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


def _synthetic_runs(probe, q_by_variant, meta=None, snw_by_variant=None):
    from hydroturing.protocol import RunResult

    runs = {}
    for name, q in q_by_variant.items():
        case = build_case(probe, 3, name)
        table = pd.DataFrame({"time": case.forcing["time"], "mrro": q})
        if snw_by_variant is not None:
            table["snw"] = snw_by_variant[name]
        runs[name] = RunResult(case=case, table=table, meta=meta or {}, wall_seconds=0.0)
    return runs


def _ladder(probe):
    """Runoff that moves later down the ladder, by adding spring runoff."""
    n = len(build_case(probe, 3, "control").forcing)
    doy = np.arange(n) % 365
    spring = (doy >= 120) & (doy < 200)
    winter = (doy >= 304) | (doy < 90)
    q = {}
    for k, name in enumerate(("control", "cool1", "cool2", "cool4")):
        q[name] = np.full(n, 0.5)
        q[name][spring] += 0.5 * k
        q[name][winter] -= 0.1 * k
    return q, n


def test_notes_that_are_not_an_object_are_ignored():
    from hydroturing.criteria.snow_response import _declares_no_snow
    from hydroturing.protocol import RunResult

    def run(meta):
        return RunResult(case=None, table=pd.DataFrame(), meta=meta, wall_seconds=0.0)

    assert _declares_no_snow(run({"notes": "a free-text note"})) is False
    assert _declares_no_snow(run({"zero_stores": {"snw": "no snow module"}})) is True
    assert _declares_no_snow(run({"zero_stores": ["snw", "canopy"]})) is True
    assert _declares_no_snow(run({"notes": {"snw": "identically zero; no snow module"}})) is True


@pytest.mark.parametrize("meta", [
    {"zero_stores": {"snw": "none"}},
    {"notes": {"snw": "no snow is lost to sublimation"}},
])
def test_a_declaration_the_reported_snow_contradicts_is_scored(probe, meta):
    """A declaration may only cost a model: with snow on the ground it is ignored."""
    from hydroturing.criteria import FAIL as CRIT_FAIL
    from hydroturing.criteria import get

    n = len(build_case(probe, 3, "control").forcing)
    flat = {name: np.full(n, 0.5) for name in ("control", "cool1", "cool2", "cool4")}
    pack = {name: np.full(n, 50.0) for name in flat}
    runs = _synthetic_runs(probe, flat, meta=meta, snw_by_variant=pack)
    result = get("cooling_response")(runs, probe, {})
    assert result.status == CRIT_FAIL
    assert "days on average" in result.message


def test_a_declaration_with_zero_snow_is_not_applicable(probe):
    from hydroturing.criteria import get
    from hydroturing.criteria.base import CriterionIncompatibleError

    n = len(build_case(probe, 3, "control").forcing)
    flat = {name: np.full(n, 0.5) for name in ("control", "cool1", "cool2", "cool4")}
    zero = {name: np.zeros(n) for name in flat}
    runs = _synthetic_runs(probe, flat, meta={"zero_stores": ["snw"]}, snw_by_variant=zero)
    with pytest.raises(CriterionIncompatibleError):
        get("cooling_response")(runs, probe, {})


def test_non_finite_snow_fails(probe):
    """A NaN peak would make every snow comparison false and switch the checks off."""
    from hydroturing.criteria import FAIL as CRIT_FAIL
    from hydroturing.criteria import get

    q, n = _ladder(probe)
    snw = {name: np.full(n, 10.0) for name in q}
    snw["cool2"][n // 2] = np.nan
    result = get("cooling_response")(_synthetic_runs(probe, q, snw_by_variant=snw), probe, {})
    assert result.status == CRIT_FAIL
    assert result.value is None  # NaN is not valid JSON in a report
    assert "not finite" in result.message


def test_one_dry_year_moving_earlier_is_not_a_failure(probe):
    """A later melt can lose part of one dry year's spring peak to evaporation,
    so that year's centre moves earlier; only the mean is scored."""
    from hydroturing.criteria import PASS as CRIT_PASS
    from hydroturing.criteria import get

    q, n = _ladder(probe)
    spinup = build_case(probe, 3, "control").spinup_steps
    first = spinup + int(np.flatnonzero((np.arange(spinup, n) % 365) == 273)[0])
    year = slice(first, first + 365)
    doy = np.arange(n)[year] % 365
    for name in ("cool1", "cool2", "cool4"):
        q[name][year] = q["control"][year]
        q[name][year][(doy >= 120) & (doy < 200)] = 0.0  # spring peak lost
    result = get("cooling_response")(_synthetic_runs(probe, q), probe, {})
    assert result.status == CRIT_PASS, result.message
    ct = result.diagnostics["centre_of_timing"]
    assert ct["cool4"][0] < ct["control"][0] - 2.0


def test_a_mild_step_moving_earlier_is_not_a_failure(probe):
    """Cooling by a degree can freeze the soil under winter rain, which then
    runs off at once; only the coldest variant's runoff is scored."""
    from hydroturing.criteria import PASS as CRIT_PASS
    from hydroturing.criteria import get

    q, n = _ladder(probe)
    doy = np.arange(n) % 365
    q["cool1"] = q["control"].copy()
    q["cool1"][(doy >= 304) | (doy < 90)] += 0.2  # more winter runoff
    params = next(c.params for c in probe.criteria if c.name == "cooling_response")
    result = get("cooling_response")(_synthetic_runs(probe, q), probe, params)
    assert result.status == CRIT_PASS, result.message
    ct = result.diagnostics["centre_of_timing"]
    assert np.mean(ct["cool1"]) < np.mean(ct["control"]) - 3.0
    assert result.value > 10.0


def test_a_response_only_at_a_mild_step_fails(probe):
    """What counts is the coldest variant, not any one of them."""
    from hydroturing.criteria import FAIL as CRIT_FAIL
    from hydroturing.criteria import get

    q, _ = _ladder(probe)
    q["cool4"] = q["control"].copy()
    params = next(c.params for c in probe.criteria if c.name == "cooling_response")
    result = get("cooling_response")(_synthetic_runs(probe, q), probe, params)
    assert result.status == CRIT_FAIL
    assert "cool4" in result.message and "days on average" in result.message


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
