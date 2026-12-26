"""Tests for mass/rain-demand-timing: the same rain, in step with demand or out of it.

These check that the generator moves only the timing of the rain, that the
criterion reads the runoff response as a share of the rain and refuses a case
whose forcing changed in any other way, that the physical reference runs off
more when the rain falls out of step with demand, and that a model which sees
only annual totals of rain and demand does not, although it passes the
warming probe.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from hydroturing import registry
from hydroturing.criteria import FAIL as CRIT_FAIL
from hydroturing.criteria import PASS as CRIT_PASS
from hydroturing.criteria import get
from hydroturing.harness import build_case, run_probe
from hydroturing.scoring import FAIL, PASS
from hydroturing.seeds import gate_seeds


@pytest.fixture(scope="module")
def probe():
    return registry.find_probe("mass/rain-demand-timing")


def test_only_the_timing_of_the_rain_changes(probe):
    a = build_case(probe, 11, "in_phase")
    b = build_case(probe, 11, "anti_phase")
    spinup = a.spinup_steps
    assert a.forcing["pet"].equals(b.forcing["pet"])
    assert a.forcing["tas"].equals(b.forcing["tas"])
    assert a.forcing["time"].equals(b.forcing["time"])
    assert a.forcing["pr"][:spinup].equals(b.forcing["pr"][:spinup])

    pa = a.forcing["pr"].to_numpy()[spinup:]
    pb = b.forcing["pr"].to_numpy()[spinup:]
    assert not np.array_equal(pa, pb)
    # Every scored year is a permutation of itself.
    for year in range(len(pa) // 365):
        block = slice(365 * year, 365 * (year + 1))
        assert np.array_equal(np.sort(pa[block]), np.sort(pb[block]))
    # The in-phase rain falls mostly in the warm half of the year, the
    # shifted rain mostly in the cool half.
    doy = np.arange(len(pa)) % 365
    warm = (doy > 105) & (doy < 288)
    assert pa[warm].sum() > pa[~warm].sum()
    assert pb[warm].sum() < pb[~warm].sum()
    assert (a.forcing["tas"] < 0).sum() == 0


def test_generator_is_deterministic(probe):
    a = build_case(probe, 5, "anti_phase")
    b = build_case(probe, 5, "anti_phase")
    pd.testing.assert_frame_equal(a.forcing, b.forcing)


def test_exact_model_runs_off_more_when_rain_misses_the_demand(probe):
    outcome = run_probe(registry.find_model("reference_bucket"), probe, gate_seeds(probe.id, 1))
    assert outcome.verdict == PASS, outcome.failing
    result = next(c for c in outcome.criteria if c.name == "rain_timing_response")
    assert result.value > 0.05
    d = result.diagnostics
    # What runs off is most of what did not evaporate; the rest is still in
    # the soil at the end of the record, since the last shifted rain falls late.
    assert d["evaporation_change_mm"] < 0
    assert abs(d["runoff_change_mm"] + d["evaporation_change_mm"]) < 0.25 * d["runoff_change_mm"]


def test_annual_totals_model_is_caught(probe):
    """It passes the warming probe, so this is the probe that catches it."""
    outcome = run_probe(registry.find_model("reference_annual_budyko"), probe, gate_seeds(probe.id, 1))
    assert outcome.verdict == FAIL
    assert outcome.failing == ["rain_timing_response"], outcome.failing
    result = next(c for c in outcome.criteria if c.name == "rain_timing_response")
    assert abs(result.value) < 0.01

    warming = registry.find_probe("mass/warming-response")
    assert run_probe(registry.find_model("reference_annual_budyko"), warming, gate_seeds(warming.id, 1)).verdict == PASS


def _runs(probe, in_phase_pr, anti_phase_pr, q_in, q_anti, pet=None):
    """Two synthetic runs over a short window, for the criterion alone."""
    from dataclasses import replace

    from hydroturing.protocol import RunResult

    n = len(in_phase_pr)
    pet = np.full(n, 3.0) if pet is None else pet

    def run(pr, q, pet_values):
        case = build_case(probe, 1, "in_phase")
        forcing = pd.DataFrame(
            {"time": [f"2000-01-{i % 28 + 1:02d}" for i in range(n + 1)],
             "pr": np.r_[0.0, pr], "tas": np.full(n + 1, 15.0), "pet": np.r_[3.0, pet_values]}
        )
        case = replace(case, forcing=forcing, spinup_steps=1)
        table = pd.DataFrame({"time": forcing["time"], "mrro": np.r_[0.0, q]})
        return RunResult(case=case, table=table, meta={}, wall_seconds=0.0)

    return {"in_phase": run(in_phase_pr, q_in, pet), "anti_phase": run(anti_phase_pr, q_anti, pet)}


@pytest.mark.parametrize(
    "extra, status",
    [(0.10, CRIT_PASS), (0.021, CRIT_PASS), (0.0, CRIT_FAIL), (-0.05, CRIT_FAIL), (0.6, CRIT_FAIL)],
)
def test_criterion_reads_the_share_of_rain(probe, extra, status):
    pr = np.array([10.0, 0.0, 0.0, 5.0] * 25)
    shifted = np.roll(pr, 2)
    base = np.full(len(pr), 0.2)
    q_anti = base + extra * pr.sum() / len(pr)
    runs = _runs(probe, pr, shifted, base, q_anti)
    result = get("rain_timing_response")(runs, probe, {"min_share": 0.02, "max_share": 0.5})
    assert result.status == status
    assert result.value == pytest.approx(extra, abs=1e-9)


def test_criterion_refuses_rain_that_was_not_just_moved(probe):
    pr = np.array([10.0, 0.0, 0.0, 5.0] * 25)
    q = np.full(len(pr), 0.2)
    with pytest.raises(ValueError, match="same daily rain"):
        get("rain_timing_response")(_runs(probe, pr, pr * 1.1, q, q), probe, {})
    with pytest.raises(ValueError, match="nothing was shifted"):
        get("rain_timing_response")(_runs(probe, pr, pr.copy(), q, q), probe, {})


@pytest.mark.parametrize("bad", [np.inf, -np.inf, np.nan])
def test_criterion_fails_on_nonfinite_runoff(probe, bad):
    pr = np.array([10.0, 0.0, 0.0, 5.0] * 25)
    q = np.full(len(pr), 0.2)
    q_bad = q.copy()
    q_bad[3] = bad
    result = get("rain_timing_response")(_runs(probe, pr, np.roll(pr, 2), q, q_bad), probe, {})
    assert result.status == CRIT_FAIL
    assert "not finite" in result.message


def test_criterion_fails_on_nonfinite_evaporation(probe):
    pr = np.array([10.0, 0.0, 0.0, 5.0] * 25)
    q = np.full(len(pr), 0.2)
    runs = _runs(probe, pr, np.roll(pr, 2), q, q + 0.1 * pr.sum() / len(pr))
    for name, value in (("in_phase", 1.0), ("anti_phase", np.nan)):
        table = runs[name].table
        table["evspsbl"] = np.r_[0.0, np.full(len(pr), value)]
    result = get("rain_timing_response")(runs, probe, {})
    assert result.status == CRIT_FAIL
    assert "evspsbl" in result.message


def _with_gwex(runs, n, control, shifted):
    for name, value in (("in_phase", control), ("anti_phase", shifted)):
        runs[name].table["gwex"] = np.r_[0.0, np.full(n, value)]
    return runs


def test_extra_imported_groundwater_does_not_count_as_a_response(probe):
    """A model blind to the timing must not pass by importing more water."""
    pr = np.array([10.0, 0.0, 0.0, 5.0] * 25)
    n = len(pr)
    base = np.full(n, 0.2)
    extra = 0.10 * pr.sum() / n
    # All of the shifted run's extra runoff is extra imported groundwater.
    runs = _with_gwex(_runs(probe, pr, np.roll(pr, 2), base, base + extra), n, 0.0, extra)
    result = get("rain_timing_response")(runs, probe, {"min_share": 0.02})
    assert result.status == CRIT_FAIL
    assert result.value == pytest.approx(0.0, abs=1e-9)
    assert result.diagnostics["imported_change_mm"] == pytest.approx(extra * n)
    assert "imported groundwater" in result.message


def test_less_imported_groundwater_is_not_credited(probe):
    pr = np.array([10.0, 0.0, 0.0, 5.0] * 25)
    n = len(pr)
    base = np.full(n, 0.2)
    extra = 0.10 * pr.sum() / n
    runs = _with_gwex(_runs(probe, pr, np.roll(pr, 2), base, base + extra), n, 0.5, 0.0)
    result = get("rain_timing_response")(runs, probe, {"min_share": 0.02})
    assert result.status == CRIT_PASS
    assert result.value == pytest.approx(0.10, abs=1e-9)
    assert result.diagnostics["imported_change_mm"] == 0.0


def test_criterion_fails_on_nonfinite_import(probe):
    pr = np.array([10.0, 0.0, 0.0, 5.0] * 25)
    n = len(pr)
    q = np.full(n, 0.2)
    runs = _with_gwex(_runs(probe, pr, np.roll(pr, 2), q, q + 0.1 * pr.sum() / n), n, 0.0, np.nan)
    result = get("rain_timing_response")(runs, probe, {})
    assert result.status == CRIT_FAIL
    assert "gwex" in result.message


def test_little_runoff_unrelated_to_recent_rain_is_not_degenerate(probe):
    """With the rain in step with demand most of it evaporates, so runoff is a
    small share of the rain and drains storage rather than following the week."""
    from hydroturing.protocol import RunResult

    case = build_case(probe, 1, "in_phase")
    n, spinup = len(case.forcing), case.spinup_steps
    pr = case.forcing["pr"].to_numpy()[spinup:]
    # Highest in midwinter, when the in-phase rain is lowest: 0.1% of the rain.
    shape = 1.0 + np.cos(2 * np.pi * (np.arange(n) % 365 - 15) / 365)
    q = shape * 0.001 * pr.sum() / shape[spinup:].sum()
    table = pd.DataFrame({"time": case.forcing["time"], "mrro": q})
    run = RunResult(case=case, table=table, meta={}, wall_seconds=0.0)
    params = next(c.params for c in probe.criteria if c.name == "non_degenerate")

    result = get("non_degenerate")(run, probe, params)
    assert result.status == CRIT_PASS, result.message
    assert result.value == pytest.approx(0.001)
    # The default settings would have failed it on both counts.
    default = get("non_degenerate")(run, probe, {"cv_variables": ["mrro"]})
    assert "runoff ratio" in default.message and "barely responds" in default.message

    # A constant still fails, and so does no runoff at all.
    for rate in (0.001 * pr.mean(), 0.0):
        flat = run.table.assign(mrro=rate)
        constant = RunResult(case=case, table=flat, meta={}, wall_seconds=0.0)
        assert get("non_degenerate")(constant, probe, params).status == CRIT_FAIL
