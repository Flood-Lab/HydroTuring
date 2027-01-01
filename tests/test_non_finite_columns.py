"""A blank or an infinity in a column a criterion reads is a failure, never a pass.

A NaN compares false against every limit, so one empty cell used to switch a
check off and the check read as passed. `read_result` refuses a blank only in
the columns the probe requires, and lets infinities through for the criteria to
score, so each criterion has to answer for the columns it reads.
"""

from __future__ import annotations

from dataclasses import asdict, replace
import functools
import itertools
import json
from pathlib import Path
import tempfile

import numpy as np
import pandas as pd
import pytest

from hydroturing import registry
from hydroturing.criteria import CriterionIncompatibleError, get, make_window
from hydroturing.criteria.base import non_finite_terms, refuse_non_finite
from hydroturing.criteria.froude import _from_runoff
from hydroturing.harness import build_case, evaluate_criteria, run_probe, select_variants
from hydroturing.protocol import Case, RunResult, read_result
from hydroturing.runner import get_runner
from hydroturing.scoring import FAIL, VIOLATION
from hydroturing.seeds import gate_seeds

BAD = [np.nan, np.inf, -np.inf]


def _table(run: RunResult, **columns) -> RunResult:
    return replace(run, table=run.table.assign(**columns))


def _spoil(run: RunResult, column: str, value: float, row: int | None = None) -> RunResult:
    """`run` with one value of `column` replaced, in the middle of the scored window."""
    values = run.table[column].to_numpy(dtype=float).copy()
    if row is None:
        row = (run.case.spinup_steps + len(values)) // 2
    values[row] = value
    return _table(run, **{column: values})


# --- the helper ------------------------------------------------------------------


def _window(**columns):
    """Two spinup rows and three scored ones, the first scored on 2001-01-03."""
    forcing = pd.DataFrame({"time": pd.date_range("2001-01-01", periods=5).strftime("%Y-%m-%d")})
    run = RunResult(Case("t/p", 0, forcing, {}, 2), pd.DataFrame(columns), {}, 0.0)
    return make_window(run, None)


def test_finite_and_missing_columns_cost_nothing():
    w = _window(mrro=[1.0] * 5)
    assert non_finite_terms(w, ["mrro", "gwex"], initial=["gw"]) == []
    assert refuse_non_finite("x", w, ["mrro", "gwex"], initial=["gw"]) is None


@pytest.mark.parametrize("value", BAD)
def test_a_bad_value_in_the_window_is_named_with_its_count_and_date(value):
    w = _window(gwex=[0.0, 0.0, 0.0, value, value])
    assert non_finite_terms(w, ["gwex"]) == ["'gwex' (2, the first on 2001-01-04)"]
    result = refuse_non_finite("runoff_bounds", w, ["gwex"])
    assert result.name == "runoff_bounds" and not result.passed and result.value is None
    assert "'gwex' (2, the first on 2001-01-04)" in result.message
    json.dumps(asdict(result), allow_nan=False)


@pytest.mark.parametrize("value", BAD)
def test_the_row_before_the_window_counts_only_for_a_store_whose_opening_is_read(value):
    w = _window(gw=[0.0, value, 0.0, 0.0, 0.0])
    assert non_finite_terms(w, ["gw"]) == []
    assert non_finite_terms(w, ["gw"], initial=["gw"]) == [
        "'gw' (at the end of the spinup)"
    ]


@pytest.mark.parametrize("value", BAD)
def test_a_bad_value_deeper_in_the_spinup_costs_nothing(value):
    w = _window(gw=[value, 0.0, 0.0, 0.0, 0.0])
    assert non_finite_terms(w, ["gw"], initial=["gw"]) == []


def test_text_in_a_number_column_is_a_bad_value():
    w = _window(gwex=["0", "0", "0", "n/a", "0"])
    assert non_finite_terms(w, ["gwex"]) == ["'gwex' (1, the first on 2001-01-04)"]


def test_a_paired_criterion_is_told_which_variant():
    good, bad = _window(gwex=[0.0] * 5), _window(gwex=[0.0, 0.0, np.nan, 0.0, 0.0])
    result = refuse_non_finite("x", {"low": good, "high": bad}, ["gwex"])
    assert result.diagnostics["non_finite_terms"] == [
        "'gwex' (1, the first on 2001-01-03) in variant 'high'"
    ]


# --- failing models that one bad value used to pass --------------------------------


def _runs(probe, name):
    """The runs the harness hands the criteria on one gate seed, the control first."""
    model = registry.find_model(name)
    runs = {}
    for variant in select_variants(model, probe):
        case = build_case(probe, gate_seeds(probe.id, 1)[0], variant)
        with tempfile.TemporaryDirectory() as tmp:
            runs[variant or "_"] = get_runner(model).run(model, probe, case, Path(tmp))
    return runs


@pytest.fixture(scope="module")
def leaky():
    """A model that loses water when its canopy grows, reporting a zero gwex."""
    probe = registry.find_probe("mass/interception-response")
    runs = _runs(probe, "reference_interception_leaky")
    return probe, {name: _table(run, gwex=0.0) for name, run in runs.items()}


def _verdicts(runs, probe):
    return {c.name: c for c in evaluate_criteria(runs, probe)}


def test_the_leaky_model_fails_while_its_columns_are_whole(leaky):
    probe, runs = leaky
    assert not _verdicts(runs, probe)["interception_response"].passed


@pytest.mark.parametrize("value", BAD)
@pytest.mark.parametrize("variant", ["capacity_low", "capacity_high"])
@pytest.mark.parametrize("column", ["gwex", "canopy", "evspsbl", "mrro", "mrso"])
def test_one_bad_value_does_not_pass_the_leaky_model(leaky, column, variant, value):
    probe, runs = leaky
    result = _verdicts({**runs, variant: _spoil(runs[variant], column, value)}, probe)[
        "interception_response"
    ]
    assert not result.passed
    assert f"'{column}'" in result.message and f"'{variant}'" in result.message


@pytest.mark.parametrize("value", BAD)
def test_the_leaky_model_cannot_blank_the_store_its_budget_opens_on(leaky, value):
    probe, runs = leaky
    low = runs["capacity_low"]
    opening, deeper = low.case.spinup_steps - 1, low.case.spinup_steps - 2
    bad = _spoil(low, "canopy", value, row=opening)
    result = _verdicts({**runs, "capacity_low": bad}, probe)["interception_response"]
    assert not result.passed and "at the end of the spinup" in result.message

    early = _spoil(low, "canopy", value, row=deeper)
    whole = _verdicts(runs, probe)["interception_response"]
    assert _verdicts({**runs, "capacity_low": early}, probe)["interception_response"] == whole


@pytest.mark.parametrize("value", BAD)
@pytest.mark.parametrize("probe_id, name, column, criterion", [
    ("mass/interception-response", "reference_interception_leaky", "gwex", "interception_response"),
    ("energy/latent-heat-et-consistency", "reference_coupled", "sbl", "flux_identity"),
    ("energy/evaporative-partition", "reference_coupled", "sbl", "flux_identity"),
])
def test_a_bad_optional_value_written_by_the_model_is_a_violation_with_the_scorecard_kept(
    monkeypatch, probe_id, name, column, criterion, value
):
    """The whole way through the output file, the reader and the harness."""
    probe = registry.find_probe(probe_id)
    model = registry.find_model(name)
    runner = get_runner(model)
    assert column not in probe.required_vars

    class Blanking:
        def run(self, model, probe, case, io_dir):
            run = runner.run(model, probe, case, io_dir)
            if column not in run.table:
                run = _table(run, **{column: 0.0})
            run = _spoil(run, column, value)
            run.table.to_csv(io_dir / "output/result.csv", index=False)
            return read_result(io_dir, case, probe, 0.0)

    monkeypatch.setattr("hydroturing.harness.get_runner", lambda model: Blanking())
    outcome = run_probe(model, probe, [gate_seeds(probe.id, 1)[0]])
    assert outcome.verdict == FAIL and outcome.reason == VIOLATION, outcome.error
    assert criterion in outcome.failing
    assert {c.name for c in outcome.criteria} == {c.name for c in probe.criteria}
    json.dumps(asdict(outcome), allow_nan=False)


def _constant(probe_id, *, days=800, **columns):
    """A run under constant weather whose result columns are constants."""
    rows = days + 1
    forcing = pd.DataFrame({
        "time": pd.date_range("2001-01-01", periods=rows).strftime("%Y-%m-%d"),
        "pr": 5.0, "tas": 10.0, "pet": 2.0,
    })
    case = Case(probe_id, 0, forcing, {"soil_capacity_mm": 1.0, "canopy_capacity_mm": 1.0}, 1)
    return RunResult(case, pd.DataFrame({k: np.full(rows, v) for k, v in columns.items()}), {}, 0.0)


@pytest.mark.parametrize("value", BAD)
@pytest.mark.parametrize("probe_id, name", [
    ("mass/runoff-bounds", "runoff_bounds"),
    ("mass/steady-state", "steady_state"),
])
def test_runoff_above_the_rain_is_not_excused_by_a_bad_gwex(probe_id, name, value):
    """8 mm/day run off under 5 mm/day of rain, with an exchange of zero."""
    probe = registry.find_probe(probe_id)
    params = next(c.params for c in probe.criteria if c.name == name)
    run = _constant(probe_id, mrro=8.0, evspsbl=0.0, gwex=0.0)
    assert not get(name)(run, probe, params).passed

    result = get(name)(_spoil(run, "gwex", value, row=len(run.table) - 5), probe, params)
    assert not result.passed and "'gwex'" in result.message


@pytest.mark.parametrize("value", BAD)
def test_a_bad_opening_snowpack_does_not_excuse_runoff_nothing_supplied(value):
    """The rungs may run off what fell on them and the snow they started with."""
    probe = registry.find_probe("mass/extreme-rain")
    params = next(c.params for c in probe.criteria if c.name == "monotone_response")
    runs = {
        name: _table(run, mrro=run.table["mrro"] + 30.0)
        for name, run in _runs(probe, "reference_bucket").items()
    }
    assert "could have held" in get("monotone_response")(runs, probe, params).message

    bad = _spoil_in(runs, tuple(runs), "snw", "opening", value)
    result = get("monotone_response")(bad, probe, params)
    assert not result.passed and "'snw' (at the end of the spinup)" in result.message


@pytest.mark.parametrize("value", BAD)
def test_evaporation_that_ignores_the_warming_is_not_excused_by_a_bad_value(value):
    """Runoff answers the warmer and the cooler air; evaporation is the control's in both."""
    probe = registry.find_probe("mass/warming-response")
    params = next(c.params for c in probe.criteria if c.name == "response_sign")
    runs = _runs(probe, "reference_bucket")
    evspsbl = runs["control"].table["evspsbl"]
    runs = {name: _table(run, evspsbl=evspsbl) for name, run in runs.items()}
    assert "evspsbl did not move" in get("response_sign")(runs, probe, params).message

    bad = _spoil_in(runs, tuple(runs), "evspsbl", "middle", value)
    result = get("response_sign")(bad, probe, params)
    assert not result.passed and "'evspsbl'" in result.message


def test_rain_that_differs_between_the_variants_is_the_probe_s_error_not_the_model_s():
    """The case is checked before the output, so a bad value cannot hide a broken case."""
    probe = registry.find_probe("mass/warming-response")
    params = next(c.params for c in probe.criteria if c.name == "response_sign")
    runs = _runs(probe, "reference_bucket")
    forcing = runs["warmer"].case.forcing
    case = replace(runs["warmer"].case, forcing=forcing.assign(pr=forcing["pr"] + 1.0))
    runs = {
        **runs,
        "control": _spoil(runs["control"], "evspsbl", np.nan),
        "warmer": replace(runs["warmer"], case=case),
    }
    with pytest.raises(ValueError, match="'pr' differs between control and 'warmer'"):
        get("response_sign")(runs, probe, params)


@pytest.mark.parametrize("value", BAD)
def test_an_echoed_rain_with_a_bad_value_does_not_match_the_input(value):
    """Every probe that checks the echo requires `pr` today, so the reader refuses a
    blank there first and the sweep below tries none. The next probe may not."""
    probe = registry.find_probe("mass/catchment-closure")
    params = next(c.params for c in probe.criteria if c.name == "forcing_fidelity")
    (run,) = _runs(probe, "reference_bucket").values()
    assert get("forcing_fidelity")(run, probe, params).passed
    result = get("forcing_fidelity")(_spoil(run, "pr", value), probe, params)
    assert not result.passed and "'pr'" in result.message


def test_a_column_the_case_never_gave_the_model_is_not_checked_as_an_echo():
    probe = registry.find_probe("mass/catchment-closure")
    (run,) = _runs(probe, "reference_bucket").values()
    run = _spoil(_table(run, ts=280.0), "ts", np.nan)
    assert get("forcing_fidelity")(run, probe, {"variables": ["pr", "ts"]}).passed


@pytest.mark.parametrize("value", BAD)
def test_a_loop_does_not_switch_to_discharge_when_the_store_is_missing(value):
    """An infinite store compares equal to itself, so it looked like a reach that
    holds nothing in transit and the loop was read against `dis` instead."""
    probe = registry.find_probe("momentum/stage-discharge-monotonic")
    params = next(c.params for c in probe.criteria if c.name == "rating_loop")
    runs = _runs(probe, "reference_rating")
    bad = _spoil_in(runs, tuple(runs), "channel", "whole window", value)
    result = get("rating_loop")(next(iter(bad.values())), probe, params)
    assert not result.passed and "'channel'" in result.message


@pytest.mark.parametrize("value", BAD)
def test_a_store_no_criterion_needs_does_not_fail_a_model_without_an_exchange(value):
    """The stores are read to judge a declared loss; with none there is nothing to judge."""
    probe = registry.find_probe("mass/exchange-response")
    params = next(c.params for c in probe.criteria if c.name == "exchange_response")
    runs = {k: _table(r, gwex=0.0, gw=0.0) for k, r in _runs(probe, probe.must_pass[0]).items()}
    bad = _spoil_in(runs, tuple(runs), "gw", "middle", value)
    assert get("exchange_response")(bad, probe, params) == get("exchange_response")(runs, probe, params)


@pytest.mark.parametrize("value", BAD)
@pytest.mark.parametrize("probe_id, passed", [
    ("mass/dry-down", True),
    ("mass/catchment-closure", False),
])
def test_a_bad_exchange_counts_only_where_there_is_a_runoff_ratio(probe_id, passed, value):
    """`non_degenerate` reads it for the ratio alone, and without rain there is none."""
    probe = registry.find_probe(probe_id)
    runs = _runs(probe, "reference_bucket")
    bad = _spoil_in(runs, tuple(runs), "gwex", "middle", value)
    result = _verdicts(bad, probe)["non_degenerate"]
    assert result.passed is passed
    assert ("'gwex'" in result.message) is not passed


def test_minus_infinity_is_not_read_as_a_dry_step():
    flow = _from_runoff(np.array([1.0, -1.0, -np.inf]), 100.0)
    assert flow[0] > 0.0 and flow[1] == 0.0 and np.isnan(flow[2])


@pytest.mark.parametrize("value", BAD)
def test_a_stage_on_the_wrong_datum_stays_not_applicable(value):
    """The harness turns this error into N/A; a blank must not make it a violation."""
    run = _constant("t/p", mrro=1.0, stage=0.3)
    run.case.static["bed_elevation_m"] = 100.0
    for table in (run, _spoil(run, "stage", value)):
        with pytest.raises(CriterionIncompatibleError):
            get("non_degenerate")(table, None, {"cv_variables": ["stage"]})


# --- every criterion a merged probe uses -------------------------------------------

# Refuses every column it reads, which test_event_water_closure.py checks one by one;
# scoring its five-minute rows this many times takes over a minute.
CHECKED_ELSEWHERE = {"event_water_closure"}

# Terms a reference may leave out. Reported as zero they are read all the same.
OPTIONAL = ("gwex", "gw", "channel", "snw", "canopy")


def _sites():
    """One probe for each criterion and set of parameters the merged probes use."""
    sites = {}
    for probe in registry.all_probes():
        for c in probe.criteria:
            sites.setdefault((c.name, repr(sorted(c.params.items()))), (probe.id, c))
    return [
        pytest.param(probe_id, c, id=f"{c.name}-{probe_id.split('/')[1]}")
        for probe_id, c in sites.values()
        if c.name not in CHECKED_ELSEWHERE
    ]


@functools.cache
def _reference_runs(probe_id):
    probe = registry.find_probe(probe_id)
    runs = _runs(probe, probe.must_pass[0])
    return {
        name: _table(run, **{v: 0.0 for v in OPTIONAL if v not in run.table})
        for name, run in runs.items()
    }


def _outcome(runs, probe, c):
    """Everything one criterion makes of the runs, its status first. The net
    exchange of dry_down is left out: it is shown, not scored."""
    control = next(iter(runs))
    try:
        (result,) = evaluate_criteria(runs, replace(probe, criteria=(c,)), control=control)
    except ValueError as exc:  # N/A, or a case the criterion will not score
        return "raises", str(exc)
    diagnostics, message = dict(result.diagnostics), result.message
    if c.name == "dry_down":
        diagnostics.pop("gwex_total_mm", None)
        message = message.split(" (not scored")[0]
    return result.status, repr((result.value, message, diagnostics))


def _spoil_in(runs, names, column, where, value, add=False):
    """The runs with `column` replaced, or moved, at one place in each of `names`."""
    new = dict(runs)
    for name in names:
        run = runs[name]
        start, stop = run.case.spinup_steps, len(run.table)
        rows = {
            "opening": start - 1, "first": start, "middle": (start + stop) // 2,
            "end": stop - 1, "whole window": slice(start, stop),
        }[where]
        values = run.table[column].to_numpy(dtype=float).copy()
        values[rows] = values[rows] + value if add else value
        new[name] = _table(run, **{column: values})
    return new


@pytest.mark.parametrize("probe_id, c", _sites())
def test_a_criterion_never_passes_over_a_value_it_reads(probe_id, c):
    """A column is read when a finite change to its values changes what the
    criterion scores. It must then fail when they are missing instead, which in a
    column the probe requires means infinite: the reader refuses a blank. An
    error is no better than a pass, because it costs the whole scorecard. And a
    gap in a column nothing is read from costs nothing."""
    probe, runs = registry.find_probe(probe_id), _reference_runs(probe_id)
    whole = _outcome(runs, probe, c)
    names = list(runs)
    columns = runs[names[0]].table.columns.drop("time", errors="ignore")
    # In one run, and in all of them, where the difference between two is NaN.
    places = itertools.product(
        dict.fromkeys([(names[0],), (names[-1],), tuple(names)]),
        columns,
        ("opening", "first", "middle", "end", "whole window"),
    )

    read, slipped, unread = set(), [], set(columns)
    for place in places:
        if all(
            _outcome(_spoil_in(runs, *place, nudge, add=True), probe, c) == whole
            for nudge in (37.0, -37.0, 1.0e6, -1.0e6)
        ):
            continue
        read.add(place[1])
        if place[2] != "opening":  # guarded apart from the window, as `initial`
            unread.discard(place[1])
        slipped += [
            (*place, value)
            for value in (BAD[1:] if place[1] in probe.required_vars else BAD)
            if _outcome(_spoil_in(runs, *place, value), probe, c)[0] != "fail"
        ]
    assert not slipped, f"{c.name} passes over {slipped}"
    reached = [
        (column, value)
        for column, value in itertools.product(sorted(unread), BAD)
        if _outcome(_spoil_in(runs, names, column, "whole window", value), probe, c) != whole
    ]
    assert not reached, f"{c.name} fails over {reached} without reading it"
    # A criterion on the routing table reads none of these, and the reader checks that table.
    assert read or probe.requires_routing, f"{c.name} was never seen to read a column"
