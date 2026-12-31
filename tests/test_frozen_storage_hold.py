"""Tests for mass/frozen-storage-hold: snow that falls in hard frost waits.

These check that the four variants differ in nothing but the air of one spell
and the water added inside it, that each clause of the criterion catches the
fault it is there for and no other clause does, that a declared snow-free model
is N/A while one whose snow is merely zero is scored, and that the leaking
control passes the snow probe already in the suite.
"""

from __future__ import annotations

import dataclasses

import numpy as np
import pandas as pd
import pytest

from hydroturing import registry
from hydroturing.criteria import FAIL as CRIT_FAIL
from hydroturing.criteria import PASS as CRIT_PASS
from hydroturing.criteria import get
from hydroturing.criteria.base import CriterionIncompatibleError
from hydroturing.harness import build_case, run_probe
from hydroturing.protocol import RunResult
from hydroturing.scoring import FAIL, PASS
from hydroturing.seeds import gate_seeds

VARIANTS = ("cold", "cold_added", "mild", "mild_added")
SEED = 3


@pytest.fixture(scope="module")
def probe():
    return registry.find_probe("mass/frozen-storage-hold")


@pytest.fixture(scope="module")
def cases(probe):
    return {v: build_case(probe, SEED, v) for v in VARIANTS}


@pytest.fixture(scope="module")
def limits(probe):
    return dict(next(c.params for c in probe.criteria if c.name == "frozen_pulse"))


def _stretch(cases):
    """First added row and the row after the spell, over the whole record."""
    air = {v: cases[v].forcing["tas"].to_numpy() for v in ("cold", "mild")}
    extra = (cases["cold_added"].forcing["pr"] - cases["cold"].forcing["pr"]).to_numpy()
    return int(np.flatnonzero(extra)[0]), int(np.flatnonzero(air["cold"] != air["mild"])[-1]) + 1


def _score(probe, cases, limits, runoff, meta=None, **columns):
    """`runoff` maps a case to its mrro series, in mm per day.

    `meta` and the extra `columns` may also be functions of the variant.
    """
    runs = {
        v: RunResult(
            case=c,
            table=pd.DataFrame({"time": c.forcing["time"], "mrro": runoff(c)}).assign(
                **{k: x(v) if callable(x) else x for k, x in columns.items()}
            ),
            meta=(meta(v) if callable(meta) else meta) or {},
            wall_seconds=0.0,
        )
        for v, c in cases.items()
    }
    return get("frozen_pulse")(runs, probe, limits)


def _ideal(case, *, leak=0.0, drop=0.0):
    """Runoff that stores every fall below 0 C and empties the pack above it."""
    pr, tas = case.forcing["pr"].to_numpy(), case.forcing["tas"].to_numpy()
    q, pack = np.zeros(len(pr)), 0.0
    for t in range(len(pr)):
        if tas[t] < 0:
            pack += pr[t] * (1 - leak - drop)
            q[t] = leak * pr[t]
        else:
            q[t], pack = 0.8 * pr[t] + pack, 0.0
    return q


def _snowless(case):
    return 0.8 * case.forcing["pr"].to_numpy()


def _clauses(result, limits):
    d = result.diagnostics
    broken = set()
    if not d["leak"] <= limits["max_leak"]:
        broken.add("held")
    if not d["release"] >= limits["min_release"]:
        broken.add("released")
    if not d["mild_response"] >= limits["min_mild_response"]:
        broken.add("mild")
    return broken


# The case


@pytest.mark.parametrize("seed", [0, 7, 20261223])
def test_variants_differ_in_one_spell_and_its_added_water_only(probe, seed):
    f = {v: build_case(probe, seed, v).forcing for v in VARIANTS}
    spinup = build_case(probe, seed, "cold").spinup_steps
    for v in VARIANTS[1:]:
        assert f[v]["pet"].equals(f["cold"]["pet"])
        pd.testing.assert_frame_equal(f[v][:spinup], f["cold"][:spinup])
    assert f["cold"]["tas"].equals(f["cold_added"]["tas"])
    assert f["mild"]["tas"].equals(f["mild_added"]["tas"])
    assert f["cold"]["pr"].equals(f["mild"]["pr"])
    assert f["cold_added"]["pr"].equals(f["mild_added"]["pr"])

    spell = np.flatnonzero(f["cold"]["tas"] != f["mild"]["tas"])
    assert (np.diff(spell) == 1).all()
    assert 65 <= len(spell) <= 80
    assert f["cold"]["tas"].iloc[spell].max() <= -8.0
    assert (f["mild"]["tas"].iloc[spell] == 4.0).all()

    extra = (f["cold_added"]["pr"] - f["cold"]["pr"]).to_numpy()
    assert extra.sum() == pytest.approx(150.0, abs=1e-4)
    assert extra.min() >= 0
    assert set(np.flatnonzero(extra)) <= set(spell)


def test_generator_is_deterministic(probe):
    a = build_case(probe, 9, "mild_added")
    b = build_case(probe, 9, "mild_added")
    pd.testing.assert_frame_equal(a.forcing, b.forcing)


# The criterion, one clause at a time


def test_a_pack_that_waits_for_the_air_passes(probe, cases, limits):
    result = _score(probe, cases, limits, _ideal)
    assert result.status == CRIT_PASS, result.message
    assert result.diagnostics["leak"] == pytest.approx(0.0, abs=1e-9)
    assert result.diagnostics["added_mm"] == pytest.approx(150.0, abs=1e-4)


def test_a_tenth_of_the_snow_in_the_river_breaks_only_the_hold(probe, cases, limits):
    result = _score(probe, cases, limits, lambda c: _ideal(c, leak=0.10))
    assert result.status == CRIT_FAIL
    assert _clauses(result, limits) == {"held"}
    assert result.value == pytest.approx(0.10, abs=1e-6)


def test_a_gain_cancelled_by_a_later_loss_is_still_a_leak(probe, cases, limits):
    first, stop = _stretch(cases)

    def cancelling(case):
        q = _ideal(case) + 5.0
        if case is cases["cold_added"]:
            q[first] += 15.0
            q[first + 5 : first + 10] -= 3.0
        return q

    result = _score(probe, cases, limits, cancelling)
    assert result.status == CRIT_FAIL
    assert _clauses(result, limits) == {"held"}
    assert result.value == pytest.approx(0.20, abs=1e-6)


def test_water_that_leaves_before_it_falls_is_a_leak(probe, cases, limits):
    first, _ = _stretch(cases)

    def foreseeing(case):
        q = _ideal(case)
        if case is cases["cold_added"]:
            q[first - 5] += 30.0
        return q

    result = _score(probe, cases, limits, foreseeing)
    assert result.status == CRIT_FAIL
    assert _clauses(result, limits) == {"held"}
    assert result.value == pytest.approx(0.20, abs=1e-6)


@pytest.mark.parametrize("rate", [0.006, 0.02])
def test_an_honest_pack_above_a_slow_store_passes(probe, cases, limits, rate):
    """The river may answer slowly, as long as the air decides when it starts."""

    def slow(case):
        out, pack, store = [], 0.0, 60.0
        for p, t in zip(case.forcing["pr"], case.forcing["tas"]):
            melt = min(pack, 3.2 * max(t, 0.0))
            rain = p if t >= 0 else 0.0
            pack += p - rain - melt
            store += 0.6 * (rain + melt)
            out.append(rate * store)
            store -= out[-1]
        return np.array(out)

    result = _score(probe, cases, limits, slow)
    assert result.status == CRIT_PASS, result.message


def test_snow_that_never_comes_out_breaks_only_the_release(probe, cases, limits):
    result = _score(probe, cases, limits, lambda c: _ideal(c, drop=1.0))
    assert result.status == CRIT_FAIL
    assert _clauses(result, limits) == {"released"}


def test_a_pure_lag_breaks_only_the_mild_clause(probe, cases, limits):
    """Ninety days late, whatever the air: held and released, for no reason."""

    def lag(case):
        q = 0.6 * case.forcing["pr"].to_numpy()
        return np.concatenate([np.zeros(90), q[:-90]])

    result = _score(probe, cases, limits, lag)
    assert result.status == CRIT_FAIL
    assert _clauses(result, limits) == {"mild"}
    assert "cannot be put down to the frost" in result.message


def test_a_slow_store_that_never_reads_the_air_fails(probe, cases, limits):
    def slow(case):
        q, store = [], 60.0
        for p in case.forcing["pr"]:
            store += 0.6 * p
            q.append(0.002 * store)
            store -= q[-1]
        return np.array(q)

    result = _score(probe, cases, limits, slow)
    assert result.status == CRIT_FAIL
    assert "mild" in _clauses(result, limits)


@pytest.mark.parametrize("variant", VARIANTS)
@pytest.mark.parametrize("bad", [np.nan, np.inf])
def test_one_non_finite_value_fails(probe, cases, limits, variant, bad):
    first, _ = _stretch(cases)

    def broken(case):
        q = _ideal(case)
        if case is cases[variant]:
            q[first] = bad
        return q

    assert _score(probe, cases, limits, broken).status == CRIT_FAIL


# Where the limits are


@pytest.mark.parametrize(
    "fault, status",
    [
        ({"leak": 0.045}, CRIT_PASS),
        ({"leak": 0.055}, CRIT_FAIL),
        ({"drop": 0.79}, CRIT_PASS),
        ({"drop": 0.81}, CRIT_FAIL),
    ],
)
def test_the_hold_and_release_limits(probe, cases, limits, fault, status):
    assert _score(probe, cases, limits, lambda c: _ideal(c, **fault)).status == status


@pytest.mark.parametrize("share, status", [(0.09, CRIT_FAIL), (0.11, CRIT_PASS)])
def test_the_mild_limit(probe, cases, limits, share, status):
    def weak(case):
        rain = np.where(case.forcing["tas"] >= 0, case.forcing["pr"], 0.0)
        return _ideal(case) - (0.8 - share) * rain

    assert _score(probe, cases, limits, weak).status == status


@pytest.mark.parametrize("after, status", [(-1, CRIT_FAIL), (0, CRIT_PASS)])
def test_the_hold_lasts_to_the_last_day_of_the_spell(probe, cases, limits, after, status):
    _, stop = _stretch(cases)

    def late(case):
        q = _ideal(case)
        if case is cases["cold_added"]:
            q[stop + after] += 15.0
        return q

    assert _score(probe, cases, limits, late).status == status


# Who is asked


@pytest.mark.parametrize(
    "meta, exempt",
    [
        ({"zero_stores": {"snw": "no snow module"}}, True),
        ({"zero_stores": ["snw", "canopy"]}, True),
        ({"notes": {"snw": "identically zero; the model has no snow module"}}, True),
        ({"zero_stores": {"canopy": "none"}}, False),
        ({"notes": {"snw": "zero in this climate"}}, False),
        ({"notes": {"snw": "no snowfall in this record"}}, False),
        ({"notes": {"snw": "no snow pack remains after spring"}}, False),
        ({"notes": "a free-text note about no snow"}, False),
    ],
)
def test_only_a_declaration_exempts(probe, cases, limits, meta, exempt):
    if exempt:
        with pytest.raises(CriterionIncompatibleError, match="no snow store"):
            _score(probe, cases, limits, _snowless, meta)
    else:
        assert _score(probe, cases, limits, _snowless, meta).status == CRIT_FAIL


NO_SNOW = {"zero_stores": {"snw": "no snow module"}}


@pytest.mark.parametrize("columns", [{}, {"snw": 0.0}], ids=["snw not reported", "snw zero"])
@pytest.mark.parametrize("leak, status", [(0.0, CRIT_PASS), (0.10, CRIT_FAIL)])
def test_a_declaration_the_runoff_contradicts_is_ignored(probe, cases, limits, columns, leak, status):
    """A pack that holds the water is a snow store, whatever run.json says."""
    result = _score(probe, cases, limits, lambda c: _ideal(c, leak=leak), NO_SNOW, **columns)
    assert result.status == status, result.message


@pytest.mark.parametrize(
    "runoff, meta, columns",
    [
        (_snowless, NO_SNOW, {"snw": lambda variant: 5.0 if variant == "cold_added" else 0.0}),
        (_snowless, lambda variant: NO_SNOW if variant == "mild" else {}, {}),
        (lambda case: np.ones(len(case.forcing)), NO_SNOW, {}),
    ],
    ids=["snow in one variant", "declared in one variant", "runoff that answers neither pair"],
)
def test_no_other_declaration_buys_an_exemption(probe, cases, limits, runoff, meta, columns):
    assert _score(probe, cases, limits, runoff, meta, **columns).status == CRIT_FAIL


def test_infinite_runoff_does_not_buy_an_exemption(probe, cases, limits):
    first, _ = _stretch(cases)

    def infinite(case):
        q = _snowless(case)
        if case is cases["cold_added"]:
            q[first] = np.inf
        return q

    assert _score(probe, cases, limits, infinite, NO_SNOW).status == CRIT_FAIL


def test_declared_snow_free_model_is_not_applicable(probe):
    outcome = run_probe(registry.find_model("flex_lumped"), probe, gate_seeds(probe.id, 1))
    assert outcome.verdict == "N/A" and outcome.reason == "INCOMPATIBLE"


# A case that does not ask the question must raise, not score


def _with(case, **columns):
    forcing = case.forcing.copy()
    for name, values in columns.items():
        forcing[name] = values
    return dataclasses.replace(case, forcing=forcing)


@pytest.mark.parametrize(
    "variant, column, shift, match",
    [
        ("mild", "pet", 0.5, "'pet' differs"),
        ("cold_added", "tas", 1.0, "'tas' differs"),
        ("mild", "pr", 1.0, "same precipitation"),
    ],
)
def test_a_pair_that_differs_in_more_than_it_should_raises(
    probe, cases, limits, variant, column, shift, match
):
    changed = _with(cases[variant], **{column: cases[variant].forcing[column] + shift})
    with pytest.raises(ValueError, match=match):
        _score(probe, {**cases, variant: changed}, limits, _ideal)


def test_a_case_that_adds_nothing_raises(probe, cases, limits):
    same = {**cases, "cold_added": cases["cold"], "mild_added": cases["mild"]}
    with pytest.raises(ValueError, match="must add precipitation"):
        _score(probe, same, limits, _ideal)


def test_a_cold_spell_that_thaws_raises(probe, cases, limits):
    first, _ = _stretch(cases)
    thawed = dict(cases)
    for v in ("cold", "cold_added"):
        tas = cases[v].forcing["tas"].to_numpy().copy()
        tas[first + 3] = 1.0
        thawed[v] = _with(cases[v], tas=tas)
    with pytest.raises(ValueError, match="must stay below freezing"):
        _score(probe, thawed, limits, _ideal)


# The models


def _outcome(name, probe):
    outcome = run_probe(registry.find_model(name), probe, gate_seeds(probe.id, 1))
    return outcome, next(c for c in outcome.criteria if c.name == "frozen_pulse")


def test_exact_model_holds_and_releases(probe):
    outcome, result = _outcome("reference_bucket", probe)
    assert outcome.verdict == PASS, outcome.failing
    assert result.value == pytest.approx(0.0, abs=1e-6)


def test_leaking_model_is_caught_here_and_not_by_phase(probe, limits):
    outcome, result = _outcome("reference_cold_leak", probe)
    assert outcome.verdict == FAIL
    assert outcome.failing == ["frozen_pulse"]
    assert _clauses(result, limits) == {"held"}
    phase = registry.find_probe("mass/phase-counterfactual")
    model = registry.find_model("reference_cold_leak")
    assert run_probe(model, phase, gate_seeds(phase.id, 1)).verdict == PASS


def test_melt_by_date_is_caught_by_the_mild_clause_alone(probe, limits):
    outcome, result = _outcome("reference_calendar_melt", probe)
    assert outcome.verdict == FAIL
    assert outcome.failing == ["frozen_pulse"]
    assert _clauses(result, limits) == {"mild"}


def test_zero_snow_without_a_declaration_is_scored(probe, limits):
    outcome, result = _outcome("reference_snowless", probe)
    assert outcome.verdict == FAIL
    assert "held" in _clauses(result, limits)
