"""Regression tests for momentum/passive-reach-attenuation."""

from __future__ import annotations

import numpy as np
import pytest

from hydroturing import registry
from hydroturing.criteria import get
from hydroturing.harness import build_case, run_probe
from hydroturing.protocol import RunResult
from hydroturing.seeds import gate_seeds

PROBE = registry.find_probe("momentum/passive-reach-attenuation")
SEED = gate_seeds(PROBE.id, 1)[0]
DELAY_H = {"short": 1, "long": 5}


def _run(variant: str, height: float = 1.0, dip: float = 0.0, base: float = 1.0) -> RunResult:
    """The flood moved downstream unchanged, with one thing about it altered."""
    case = build_case(PROBE, SEED, variant)
    q = case.forcing["q_in"].to_numpy(float)
    routed = np.r_[np.full(DELAY_H[variant], q[0]), q[: -DELAY_H[variant]]] - q[0]
    amplitude, start = routed.max(), int(np.flatnonzero(routed > 0)[0])
    routed = height * routed
    routed[start - 1] -= dip * amplitude
    table = case.forcing[["time"]].copy()
    table["dis"] = base * q[0] + routed
    return RunResult(case=case, table=table, meta={}, wall_seconds=0.0)


def _score(name: str, **changes: dict):
    runs = {v: _run(v, **changes.get(v, {})) for v in PROBE.variants}
    params = next(c.params for c in PROBE.criteria if c.name == name)
    return get(name)(runs, PROBE, dict(params))


def test_reaches_differ_in_length_alone():
    short, long = (build_case(PROBE, SEED, v) for v in PROBE.variants)
    assert short.forcing.equals(long.forcing)
    assert long.static == {**short.static, "reach_length_m": 20_000.0}


def test_translation_without_attenuation_passes():
    for name in ("flood_peak_growth", "flood_dip", "flood_peak_length_order"):
        result = _score(name)
        assert result.passed and result.value == pytest.approx(0.0, abs=1e-12)
    assert get("flood_volume")(_run("long"), PROBE, {}).passed


@pytest.mark.parametrize("reach", ["short", "long"])
def test_peak_limit_applies_to_each_reach(reach):
    assert _score("flood_peak_growth", **{reach: {"height": 1.04}}).passed
    assert not _score("flood_peak_growth", **{reach: {"height": 1.06}}).passed


@pytest.mark.parametrize("reach", ["short", "long"])
def test_dip_limit_applies_to_each_reach(reach):
    assert _score("flood_dip", **{reach: {"dip": 0.06}}).passed
    assert not _score("flood_dip", **{reach: {"dip": 0.08}}).passed


def test_length_order_sees_what_each_peak_alone_does_not():
    changes = {"short": {"height": 0.80}, "long": {"height": 0.90}}
    assert _score("flood_peak_growth", **changes).passed
    assert not _score("flood_peak_length_order", **changes).passed


@pytest.mark.parametrize("height, passes", [(0.96, True), (0.94, False), (0.0, False)])
def test_flood_volume(height, passes):
    assert get("flood_volume")(_run("long", height=height), PROBE, {}).passed is passes


def test_a_small_base_flow_offset_is_not_read_as_flood_volume():
    result = get("flood_volume")(_run("long", base=1.009), PROBE, {})
    assert result.passed and result.value < 1e-9
    assert not get("flood_volume")(_run("long", base=1.02), PROBE, {}).passed


def test_non_finite_discharge_fails():
    run = _run("short")
    run.table.loc[600, "dis"] = np.nan
    assert not get("flood_volume")(run, PROBE, {}).passed


@pytest.mark.parametrize("name, criterion", sorted(PROBE.must_fail.items()))
def test_broken_routers_trip_what_they_are_built_to_trip(name, criterion):
    failing = set(run_probe(registry.find_model(name), PROBE, [SEED]).failing)
    assert criterion in failing
    if name in PROBE.must_fail_only:
        assert failing == {criterion}


@pytest.mark.parametrize("name", ["reference_bucket", "flex_lumped", "flex_topo", "sacsma_snow17"])
def test_canonical_baselines_are_not_applicable(name):
    outcome = run_probe(registry.find_model(name), PROBE, [SEED])
    assert outcome.verdict == "N/A" and outcome.reason == "INCOMPATIBLE"
