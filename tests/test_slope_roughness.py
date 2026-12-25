"""Regression tests for momentum/slope-roughness-monotonicity."""

from __future__ import annotations

import numpy as np
import pytest

from hydroturing import registry
from hydroturing.criteria import get
from hydroturing.criteria.wave_celerity import _kinematic_celerity
from hydroturing.harness import build_case, run_probe
from hydroturing.protocol import RunResult
from hydroturing.seeds import gate_seeds

PROBE = registry.find_probe("momentum/slope-roughness-monotonicity")
SEED = gate_seeds(PROBE.id, 1)[0]


def _run(variant: str, speed: float = 1.0, kept: float = 1.0, base: float = 1.0) -> RunResult:
    """An exact translation of the pulse, with one thing about it changed."""
    case = build_case(PROBE, SEED, variant)
    q = case.forcing["q_in"].to_numpy(float)
    celerity = speed * _kinematic_celerity(q[0], case.static, variant)
    hours = np.arange(len(q), dtype=float)
    routed = np.interp(hours - case.static["reach_length_m"] / celerity / 3600.0, hours, q)
    table = case.forcing[["time"]].copy()
    table["dis"] = base * q[0] + kept * (routed - q[0])
    return RunResult(case=case, table=table, meta={}, wall_seconds=0.0)


def _score(name: str, changes: dict[str, dict] | None = None):
    params = next(c.params for c in PROBE.criteria if c.name == name)
    changes = changes or {}
    runs = {v: _run(v, **changes.get(v, {})) for v in PROBE.variants}
    return get(name)(runs, PROBE, dict(params))


def test_variants_differ_in_one_attribute_each():
    cases = {v: build_case(PROBE, SEED, v) for v in PROBE.variants}
    control = cases["baseline"]
    for name, key, factor in (("steep", "slope", 2.5), ("rough", "manning_n", 1.6)):
        assert cases[name].forcing.equals(control.forcing)
        expected = {**control.static, key: control.static[key] * factor}
        assert cases[name].static == expected


def test_exact_translation_passes_every_criterion():
    assert _score("slope_roughness_ordering").passed
    scaling = _score("slope_roughness_scaling")
    assert scaling.passed and scaling.value < 0.001
    assert get("pulse_volume")(_run("baseline"), PROBE, {}).value < 1e-6


def test_scaling_limit_is_five_percent():
    assert _score("slope_roughness_scaling", {"steep": {"speed": 1.04}}).passed
    assert not _score("slope_roughness_scaling", {"steep": {"speed": 1.06}}).passed


def test_a_uniform_speed_bias_cancels():
    """Left to momentum/wave-celerity-bounds on purpose."""
    slow = {v: {"speed": 0.85} for v in PROBE.variants}
    assert _score("slope_roughness_scaling", slow).passed


def test_ordering_needs_both_responses():
    assert not _score("slope_roughness_ordering", {"steep": {"speed": 0.7}}).passed
    assert not _score("slope_roughness_ordering", {"rough": {"speed": 1.5}}).passed


@pytest.mark.parametrize("kept, passes", [(0.96, True), (0.94, False), (1.06, False), (0.0, False)])
def test_pulse_volume(kept, passes):
    assert get("pulse_volume")(_run("rough", kept=kept), PROBE, {}).passed is passes


def test_a_small_base_flow_offset_is_not_read_as_pulse_volume():
    result = get("pulse_volume")(_run("baseline", base=1.005), PROBE, {})
    assert result.passed and result.value < 1e-6
    assert not get("pulse_volume")(_run("baseline", base=1.02), PROBE, {}).passed


def test_a_missing_pulse_fails_without_a_division():
    for name in ("slope_roughness_ordering", "slope_roughness_scaling"):
        result = _score(name, {"steep": {"kept": 0.0}})
        assert not result.passed and "no pulse" in result.message


def test_non_finite_discharge_fails():
    run = _run("baseline")
    run.table.loc[300, "dis"] = np.nan
    assert not get("pulse_volume")(run, PROBE, {}).passed


@pytest.mark.parametrize("name, tripped", [
    ("reference_fixed_celerity", {"slope_roughness_ordering", "slope_roughness_scaling"}),
    ("reference_inverted_friction", {"slope_roughness_ordering", "slope_roughness_scaling"}),
    ("reference_fixed_depth_celerity", {"slope_roughness_scaling"}),
    ("reference_pulse_leak", {"pulse_volume"}),
])
def test_broken_routers_trip_what_they_are_built_to_trip(name, tripped):
    outcome = run_probe(registry.find_model(name), PROBE, [SEED])
    assert set(outcome.failing) == tripped


@pytest.mark.parametrize("name", ["reference_bucket", "flex_lumped", "flex_topo", "sacsma_snow17"])
def test_canonical_baselines_are_not_applicable(name):
    outcome = run_probe(registry.find_model(name), PROBE, [SEED])
    assert outcome.verdict == "N/A" and outcome.reason == "INCOMPATIBLE"
