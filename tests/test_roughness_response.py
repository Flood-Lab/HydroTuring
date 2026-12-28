"""Roughness response: paired static channel-roughness counterfactual tests."""

import pytest

from hydroturing import registry
from hydroturing.criteria import is_paired
from hydroturing.harness import run_probe
from hydroturing.seeds import gate_seeds

PROBE = "momentum/roughness-response"
POSITIVE = ("reference_bucket", "flex_lumped", "flex_topo", "sacsma_snow17",
            "reference_uniform_flow", "reference_saint_venant")
NEGATIVE = ("reference_fixed_roughness",)


def _probe():
    return registry.find_probe(PROBE)


def test_the_criterion_is_paired():
    assert is_paired("roughness_response")


def test_the_probe_declares_two_roughnesses():
    probe = _probe()
    assert probe.variants == ("smooth", "rough")
    assert [c.name for c in probe.criteria] == ["roughness_response"]


@pytest.mark.parametrize("model", POSITIVE)
def test_positive_references_respond_and_close(model):
    outcome = run_probe(registry.find_model(model), _probe(),
                        gate_seeds(PROBE, 1))
    assert outcome.verdict == "PASS", outcome.failing


@pytest.mark.parametrize("model", NEGATIVE)
def test_fixed_roughness_fails(model):
    outcome = run_probe(registry.find_model(model), _probe(),
                        gate_seeds(PROBE, 1))
    assert outcome.verdict == "FAIL"
    assert "roughness_response" in outcome.failing


def test_the_negative_control_is_roughness_blind():
    outcome = run_probe(registry.find_model("reference_fixed_roughness"),
                        _probe(), gate_seeds(PROBE, 1))
    diagnostics = outcome.criteria[0].diagnostics
    assert diagnostics["worst_ratio_rel_err"] > 0.4
    assert all(p["r_obs"] == pytest.approx(1.0) for p in diagnostics["plateaus"].values())
