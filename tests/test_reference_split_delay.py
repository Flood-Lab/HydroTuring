"""The fixed queue preserves event volume and fools a speed-only check."""

import math

import pandas as pd
import pytest

from hydroturing import harness, registry
from hydroturing.protocol import Case
from hydroturing.runner import get_runner
from hydroturing.seeds import gate_seeds


def _pulse(tmp_path, length):
    # Prescribe two known normal depths by evaluating Manning forward. This
    # checks the inverse rating independently of the adapter's implementation.
    def flow(h):
        area = 10.0 * h
        radius = area / (10.0 + 2.0 * h)
        return area * radius ** (2.0 / 3.0) * math.sqrt(0.001) / 0.03

    q0, q1 = flow(1.0), flow(2.0)
    forcing = pd.DataFrame({
        "time": pd.date_range("2003-01-01", periods=36, freq="h").strftime("%Y-%m-%dT%H:%M:%S"),
        "q_in": [q0] * 3 + [q1] + [q0] * 32,
    })
    static = dict(width_m=10.0, slope=0.001, manning_n=0.03,
                  reach_length_m=length, cross_section_shape="rectangular")
    probe = registry.find_probe("momentum/froude-similarity")
    model = registry.find_model("reference_split_delay")
    case = Case(probe.id, 1, forcing, static, spinup_steps=0, timestep="PT1H")
    run = get_runner(model).run(model, probe, case, tmp_path)
    return q0, q1, run


def test_known_normal_areas_determine_both_pulse_shares(tmp_path):
    q0, q1, run = _pulse(tmp_path, 9000.0)
    delayed = 9000.0 * (20.0 - 10.0) / (28 * 3600)
    expected = [q0] * 36
    expected[3] = q1 - delayed
    expected[31] = q0 + delayed
    assert run.table.dis.tolist() == pytest.approx(expected)
    assert run.meta["routing"]["saturated_steps"] == 0


def test_very_long_reach_never_needs_a_negative_bypass(tmp_path):
    q0, q1, run = _pulse(tmp_path, 1_000_000.0)
    expected = [q0] * 36
    expected[31] = q1
    assert run.table.dis.tolist() == pytest.approx(expected)
    assert run.meta["routing"]["saturated_steps"] == 36


@pytest.mark.parametrize("probe_id, expected_failures", [
    ("momentum/wave-celerity-bounds", set()),
    ("momentum/froude-similarity", {"froude_similarity"}),
])
def test_split_delay_separates_shape_from_speed(tmp_path, probe_id, expected_failures):
    model = registry.find_model("reference_split_delay")
    probe = registry.find_probe(probe_id)
    runner = get_runner(model)
    for seed in gate_seeds(probe.id, probe.n_seeds):
        runs = {}
        for variant in probe.variants:
            case = harness.build_case(probe, seed, variant)
            assert not harness.compatibility_issues(model, probe, case)
            run = runner.run(model, probe, case, tmp_path / str(seed) / variant)
            assert run.meta["routing"]["saturated_steps"] == 0
            runs[variant] = run
        results = harness.evaluate_criteria(runs, probe)
        assert {r.name for r in results if not r.passed} == expected_failures
