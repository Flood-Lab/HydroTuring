"""Judge the new transient response against independent interval fixtures."""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from hydroturing import registry
from hydroturing.criteria import CRITERIA, CriterionIncompatibleError
from hydroturing.harness import build_case, evaluate_criteria
from hydroturing.protocol import RunResult

PROBE_ID = "mass/aquifer-conductance-response"


def runs_for(seed=42, modifier=lambda v, tau: tau):
    probe = registry.find_probe(PROBE_ID)
    runs = {}
    for variant in probe.variants:
        case = build_case(probe, seed, variant)
        s = case.static
        i = case.spinup_steps
        B = 1000 * s["aquifer_storage_coefficient"] * (case.forcing.sw_stage_m.iloc[i] - s["aquifer_initial_head_m"])
        tau = s["area_km2"] * 1e6 * s["aquifer_storage_coefficient"] / s["river_conductance_m2_per_day"]
        elapsed = np.arange(1, len(case.forcing) - i + 1) * case.dt_days
        inv = 3000.0 + np.r_[np.zeros(i), B * (-np.expm1(-elapsed / modifier(variant, tau)))]
        flow = np.diff(inv, prepend=inv[0]) / case.dt_days
        table = pd.DataFrame({"time": case.forcing.time, "gw": inv, "gw_sw_exchange": flow,
                              "gw_to_sw": np.minimum(flow, 0), "sw_to_gw": np.maximum(flow, 0)})
        runs[variant] = RunResult(case, table, {}, 0.0)
    return probe, runs


def score(probe, runs):
    return CRITERIA["aquifer_conductance_response"](runs, probe, {"rel_tol": 0.05})


@pytest.mark.parametrize("seed", range(5))
def test_six_matched_variants_are_reproducible(seed):
    probe, runs = runs_for(seed)
    for variant, run in runs.items():
        again = build_case(probe, seed, variant)
        assert again.static == run.case.static
        assert again.forcing.to_csv(index=False) == run.case.forcing.to_csv(index=False)
    assert len(runs) == 6
    assert score(probe, runs).passed


@pytest.mark.parametrize("modifier", [lambda v, tau: 2*tau, lambda v, tau: 60.0])
def test_conservative_wrong_rates_fail_only_target(modifier):
    probe, runs = runs_for(modifier=modifier)
    results = evaluate_criteria(runs, probe)
    assert [c.name for c in results if not c.passed] == ["aquifer_conductance_response"]


def test_single_bad_arm_cannot_be_averaged_away():
    probe, runs = runs_for(modifier=lambda v, tau: 2*tau if v == "half_lowered" else tau)
    result = score(probe, runs)
    assert not result.passed
    assert result.diagnostics["variants"]["half_lowered"]["max_normalized_error"] > 0.24


def test_storage_tamper_without_exchange_fails():
    probe, runs = runs_for()
    runs["base_raised"].table.loc[30, "gw"] += 0.1
    assert not score(probe, runs).passed


@pytest.mark.parametrize("column", ["gw_sw_exchange", "gw_to_sw", "sw_to_gw"])
@pytest.mark.parametrize("step", [0, 1])
@pytest.mark.parametrize("sign", [-1, 1])
def test_spinup_rejects_any_nonzero_reported_exchange(column, step, sign):
    probe, runs = runs_for()
    run = runs["double_lowered"]
    # The equilibrium storage and all other reported exchange fields remain
    # unchanged. A single active channel must independently invalidate spinup.
    run.table.loc[step, column] = sign * 0.002 / run.case.dt_days
    result = score(probe, runs)
    assert not result.passed
    assert "inconsistent equilibrium spinup" in result.message


def test_spinup_accepts_roundoff_below_existing_tolerance():
    probe, runs = runs_for()
    run = runs["base_raised"]
    run.table.loc[:1, "gw_sw_exchange"] = [0.0005, -0.0005]
    assert score(probe, runs).passed


def test_spinup_exchange_cannot_cancel_across_intervals():
    probe, runs = runs_for()
    run = runs["half_raised"]
    run.table.loc[:1, "gw_sw_exchange"] = [0.002, -0.002]
    result = score(probe, runs)
    assert not result.passed
    assert "inconsistent equilibrium spinup" in result.message


def test_nonfinite_results_fail():
    probe, runs = runs_for()
    runs["double_lowered"].table.loc[30, "gw"] = float("nan")
    assert not score(probe, runs).passed


@pytest.mark.parametrize("value", [float("nan"), float("inf"), float("-inf")])
@pytest.mark.parametrize("column", ["gw_to_sw", "sw_to_gw"])
@pytest.mark.parametrize("step, criterion", [
    (0, "aquifer_conductance_response"),
    (1, "aquifer_conductance_response"),
    (2, "exchange_components"),
    (30, "exchange_components"),
])
def test_a_bad_component_fails_the_criterion_that_reads_it(step, criterion, column, value):
    """The two spinup rows are this criterion's to check, the scored rows the other's."""
    probe, runs = runs_for()
    assert runs["double_lowered"].case.spinup_steps == 2
    runs["double_lowered"].table.loc[step, column] = value
    assert [c.name for c in evaluate_criteria(runs, probe) if not c.passed] == [criterion]


def test_additional_boundary_is_out_of_scope():
    probe, runs = runs_for()
    runs["base_raised"].table["gw_boundary"] = 0.01
    with pytest.raises(CriterionIncompatibleError):
        score(probe, runs)


def test_rejects_unmatched_or_truncated_inputs():
    probe, runs = runs_for()
    runs["base_lowered"].case.static["river_conductance_m2_per_day"] *= 1.01
    with pytest.raises(ValueError, match="conductance"):
        score(probe, runs)
    probe, runs = runs_for()
    del runs["base_lowered"]
    with pytest.raises(ValueError, match="six"):
        score(probe, runs)


def test_distributed_model_must_opt_in_to_well_mixed_geometry():
    probe = registry.find_probe(PROBE_ID)
    from hydroturing.harness import compatibility_issues
    model = registry.find_model("modflow6")
    assert not compatibility_issues(model, probe)
    from dataclasses import replace
    old_model = replace(model, uses_static=tuple(x for x in model.uses_static if x != "aquifer_well_mixed"))
    assert any("aquifer_well_mixed" in issue for issue in compatibility_issues(old_model, probe))
