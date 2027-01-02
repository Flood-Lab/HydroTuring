"""The same named reaches must agree even when both budgets close."""

from copy import deepcopy

import pandas as pd
import pytest

from hydroturing import registry
from hydroturing.criteria.routing import routing_reach_order_invariance
from hydroturing.harness import build_case, evaluate_criteria
from hydroturing.protocol import Case, RunResult, stage
from hydroturing.runner import get_runner
from hydroturing.seeds import gate_seeds


@pytest.fixture(scope="module")
def probe():
    return registry.find_probe("mass/reach-order-invariance")


def test_only_reach_list_changes_on_the_wire(probe, tmp_path):
    base = registry.find_probe("mass/routing-network-closure")
    seed = gate_seeds(probe.id, 1)[0]
    original = build_case(base, seed)
    model = registry.find_model("reference_network_exact")
    for variant, order in [("swapped", ["B", "A", "C"]), ("control", ["A", "B", "C"])]:
        case = build_case(probe, seed, variant)
        expected = deepcopy(original.static)
        expected["routing_network"]["reaches"] = order
        assert case.static == expected
        pd.testing.assert_frame_equal(case.forcing, original.forcing, check_exact=True)
        stage(tmp_path / variant, case, probe, model)
    for path in ("input/forcing.csv", "request.json"):
        original_bytes = (tmp_path / "control" / path).read_bytes()
        assert (tmp_path / "swapped" / path).read_bytes() == original_bytes


@pytest.mark.parametrize(
    "model_name", ["reference_network_exact", "reference_network_positional"]
)
def test_discrimination_on_each_gate_seed(probe, model_name, tmp_path):
    model = registry.find_model(model_name)
    runner = get_runner(model)
    for seed in gate_seeds(probe.id, probe.n_seeds):
        runs = {
            v: runner.run(
                model, probe, build_case(probe, seed, v), tmp_path / str(seed) / v
            )
            for v in probe.variants
        }
        *guards, paired = evaluate_criteria(runs, probe)
        assert len(guards) == 5
        for result in guards:
            assert result.passed
            assert set(result.diagnostics["variants"]) == {"control", "swapped"}
        assert paired.name == "routing_reach_order_invariance"
        if model_name == "reference_network_exact":
            assert paired.passed and paired.value == 0
        else:
            assert not paired.passed
            for reach in "ABC":
                assert paired.diagnostics["by_reach"][reach]["outflow_ratio"] > 0.05


@pytest.fixture
def pair(probe):
    # One spinup day and two scored days at 10 m3/s on each reach.
    times = ["2000-01-01", "2000-01-02", "2000-01-03"]
    runs = {}
    for variant, order in [("control", "ABC"), ("swapped", "BAC")]:
        case = Case(
            probe.id,
            1,
            pd.DataFrame({"time": times}),
            {"routing_network": {"reaches": list(order)}},
            spinup_steps=1,
        )
        table = pd.DataFrame(
            [(t, r, 10.0, 10.0, 0.0) for r in order for t in times],
            columns=["time", "reach_id", "reach_q_in", "q_out", "channel_storage"],
        )
        runs[variant] = RunResult(case, pd.DataFrame(), {}, 0.0, routing=table)
    return runs


def test_same_instant_and_nonzero_storage_in_different_row_orders(probe, pair):
    for run in pair.values():
        table = run.routing
        table.loc[table.reach_id == "A", "channel_storage"] = [0.0, 100.0, 75.0]
    other = pair["swapped"].routing
    other["time"] = other["time"] + "T00:00:00Z"
    pair["swapped"].routing = other.sort_values("time", kind="stable")
    result = routing_reach_order_invariance(pair, probe, {})
    assert result.passed and result.value == 0.0


def test_cancelling_errors_on_one_branch_and_spinup(probe, pair):
    swapped = pair["swapped"].routing
    swapped.loc[swapped.reach_id == "B", "q_out"] = [1000.0, 11.0, 9.0]
    pair["swapped"].routing = swapped.sort_values("time", kind="stable")
    result = routing_reach_order_invariance(pair, probe, {})
    assert not result.passed
    assert result.diagnostics["worst_reach"] == "B"
    assert result.value == pytest.approx(0.1)


@pytest.mark.parametrize("peak, passes", [(86400.0, True), (86401.0, False)])
def test_peak_storage_uses_one_volume_scale_and_inclusive_limit(
    probe, pair, peak, passes
):
    swapped = pair["swapped"].routing
    swapped.loc[swapped.reach_id == "A", "channel_storage"] = [1e8, peak, peak]
    result = routing_reach_order_invariance(pair, probe, {})
    assert result.passed == passes
    assert result.diagnostics["worst_metric"] == "storage_ratio"
    assert result.value == pytest.approx(peak / (20 * 86400))


def test_larger_total_is_symmetric_and_floor_is_one_cubic_metre(probe, pair):
    for run in pair.values():
        run.routing.loc[run.routing.reach_id == "B", "q_out"] = 0.0
    swapped = pair["swapped"].routing
    swapped.loc[swapped.reach_id == "A", "q_out"] *= 2
    swapped.loc[swapped.reach_id == "B", "channel_storage"] = 0.125
    reverse = {"swapped": pair["control"], "control": pair["swapped"]}
    for runs in (pair, reverse):
        result = routing_reach_order_invariance(runs, probe, {})
        assert result.value == 0.5
        assert result.diagnostics["by_reach"]["B"]["storage_ratio"] == 0.125


@pytest.mark.parametrize(
    "fault", ["missing", "duplicate", "wrong time", "nan", "inf", "overflow"]
)
def test_incomplete_or_nonfinite_data_cannot_pass(probe, pair, fault):
    table = pair["swapped"].routing
    if fault == "missing":
        pair["swapped"].routing = table.drop(index=2)
    elif fault == "duplicate":
        table.loc[2, "time"] = table.loc[1, "time"]
    elif fault == "wrong time":
        table.loc[2, "time"] = "2000-01-04"
    else:
        table.loc[2, "q_out"] = 1e308 if fault == "overflow" else float(fault)
    assert not routing_reach_order_invariance(pair, probe, {}).passed


def test_an_unchanged_order_is_not_an_experiment(probe, pair):
    pair["swapped"].case.static = deepcopy(pair["control"].case.static)
    with pytest.raises(ValueError, match="swap"):
        routing_reach_order_invariance(pair, probe, {})


def test_identical_outputs_do_not_excuse_a_broken_swapped_junction(probe, tmp_path):
    model = registry.find_model("reference_network_exact")
    runs = {
        v: get_runner(model).run(model, probe, build_case(probe, 42, v), tmp_path / v)
        for v in probe.variants
    }
    # Keep outflow and storage unchanged while reporting half the inflow to C.
    table = runs["swapped"].routing
    table.loc[table.reach_id == "C", "reach_q_in"] *= 0.5
    results = {r.name: r for r in evaluate_criteria(runs, probe)}
    assert results["routing_reach_order_invariance"].passed
    for key in ("routing_reach_closure", "routing_junction_closure"):
        assert not results[key].passed
        assert results[key].diagnostics["worst_variant"] == "swapped"
