"""Unit tests and adversarial checks independent of the finite-volume solution."""

import json

import numpy as np
import pytest

from hydroturing import harness, registry
from hydroturing.protocol import RunResult
from hydroturing.seeds import gate_seeds

P = registry.find_probe("momentum/froude-similarity")


def pair(seed=42, lag=2):
    result = {}
    for arm, scale in (("base", 1), ("scaled", 2)):
        c = harness.build_case(P, seed, arm)
        table = c.forcing[["time"]].copy()
        table["dis"] = c.forcing.q_in.shift(scale * lag, fill_value=c.forcing.q_in.iloc[0])
        result[arm] = RunResult(c, table, {}, 0.)
    return result


def check(runs):
    result = harness.evaluate_criteria(runs, P)
    return tuple(x.passed for x in result)


@pytest.mark.parametrize("seed", gate_seeds(P.id, 3) + [0, 17, 42, 2**31 - 1])
def test_regeneration_and_scaling(seed):
    a, b = pair(seed), pair(seed)
    for k in a:
        assert a[k].case.forcing.to_csv(index=False) == b[k].case.forcing.to_csv(index=False)
        assert json.dumps(a[k].case.static) == json.dumps(b[k].case.static)
        assert len(a[k].table) == P.n_steps_for(k) == 720
    assert check(a) == (True, True)  # an admitted blind spot: scale-covariant delay
    x = a["base"].case.forcing.q_in.to_numpy()[480:600]
    y = a["scaled"].case.forcing.q_in.to_numpy()[480:]
    np.testing.assert_array_equal(y, 32. * np.repeat(x, 2))


def test_passthrough_fails_resolution_even_when_scaling_is_perfect():
    assert check(pair(lag=0)) == (False, True)


def test_flat_hydrograph_cannot_pass():
    runs = pair()
    for run in runs.values():
        run.table["dis"] = run.table.dis.iloc[0]
    assert check(runs) == (False, True)


def test_fixed_clock_breaks_trajectory_only():
    runs = pair()
    s = runs["scaled"].table
    s["dis"] = s.dis.shift(-2, fill_value=s.dis.iloc[0])
    assert check(runs) == (True, False)


def test_same_volume_and_centroid_do_not_imply_same_wave():
    runs = pair(lag=12)
    s = runs["scaled"].table
    y = s.dis.copy()
    s["dis"] = .5 * (y.shift(20, fill_value=y.iloc[0]) + y.shift(-20, fill_value=y.iloc[0]))
    assert check(runs) == (True, False)
    a, b = y.to_numpy() - y.iloc[0], s.dis.to_numpy() - y.iloc[0]
    np.testing.assert_allclose([a.sum(), a @ np.arange(len(a))],
                               [b.sum(), b @ np.arange(len(b))])


def test_aggregation_uses_interval_mean():
    runs = pair()
    s = runs["scaled"].table
    s.loc[540:541, "dis"] += [100., -100.]
    assert check(runs) == (True, True)


@pytest.mark.parametrize("bad", [np.nan, np.inf, -np.inf])
def test_invalid_output(bad):
    runs = pair()
    runs["scaled"].table.loc[503, "dis"] = bad
    assert check(runs) == (False, False)


def test_tail_guard_includes_unused_padding():
    runs = pair()
    runs["base"].table.loc[711, "dis"] += 40.
    assert check(runs) == (False, True)


def test_baseline_and_volume_guards():
    runs = pair()
    for run in runs.values():
        run.table["dis"] += .02 * run.table.dis.iloc[0]
    assert check(runs) == (False, True)
    runs = pair()
    for run in runs.values():
        run.table["dis"] = .9 * run.table.dis + .1 * run.table.dis.iloc[0]
    assert check(runs) == (False, True)


def test_input_corruption_is_configuration_error():
    runs = pair()
    runs["scaled"].case.static["manning_n"] *= .95
    with pytest.raises(ValueError, match="manning_n"):
        check(runs)
    runs = pair()
    runs["scaled"].case.forcing.loc[540, "q_in"] *= 1.1
    with pytest.raises(ValueError, match="dilation"):
        check(runs)
    runs = pair()
    for r in runs.values():
        r.case.forcing["q_in"] = r.case.forcing.q_in.iloc[0]
    with pytest.raises(ValueError, match="positive event"):
        check(runs)


def test_volume_normalization_uses_external_input():
    runs = pair()
    results = harness.evaluate_criteria(runs, P)
    d = results[1].diagnostics["denominator_m3"]
    runs["scaled"].table.loc[550,  "dis"] += 64.
    score = harness.evaluate_criteria(runs, P)[1]
    assert score.value == pytest.approx(3600. / d)


def test_real_manifest_preconditions():
    c = pair()["base"].case
    for name in ["reference_saint_venant", "reference_fixed_celerity", "reference_split_delay", "rvic", "wflow_sbm", "mizuroute"]:
        m = registry.find_model(name)
        assert not m.missing_for(P) and not harness.compatibility_issues(m, P, c)
    for name in ["reference_bucket", "flex_lumped", "flex_topo", "sacsma_snow17"]:
        assert harness.compatibility_issues(registry.find_model(name), P, c)


@pytest.mark.parametrize("arm", ["base", "scaled"])
def test_missing_variant_is_a_case_error(arm):
    runs = pair()
    del runs[arm]
    with pytest.raises(ValueError, match="base and scaled"):
        check(runs)


def test_geometry_clock_and_external_volume():
    for seed in gate_seeds(P.id, 3) + [17, 91, 104729]:
        runs = pair(seed)
        base, large = (runs[k].case for k in ("base", "scaled"))
        assert base.static["reach_length_m"] % 80 == 0
        for key, scale in (("width_m", 4), ("reach_length_m", 4),
                           ("manning_n", 4 ** (1 / 6)), ("slope", 1), ("area_km2", 16)):
            assert large.static[key] == pytest.approx(scale * base.static[key])
        x = base.forcing.q_in.to_numpy()
        np.testing.assert_array_equal(x[:492], x[0])
        np.testing.assert_array_equal(x[600:], x[0])
        d = (x - x[0]).sum() * 3600
        assert 453600 <= d <= 1723680
        response, shape = harness.evaluate_criteria(runs, P)
        assert response.diagnostics["scaled"]["input_excess_m3"] == pytest.approx(64 * d)
        assert shape.diagnostics["denominator_m3"] == pytest.approx(d)


@pytest.mark.parametrize("column", ["pr", "pet"])
def test_uncontrolled_flux_is_a_case_error(column):
    runs = pair()
    runs["base"].case.forcing.loc[511, column] = 1.
    with pytest.raises(ValueError, match="precipitation or PET"):
        check(runs)


def test_negative_flow_is_a_physical_failure():
    runs = pair()
    runs["base"].table.loc[580, "dis"] = -0.01
    response, _ = harness.evaluate_criteria(runs, P)
    assert not response.passed
    assert "base/negative" in response.message


def test_threshold_is_on_external_volume():
    for fraction, expected in ((0.04999, True), (0.05001, False)):
        runs = pair()
        table = runs["scaled"].table
        delta = table["dis"] - table["dis"].iloc[0]
        shift = fraction * delta.sum() / 2
        table.loc[550:559, "dis"] += shift / 10
        table.loc[570:579, "dis"] -= shift / 10
        response, shape = harness.evaluate_criteria(runs, P)
        assert response.passed
        assert shape.value == pytest.approx(fraction)
        assert shape.passed == expected
