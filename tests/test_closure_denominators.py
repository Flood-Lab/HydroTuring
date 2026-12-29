"""An energy budget is scored with signed net radiation, never with |rn|.

`closure` once offered a `sum_abs_rn` denominator that put |rn| into the
budget itself as well as into the denominator. Night-time radiation is
negative, so a surface whose heat fluxes account for net radiation exactly,
on every step, failed by twice the night-time radiation. These tests build
that surface and hold the suite to the signed budget. The last ones hold
`regime_transfer` to the same denominators, the same conversion of routed
inflow and routed outflow to catchment depth, the same refusal of missing
inflow, and the same declared sources as `closure`, and check that a hole in
the budget a model reports fails it rather than switching the comparison off.
"""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from hydroturing.criteria import get
from hydroturing.criteria.base import FAIL, PASS
from hydroturing.protocol import Case, RunResult

SPINUP = 24
N = 24 * 40


def exact_surface(leak: float = 0.0) -> RunResult:
    """Hourly days whose net radiation is negative at night, and whose
    latent, sensible and ground fluxes add up to it exactly, less `leak`."""
    hour = np.arange(N) % 24
    rn = 400.0 * np.maximum(np.sin(2.0 * np.pi * (hour - 6) / 24.0), 0.0) - 60.0
    hfls = 0.6 * rn
    hfss = 0.3 * rn
    hfg = rn - hfls - hfss - leak * np.abs(rn)
    time = pd.date_range("2001-01-01", periods=N, freq="h")
    forcing = pd.DataFrame({"time": time, "pr": np.zeros(N), "rn": rn})
    table = pd.DataFrame(
        {"time": time, "pr": np.zeros(N), "hfls": hfls, "hfss": hfss, "hfg": hfg}
    )
    case = Case(
        probe_id="t", seed=1, forcing=forcing, static={},
        spinup_steps=SPINUP, timestep="PT1H",
    )
    return RunResult(case=case, table=table, meta={}, wall_seconds=0.0)


PROBE = SimpleNamespace(requires_states=())
ENERGY = {"driver": "rn", "sinks": ["hfls", "hfss", "hfg"], "threshold": 0.05}


def test_the_surface_has_negative_nights():
    rn = exact_surface().case.forcing["rn"].to_numpy()[SPINUP:]
    assert (rn < 0).mean() > 0.5


def test_an_exactly_closed_energy_budget_passes():
    r = get("energy_closure")(exact_surface(), PROBE, ENERGY)
    assert r.status == PASS, r.message
    assert r.value < 1e-12


def test_a_leaking_energy_budget_still_fails():
    r = get("energy_closure")(exact_surface(leak=0.10), PROBE, ENERGY)
    assert r.status != PASS, r.message
    assert r.value == pytest.approx(0.10, rel=1e-9)


@pytest.mark.parametrize("name", ["closure", "regime_transfer"])
def test_sum_abs_rn_is_refused_and_points_to_energy_closure(name):
    params = {"denominator": "sum_abs_rn", "sinks": ["hfls", "hfss", "hfg"]}
    with pytest.raises(ValueError, match="energy_closure"):
        get(name)(exact_surface(), PROBE, params)


def test_an_unknown_denominator_lists_the_ones_there_are():
    with pytest.raises(ValueError, match="sum_inflow"):
        get("closure")(exact_surface(), PROBE, {"denominator": "sum_rn"})


def test_regime_transfer_lists_the_denominators_it_accepts():
    with pytest.raises(ValueError) as caught:
        get("regime_transfer")(exact_surface(), PROBE, {"denominator": "sum_rn"})
    assert "['sum_inflow', 'sum_pr']" in str(caught.value)


AREA_KM2 = 100.0


def routed_stretches(
    leak: float = 0.0, static: dict | None = None, outflow: str = "mrro"
) -> RunResult:
    """A river reach fed 1 m3/s, then 3 m3/s out of range, through a 100 km2
    catchment. 1 m3/s over 100 km2 is 0.864 mm/day, so a reach that passes
    its inflow on, less `leak`, reports that much runoff and holds a steady
    channel store. With `outflow="dis"` it reports the same water as a
    discharge in m3/s, as mizuRoute and RVIC do, and no runoff at all."""
    n_spin, n = 10, 200
    q_in = np.where(np.arange(n) < 150, 1.0, 3.0)
    passed = q_in * (1.0 - leak)
    out = passed if outflow == "dis" else passed * 86.4 / AREA_KM2
    time = pd.date_range("2001-01-01", periods=n, freq="D")
    regime = ["ordinary"] * 150 + ["anomaly"] * 50
    forcing = pd.DataFrame(
        {"time": time, "pr": np.zeros(n), "q_in": q_in, "_regime": regime}
    )
    table = pd.DataFrame(
        {"time": time, "pr": np.zeros(n), outflow: out, "channel": np.full(n, 5.0)}
    )
    case = Case(
        probe_id="t", seed=1, forcing=forcing,
        static={"area_km2": AREA_KM2} if static is None else static,
        spinup_steps=n_spin, timestep="PT1D",
    )
    return RunResult(case=case, table=table, meta={}, wall_seconds=0.0)


ROUTED = SimpleNamespace(requires_states=("channel",))
ROUTING = {"denominator": "sum_inflow", "sinks": ["mrro"]}


def routing_params(name: str, **override) -> dict:
    params = {**ROUTING, **override}
    if name == "regime_transfer":
        params.update(reference="ordinary", extrapolation="anomaly")
    return params


@pytest.mark.parametrize("outflow", ["mrro", "dis"])
@pytest.mark.parametrize("name", ["closure", "regime_transfer"])
def test_a_balanced_routing_budget_closes_in_both_criteria(name, outflow):
    # Read in raw m3/s against mm/day of runoff, this budget shows a residual
    # of 1 - 0.864 = 13.6 %; with the outflow reported as dis in raw m3/s and
    # the inflow converted, 15.7 %. Spread over the area, both close.
    run = routed_stretches(outflow=outflow)
    r = get(name)(run, ROUTED, routing_params(name, sinks=[outflow]))
    assert r.status == PASS, r.message
    assert r.value < 1e-12
    if name == "regime_transfer":
        # The in-range stretch is converted too, not only the one scored.
        assert r.diagnostics["reference_relative"] < 1e-12


@pytest.mark.parametrize("outflow", ["mrro", "dis"])
@pytest.mark.parametrize("name", ["closure", "regime_transfer"])
def test_a_leaking_routing_budget_still_fails_in_both_criteria(name, outflow):
    # A dis left in raw m3/s would pass this 10 % loss at 4.2 %.
    run = routed_stretches(leak=0.10, outflow=outflow)
    r = get(name)(run, ROUTED, routing_params(name, sinks=[outflow]))
    assert r.status != PASS, r.message
    assert r.value == pytest.approx(0.10, rel=1e-9)


@pytest.mark.parametrize("name", ["closure", "regime_transfer"])
@pytest.mark.parametrize("static", [{}, {"area_km2": 0.0}, {"area_km2": float("nan")}])
def test_a_dis_sink_without_a_positive_area_is_refused(name, static):
    run = routed_stretches(static=static, outflow="dis")
    params = routing_params(name, denominator="sum_pr", sinks=["dis"])
    with pytest.raises(ValueError, match=f"{name} sink 'dis'.*area_km2"):
        get(name)(run, ROUTED, params)


@pytest.mark.parametrize("value", [float("nan"), float("inf")])
@pytest.mark.parametrize("row", [50, 170], ids=["reference", "extrapolation"])
@pytest.mark.parametrize("name", ["closure", "regime_transfer"])
def test_non_finite_inflow_is_refused_before_scoring(name, row, value):
    # Left in, a missing value decides regime_transfer's verdict either way: in
    # the out-of-range stretch it compares false against every limit and passes,
    # and in the reference stretch it zeroes the reference error, so the
    # degradation limit falls from 3 % to 0.5 % and this honest 1 % error fails.
    run = routed_stretches(leak=0.01)
    run.case.forcing.loc[row, "q_in"] = value
    with pytest.raises(ValueError, match=f"{name} denominator 'sum_inflow' has 1 non-finite 'q_in'"):
        get(name)(run, ROUTED, routing_params(name))


def lossy_when_high(outflow: str = "mrro") -> RunResult:
    """A reach that closes at ordinary flow and loses 1 % of it at high flow."""
    run = routed_stretches(outflow=outflow)
    run.table.loc[150:, outflow] *= 0.99
    return run


@pytest.mark.parametrize("gwex", [None, 0.0], ids=["left out", "all zero"])
@pytest.mark.parametrize("outflow", ["mrro", "dis"])
def test_a_loss_confined_to_the_high_flow_stretch_fails(outflow, gwex):
    run = lossy_when_high(outflow)
    if gwex is not None:
        run.table["gwex"] = gwex
    r = get("regime_transfer")(
        run, ROUTED, routing_params("regime_transfer", sinks=[outflow])
    )
    assert r.status == FAIL
    assert r.value == pytest.approx(0.01, rel=1e-9)
    assert r.threshold == pytest.approx(0.005)


@pytest.mark.parametrize("value", [float("nan"), float("inf")])
@pytest.mark.parametrize("row", [50, 170], ids=["reference", "extrapolation"])
@pytest.mark.parametrize("outflow", ["mrro", "dis"])
@pytest.mark.parametrize("name", ["closure", "regime_transfer"])
def test_a_hole_in_a_declared_exchange_fails(name, outflow, row, value):
    # gwex is optional, so the harness does not check it. A blank in the
    # reference stretch once made regime_transfer's 0.5 % limit NaN and passed
    # this 1 % loss, and one in the high-flow stretch passed with a NaN score.
    run = lossy_when_high(outflow)
    run.table["gwex"] = 0.0
    run.table.loc[row, "gwex"] = value
    r = get(name)(run, ROUTED, routing_params(name, sinks=[outflow]))
    assert r.status == FAIL, r.message
    if name == "regime_transfer":
        day = run.table["time"].iloc[row]
        assert r.value is None
        assert f"'gwex' (1, the first on {day})" in r.message


@pytest.mark.parametrize("value", [float("nan"), float("inf")])
@pytest.mark.parametrize("var, row", [
    ("gw", 9),        # the state carried in from the spinup
    ("gw", 60),       # inside a stretch, where the budget does not read it
    ("gw", 149),      # the end of one stretch and the start of the next
    ("gw", 199),      # the end of the record
    ("channel", 149),
    ("mrro", 50),
])
def test_a_hole_in_a_store_or_a_sink_fails_regime_transfer(var, row, value):
    run = lossy_when_high()
    if var not in run.table:
        run.table[var] = 0.0
    run.table.loc[row, var] = value
    r = get("regime_transfer")(run, ROUTED, routing_params("regime_transfer"))
    assert r.status == FAIL, r.message
    assert r.value is None
    assert f"'{var}'" in r.message
    assert ("end of the spinup" in r.message) == (row == 9)


def test_a_hole_in_a_store_just_before_the_high_flow_stretch_fails():
    # The stretch the blank sits in is not scored, so both residuals stay finite,
    # but storage_at reads the blank as an empty store. Sized to the 10 % loss,
    # that store hides it exactly, and only a check of the column can see it.
    run = routed_stretches()
    run.case.forcing.loc[140:149, "_regime"] = "unscored"
    run.table.loc[150:, "mrro"] *= 0.90
    run.table["gw"] = 0.10 * 3.0 * 0.864 * 50
    params = routing_params("regime_transfer")
    whole = get("regime_transfer")(run, ROUTED, params)
    assert whole.status == FAIL
    assert whole.value == pytest.approx(0.10, rel=1e-9)
    run.table.loc[149, "gw"] = float("nan")
    r = get("regime_transfer")(run, ROUTED, params)
    assert r.status == FAIL, r.message
    assert "'gw'" in r.message


def test_a_hole_in_the_spinup_before_its_last_row_is_not_scored():
    run = routed_stretches()
    run.table["gwex"] = 0.0
    run.table.loc[5, "gwex"] = float("nan")
    r = get("regime_transfer")(run, ROUTED, routing_params("regime_transfer"))
    assert r.status == PASS, r.message


def test_terms_that_overflow_when_summed_fail_regime_transfer():
    # Each value is finite, but the sums are infinite on both sides and their
    # difference is NaN.
    run = lossy_when_high()
    run.table["gwex"] = 0.0
    run.table.loc[[50, 51], ["gwex", "mrro"]] = 1.5e308
    with np.errstate(over="ignore", invalid="ignore"):
        r = get("regime_transfer")(run, ROUTED, routing_params("regime_transfer"))
    assert r.status == FAIL, r.message
    assert "overflow" in r.message


@pytest.mark.parametrize("name", ["closure", "regime_transfer"])
@pytest.mark.parametrize("static", [{}, {"area_km2": 0.0}, {"area_km2": float("nan")}])
def test_sum_inflow_without_a_positive_area_is_refused(name, static):
    with pytest.raises(ValueError, match=f"{name} denominator 'sum_inflow'.*area_km2"):
        get(name)(routed_stretches(static=static), ROUTED, routing_params(name))


def stretches_with_exchange(gwex: float, declared: bool = True) -> RunResult:
    """Daily rain balanced exactly by runoff, evaporation and an exchange with
    the outside, over an ordinary stretch and an anomalous one."""
    n_spin, n = 10, 200
    pr = np.where(np.arange(n) < 150, 5.0, 40.0)
    mrro = 0.4 * pr + gwex
    evspsbl = pr + gwex - mrro
    time = pd.date_range("2001-01-01", periods=n, freq="D")
    regime = ["ordinary"] * 150 + ["anomaly"] * 50
    forcing = pd.DataFrame({"time": time, "pr": pr, "_regime": regime})
    table = pd.DataFrame(
        {"time": time, "pr": pr, "mrro": mrro, "evspsbl": evspsbl,
         "mrso": np.full(n, 100.0)}
    )
    if declared:
        table["gwex"] = gwex
    case = Case(
        probe_id="t", seed=1, forcing=forcing, static={},
        spinup_steps=n_spin, timestep="PT1D",
    )
    return RunResult(case=case, table=table, meta={}, wall_seconds=0.0)


REGIMES = {"reference": "ordinary", "extrapolation": "anomaly"}


@pytest.mark.parametrize("name", ["closure", "regime_transfer"])
def test_a_declared_exchange_closes_the_budget_in_both_criteria(name):
    run = stretches_with_exchange(gwex=0.2)
    params = REGIMES if name == "regime_transfer" else {}
    r = get(name)(run, SimpleNamespace(requires_states=("mrso",)), params)
    assert r.status == PASS, r.message
    assert r.value < 1e-12


def test_regime_transfer_still_sees_an_undeclared_exchange():
    run = stretches_with_exchange(gwex=0.2, declared=False)
    r = get("regime_transfer")(run, SimpleNamespace(requires_states=("mrso",)), REGIMES)
    assert r.value == pytest.approx(0.2 / 40.0, rel=1e-9)
