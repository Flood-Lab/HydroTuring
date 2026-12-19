"""An energy budget is scored with signed net radiation, never with |rn|.

`closure` once offered a `sum_abs_rn` denominator that put |rn| into the
budget itself as well as into the denominator. Night-time radiation is
negative, so a surface whose heat fluxes account for net radiation exactly,
on every step, failed by twice the night-time radiation. These tests build
that surface and hold the suite to the signed budget. The last ones hold
`regime_transfer` to the same denominators and declared sources as `closure`.
"""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from hydroturing.criteria import get
from hydroturing.criteria.base import PASS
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


def test_regime_transfer_lists_only_the_denominator_it_accepts():
    # It refuses sum_inflow, so offering it in the list would send an author
    # straight into the next refusal.
    with pytest.raises(ValueError) as caught:
        get("regime_transfer")(exact_surface(), PROBE, {"denominator": "sum_rn"})
    assert "['sum_pr']" in str(caught.value)
    assert "sum_inflow" not in str(caught.value)


def test_regime_transfer_refuses_sum_inflow_until_it_converts_by_area():
    # closure turns q_in (m3/s) into catchment depth with area_km2; without
    # that, 1 m3/s through 100 km2 balanced by 0.864 mm/day out reads 13.6 %.
    with pytest.raises(ValueError, match="area_km2"):
        get("regime_transfer")(exact_surface(), PROBE, {"denominator": "sum_inflow"})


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
