"""An energy budget is scored with signed net radiation, never with |rn|.

`closure` once offered a `sum_abs_rn` denominator that put |rn| into the
budget itself as well as into the denominator. Night-time radiation is
negative, so a surface whose heat fluxes account for net radiation exactly,
on every step, failed by twice the night-time radiation. These tests build
that surface and hold the suite to the signed budget.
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


@pytest.mark.parametrize("name", ["closure", "regime_transfer"])
def test_an_unknown_denominator_lists_the_ones_there_are(name):
    with pytest.raises(ValueError, match="sum_inflow"):
        get(name)(exact_surface(), PROBE, {"denominator": "sum_rn"})


def test_regime_transfer_refuses_sum_inflow_until_it_converts_by_area():
    # closure turns q_in (m3/s) into catchment depth with area_km2; without
    # that, 1 m3/s through 100 km2 balanced by 0.864 mm/day out reads 13.6 %.
    with pytest.raises(ValueError, match="area_km2"):
        get("regime_transfer")(exact_surface(), PROBE, {"denominator": "sum_inflow"})
