"""Unit tests and counterexamples for sensible_heat_identity."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from hydroturing.criteria import get
from hydroturing.criteria.base import FAIL, PASS
from hydroturing.protocol import Case, RunResult


def _build(
    n_days: int = 2,
    spinup_hours: int = 24,
    g_scale: float = 1.0,
    dt_amp: float = 10.0,
    error_w_m2: float | np.ndarray = 0.0,
    g_val: float = 15.0,
) -> RunResult:
    n = spinup_hours + n_days * 24
    times = pd.date_range("2000-07-01T00:00:00", periods=n, freq="h")
    hours = np.arange(n)
    tas = 20.0 + 3.0 * np.sin(2.0 * np.pi * ((hours % 24) - 8.0) / 24.0)
    ta_k = tas + 273.15
    delta_t = dt_amp * np.sin(2.0 * np.pi * ((hours % 24) - 6.0) / 24.0)
    ts = ta_k + delta_t
    g = np.full(n, g_val, dtype=float)
    hfss = g * delta_t + np.broadcast_to(error_w_m2, (n,))

    case = Case(
        probe_id="energy/sensible-heat-consistency",
        seed=1,
        forcing=pd.DataFrame({"time": times, "tas": tas}),
        static={"canopy_capacity_mm": 0.0},
        spinup_steps=spinup_hours,
        timestep="PT1H",
    )
    table = pd.DataFrame(
        {
            "time": times,
            "hfss": hfss,
            "sensible_heat_conductance": g * g_scale,
            "ts_sensible": ts,
        }
    )
    return RunResult(case, table, {}, 0.0)


def _score(run: RunResult, **params):
    return get("sensible_heat_identity")(run, None, params)


def test_exact_exchange_passes_with_zero_residual():
    res = _score(_build())
    assert res.status == PASS
    assert res.diagnostics["max_abs_residual_w_m2"] < 1e-10
    assert res.diagnostics["excitation_passed"] is True
    assert len(res.diagnostics["cycle_peaks_w_m2"]) == 2


@pytest.mark.parametrize("g_scale", [0.5, 2.0])
def test_scaled_conductance_fails(g_scale):
    res = _score(_build(g_scale=g_scale))
    assert res.status == FAIL
    assert res.diagnostics["violating_steps"] > 0


def test_zero_exchange_fails_excitation_even_with_zero_residual():
    res = _score(_build(dt_amp=0.0))
    assert res.status == FAIL
    assert res.diagnostics["violating_steps"] == 0
    assert res.diagnostics["excitation_passed"] is False


def test_single_unexcited_day_fails():
    run = _build(n_days=2, spinup_hours=24)
    # Collapse second scored day to zero temperature difference
    idx = slice(48, 72)
    run.table.loc[idx, "ts_sensible"] = run.case.forcing.loc[idx, "tas"] + 273.15
    run.table.loc[idx, "hfss"] = 0.0
    res = _score(run)
    assert res.status == FAIL
    assert res.diagnostics["excitation_passed"] is False


def test_allowance_boundary_relative_and_floor():
    # At peak |expected| = 150 W m-2, 5% allowance is 7.5 W m-2; at zero flux floor is 2.0 W m-2.
    assert _score(_build(error_w_m2=1.9)).status == PASS
    assert _score(_build(error_w_m2=2.1)).status == FAIL


def test_non_positive_kelvin_and_negative_conductance_fail():
    r1 = _build()
    r1.table.loc[30, "ts_sensible"] = 0.0
    assert _score(r1).status == FAIL

    r2 = _build()
    r2.table.loc[30, "sensible_heat_conductance"] = -1.0
    assert _score(r2).status == FAIL


def test_non_finite_values_fail():
    r = _build()
    r.table.loc[30, "hfss"] = np.nan
    assert _score(r).status == FAIL
