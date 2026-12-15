"""Tests for mass/soil-capacity-response and soil_capacity_response."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from hydroturing import harness, registry
from hydroturing.criteria.soil_capacity import soil_capacity_response
from hydroturing.protocol import Case, RunResult
from hydroturing.seeds import gate_seeds


@pytest.fixture(scope="module")
def probe():
    return registry.find_probe("mass/soil-capacity-response")


def _synthetic_pair(
    probe,
    *,
    cap_low: float = 100.0,
    cap_high: float = 320.0,
    d_evap_wet: float = 80.0,
    d_evap_dry: float = 60.0,
    d_mrro_wet: float = -140.0,
    d_mrro_dry: float = 0.0,
    leak_wet_mm: float = 0.0,
    leak_dry_mm: float = 0.0,
    extra_store_high_only: bool = False,
) -> dict[str, RunResult]:
    """Construct a controlled paired RunResult with exact wet/drydown accounting."""
    spinup = 10
    wet_days = 20
    dry_days = 10
    n = spinup + wet_days + dry_days
    time = pd.date_range("2001-10-01", periods=n, freq="D").strftime("%Y-%m-%d")
    pr = np.zeros(n)
    pr[: spinup + wet_days] = 10.0
    regime = np.array(["wet"] * (spinup + wet_days) + ["drydown"] * dry_days)
    forcing = pd.DataFrame({
        "time": time,
        "pr": pr,
        "tas": np.full(n, 15.0),
        "pet": np.full(n, 5.0),
        "_regime": regime,
    })

    evap_lo = np.full(n, 2.0)
    mrro_lo = np.where(pr > 0, 8.0, 0.0)
    mrso_lo = np.full(n, 150.0)
    s_lo = 150.0
    for i in range(spinup, n):
        s_lo = s_lo + pr[i] - evap_lo[i] - mrro_lo[i]
        mrso_lo[i] = s_lo

    evap_hi = evap_lo.copy()
    mrro_hi = mrro_lo.copy()
    evap_hi[spinup : spinup + wet_days] += d_evap_wet / wet_days
    evap_hi[spinup + wet_days :] += d_evap_dry / dry_days
    mrro_hi[spinup : spinup + wet_days] += d_mrro_wet / wet_days
    mrro_hi[spinup + wet_days :] += d_mrro_dry / dry_days

    # Integrate exact soil storage trajectory on high from spinup state 150 mm.
    mrso_hi = np.full(n, 150.0)
    s = 150.0
    for i in range(spinup, n):
        leak = (
            leak_wet_mm / wet_days
            if i < spinup + wet_days
            else leak_dry_mm / dry_days
        )
        s = s + pr[i] - evap_hi[i] - mrro_hi[i] - leak
        mrso_hi[i] = s

    low_table = pd.DataFrame({
        "time": time,
        "pr": pr,
        "evspsbl": evap_lo,
        "mrro": mrro_lo,
        "mrso": mrso_lo,
    })
    high_cols = {
        "time": time,
        "pr": pr,
        "evspsbl": evap_hi,
        "mrro": mrro_hi,
        "mrso": mrso_hi,
    }
    if extra_store_high_only:
        high_cols["gw"] = np.zeros(n)
    high_table = pd.DataFrame(high_cols)

    low_case = Case(
        probe_id=f"{probe.id}@capacity_low",
        seed=1,
        forcing=forcing,
        static={"soil_capacity_mm": cap_low},
        spinup_steps=spinup,
    )
    high_case = Case(
        probe_id=f"{probe.id}@capacity_high",
        seed=1,
        forcing=forcing.copy(),
        static={"soil_capacity_mm": cap_high},
        spinup_steps=spinup,
    )
    return {
        "capacity_low": RunResult(case=low_case, table=low_table, meta={"status": "ok"}, wall_seconds=0.01),
        "capacity_high": RunResult(case=high_case, table=high_table, meta={"status": "ok"}, wall_seconds=0.01),
    }


def test_generator_is_deterministic_and_drydowns_are_rainless(probe):
    low_a = harness.build_case(probe, 20261208, "capacity_low")
    low_b = harness.build_case(probe, 20261208, "capacity_low")
    high = harness.build_case(probe, 20261208, "capacity_high")

    assert low_a.forcing.equals(low_b.forcing)
    assert low_a.static == low_b.static
    assert low_a.forcing.equals(high.forcing)
    assert low_a.static["soil_capacity_mm"] == 100.0
    assert high.static["soil_capacity_mm"] == 320.0

    dry_rows = low_a.forcing["_regime"] == "drydown"
    assert int(dry_rows.sum()) == 4 * 75
    assert float(low_a.forcing.loc[dry_rows, "pr"].sum()) == 0.0


def test_balanced_seasonal_carryover_passes(probe):
    runs = _synthetic_pair(probe)
    result = soil_capacity_response(runs, probe, {"response_floor": 0.40, "dry_evap_floor": 0.15})
    assert result.passed, result.message
    assert result.diagnostics["failing_check"] is None
    assert abs(result.diagnostics["residual_mm"]) < 1e-9


def test_cancelling_wet_and_dry_errors_are_caught_by_drydown_block_closure(probe):
    # Gain 30 mm during the wet season and lose 30 mm during the drydown so
    # whole-record R_total == 0, while the drydown block balance fails.
    runs = _synthetic_pair(probe, leak_wet_mm=-30.0, leak_dry_mm=30.0)
    result = soil_capacity_response(runs, probe, {"response_floor": 0.40, "dry_evap_floor": 0.15})
    assert not result.passed
    assert abs(result.diagnostics["residual_mm"]) < 1e-9
    assert result.diagnostics["failing_check"] == "drydown_block_closure"


def test_asymmetric_store_reporting_fails(probe):
    runs = _synthetic_pair(probe, extra_store_high_only=True)
    result = soil_capacity_response(runs, probe, {})
    assert not result.passed
    assert result.diagnostics["failing_check"] == "store_mismatch"


@pytest.mark.parametrize(
    "model_name, expected_Checks",
    [
        ("reference_soil_capacity_blind", {"evaporation_response", "drydown_carryover"}),
        ("reference_soil_capacity_inverted", {"runoff_rise", "evap_fall", "evaporation_response", "drydown_carryover"}),
        ("reference_soil_capacity_leaky", {"paired_residual", "drydown_block_closure"}),
        ("reference_soil_unbuffered", {"drydown_carryover"}),
    ],
)
def test_each_negative_control_trips_its_intended_mechanism(probe, model_name, expected_Checks):
    seed = gate_seeds(probe.id, 1)[0]
    model = registry.find_model(model_name)
    report = harness.run_model(model, [probe], [seed])
    outcome = report.probes[0]
    assert outcome.verdict == "FAIL"
    # Every control in must_fail_only must pass the single-run control preconditions
    # and fail soil_capacity_response alone.
    assert outcome.failing == ["soil_capacity_response"]
    crit = next(c for c in outcome.criteria if c.name == "soil_capacity_response")
    assert crit.diagnostics["failing_check"] in expected_Checks

    if model_name == "reference_soil_unbuffered":
        # Specifically verify that reference_soil_unbuffered passes whole-record
        # paired residual, runoff direction, and total evaporation response,
        # failing ONLY on rainless drydown carryover.
        assert crit.diagnostics["residual_share"] <= 1.0
        assert crit.diagnostics["worst_drydown_residual_share"] <= 1.0
        assert crit.diagnostics["runoff_rise_share"] <= 0.05
        assert crit.diagnostics["evap_response_share"] >= 0.40
        assert crit.diagnostics["drydown_evap_response_share"] < 0.15
