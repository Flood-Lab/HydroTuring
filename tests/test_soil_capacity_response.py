"""Tests for mass/soil-capacity-response and soil_capacity_response."""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from hydroturing import harness, registry
from hydroturing.criteria import CRITERIA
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
    gwex_low_wet: float = 0.0,
    gwex_high_wet: float = 0.0,
    gwex_low_dry: float = 0.0,
    gwex_high_dry: float = 0.0,
    carry_store: str = "mrso",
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
    gwex_lo = np.zeros(n)
    gwex_hi = np.zeros(n)
    gwex_lo[spinup : spinup + wet_days] = gwex_low_wet / wet_days
    gwex_lo[spinup + wet_days :] = gwex_low_dry / dry_days
    gwex_hi[spinup : spinup + wet_days] = gwex_high_wet / wet_days
    gwex_hi[spinup + wet_days :] = gwex_high_dry / dry_days

    mrso_lo = np.full(n, 150.0)
    s_lo = 150.0
    for i in range(spinup, n):
        s_lo = s_lo + pr[i] + gwex_lo[i] - evap_lo[i] - mrro_lo[i]
        mrso_lo[i] = s_lo

    evap_hi = evap_lo.copy()
    mrro_hi = mrro_lo.copy()
    evap_hi[spinup : spinup + wet_days] += d_evap_wet / wet_days
    evap_hi[spinup + wet_days :] += d_evap_dry / dry_days
    mrro_hi[spinup : spinup + wet_days] += d_mrro_wet / wet_days
    mrro_hi[spinup + wet_days :] += d_mrro_dry / dry_days

    # Integrate exact storage trajectory on high from spinup state 150 mm.
    # When carry_store != "mrso", keep mrso identical to low and park the
    # differential storage trajectory in the named non-soil store instead.
    mrso_hi = mrso_lo.copy() if carry_store != "mrso" else np.full(n, 150.0)
    aux_lo = np.zeros(n)
    aux_hi = np.zeros(n)
    s_hi = 150.0
    aux = 0.0
    for i in range(spinup, n):
        leak = (
            leak_wet_mm / wet_days
            if i < spinup + wet_days
            else leak_dry_mm / dry_days
        )
        if carry_store == "mrso":
            s_hi = s_hi + pr[i] + gwex_hi[i] - evap_hi[i] - mrro_hi[i] - leak
            mrso_hi[i] = s_hi
        else:
            ds_lo = mrso_lo[i] - mrso_lo[i - 1]
            aux = aux + (pr[i] + gwex_hi[i] - evap_hi[i] - mrro_hi[i] - leak) - ds_lo
            aux_hi[i] = aux

    low_cols = {
        "time": time,
        "pr": pr,
        "evspsbl": evap_lo,
        "mrro": mrro_lo,
        "mrso": mrso_lo,
    }
    high_cols = {
        "time": time,
        "pr": pr,
        "evspsbl": evap_hi,
        "mrro": mrro_hi,
        "mrso": mrso_hi,
    }
    if carry_store != "mrso":
        low_cols[carry_store] = aux_lo
        high_cols[carry_store] = aux_hi
    if any(abs(v) > 0.0 for v in (gwex_low_wet, gwex_high_wet, gwex_low_dry, gwex_high_dry)):
        low_cols["gwex"] = gwex_lo
        high_cols["gwex"] = gwex_hi
    if extra_store_high_only:
        high_cols["gw"] = np.zeros(n)

    low_table = pd.DataFrame(low_cols)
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

    # Pre-drydown wet spell adds 30 mm at 15, 10, and 5 days before each drydown.
    doy = np.arange(len(low_a.forcing)) % 365
    for back in (15, 10, 5):
        pulse_rows = doy == (290 - back)
        assert int(pulse_rows.sum()) == 4
        assert (low_a.forcing.loc[pulse_rows, "pr"] >= 30.0 - 1e-6).all()


def test_balanced_seasonal_carryover_passes(probe):
    runs = _synthetic_pair(probe)
    result = soil_capacity_response(runs, probe, {"response_floor": 0.40, "dry_evap_floor": 0.15})
    assert result.passed, result.message
    assert result.diagnostics["failing_check"] is None
    assert abs(result.diagnostics["residual_mm"]) < 1e-9


def test_a_case_without_a_spinup_row_is_an_error_not_a_violation(probe):
    """#200. No store has a value before the first scored interval then. That is
    the probe's fault, so it must raise, which scores as ERROR and not as a
    violation."""
    runs = {
        name: replace(
            run,
            case=replace(run.case, forcing=run.case.after_spinup(run.case.forcing), spinup_steps=0),
            table=run.case.after_spinup(run.table),
        )
        for name, run in _synthetic_pair(probe).items()
    }
    with pytest.raises(ValueError, match="no state before the first scored interval"):
        soil_capacity_response(runs, probe, {})


@pytest.mark.parametrize("variant", ["low", "high"])
def test_a_blank_opening_store_fails_the_variant_it_is_in(probe, variant):
    """It stands in the last spinup row, outside the scored series."""
    runs = _synthetic_pair(probe)
    run = runs[f"capacity_{variant}"]
    run.table.loc[run.case.spinup_steps - 1, "mrso"] = np.nan
    result = soil_capacity_response(runs, probe, {})
    assert not result.passed
    assert result.message == f"initial 'mrso' in {variant} variant is non-finite"
    assert result.diagnostics["failing_check"] == "non_finite"


def test_fixed_storage_flux_repartition_is_caught_by_storage_carryover(probe):
    # Redirect 80 mm of wet-day runoff and 60 mm of dry-day baseflow into ET so
    # Delta E == -Delta Q on every block, storage trajectories stay identical,
    # both paired budgets close, and both evaporation floors pass.
    runs = _synthetic_pair(
        probe,
        d_evap_wet=80.0,
        d_mrro_wet=-80.0,
        d_evap_dry=60.0,
        d_mrro_dry=-60.0,
    )
    result = soil_capacity_response(runs, probe, {"response_floor": 0.40, "dry_evap_floor": 0.15})
    assert not result.passed
    assert abs(result.diagnostics["residual_mm"]) < 1e-9
    assert result.diagnostics["evap_response_share"] >= 0.40
    assert result.diagnostics["drydown_evap_response_share"] >= 0.15
    assert result.diagnostics["failing_check"] == "storage_carryover"


def test_aggregation_overflow_is_rejected(probe):
    # Finite per-row values (1e308) overflow to inf during summation and yield
    # NaN differential totals on identical runs; must fail rather than pass.
    runs = _synthetic_pair(probe)
    for run in runs.values():
        run.table["evspsbl"] = 1e308
        run.table["mrro"] = 1e308
    result = soil_capacity_response(runs, probe, {})
    assert not result.passed
    assert result.diagnostics["failing_check"] == "non_finite_aggregate"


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


@pytest.mark.parametrize("parked_store", ["channel", "gw"])
def test_non_soil_storage_parking_is_caught_by_mrso_storage_carryover(probe, parked_store):
    # Park storm overflow in `channel` or `gw` while keeping `mrso` identical
    # across capacities: both paired budgets close and all flux floors pass,
    # but mrso-only storage_carryover rejects it cleanly.
    runs = _synthetic_pair(probe, carry_store=parked_store)
    result = soil_capacity_response(runs, probe, {"response_floor": 0.40, "dry_evap_floor": 0.15})
    assert not result.passed
    assert abs(result.diagnostics["residual_mm"]) < 1e-9
    assert result.diagnostics["worst_drydown_residual_share"] <= 1.0
    assert result.diagnostics["evap_response_share"] >= 0.40
    assert result.diagnostics["runoff_response_share"] >= 0.25
    assert result.diagnostics["drydown_evap_response_share"] >= 0.15
    assert result.diagnostics["mrso_drydown_onset_storage_share"] == pytest.approx(0.0, abs=1e-12)
    assert result.diagnostics["mrso_drydown_storage_drawdown_share"] == pytest.approx(0.0, abs=1e-12)
    assert result.diagnostics["total_drydown_onset_storage_share"] >= 0.12
    assert result.diagnostics["total_drydown_storage_drawdown_share"] >= 0.12
    assert result.diagnostics["drydown_onset_storage_share"] == pytest.approx(0.0, abs=1e-12)
    assert result.diagnostics["drydown_storage_drawdown_share"] == pytest.approx(0.0, abs=1e-12)
    assert result.diagnostics["failing_check"] == "storage_carryover"


def test_relabelled_store_is_caught_by_total_storage_carryover(probe):
    # Relabel a seasonal groundwater store into `mrso` on the 320 mm run while
    # keeping total storage (`mrso + gw`) bit-identical across runs and
    # shifting runoff to ET on wet and dry days: `mrso`-only carryover passes,
    # both closures and all flux floors pass, but `min(mrso, total_states)`
    # catches it cleanly on `storage_carryover`.
    runs = _synthetic_pair(
        probe,
        d_evap_wet=80.0,
        d_mrro_wet=-80.0,
        d_evap_dry=60.0,
        d_mrro_dry=-60.0,
    )
    spinup = 10
    wet_days = 20
    dry_days = 10
    n = spinup + wet_days + dry_days
    gw = np.zeros(n)
    gw[spinup : spinup + wet_days] = np.linspace(40.0, 200.0, wet_days)
    gw[spinup + wet_days :] = np.linspace(185.0, 50.0, dry_days)
    shift = 0.5 * gw

    runs["capacity_low"].table["gw"] = gw
    runs["capacity_high"].table["mrso"] = runs["capacity_high"].table["mrso"] + shift
    runs["capacity_high"].table["gw"] = gw - shift

    result = soil_capacity_response(runs, probe, {"response_floor": 0.40, "dry_evap_floor": 0.15})
    assert not result.passed
    assert abs(result.diagnostics["residual_mm"]) < 1e-9
    assert result.diagnostics["worst_drydown_residual_share"] <= 1.0
    assert result.diagnostics["evap_response_share"] >= 0.40
    assert result.diagnostics["runoff_response_share"] >= 0.25
    assert result.diagnostics["drydown_evap_response_share"] >= 0.15
    assert result.diagnostics["mrso_drydown_onset_storage_share"] >= 0.12
    assert result.diagnostics["mrso_drydown_storage_drawdown_share"] >= 0.12
    assert result.diagnostics["total_drydown_onset_storage_share"] == pytest.approx(0.0, abs=1e-12)
    assert result.diagnostics["total_drydown_storage_drawdown_share"] == pytest.approx(0.0, abs=1e-12)
    assert result.diagnostics["drydown_onset_storage_share"] == pytest.approx(0.0, abs=1e-12)
    assert result.diagnostics["drydown_storage_drawdown_share"] == pytest.approx(0.0, abs=1e-12)
    assert result.diagnostics["failing_check"] == "storage_carryover"


def test_drydown_floor_defaults_are_005(probe):
    # A slow-releasing column with 10% drydown carryover ET and 10% drydown
    # storage drawdown (above the 0.05 defaults, with >=12% onset surplus)
    # passes, while 3% drydown carryover fails on drydown_carryover /
    # storage_carryover.
    passing = _synthetic_pair(
        probe,
        d_evap_wet=120.0,
        d_evap_dry=22.0,
        d_mrro_wet=-160.0,
        d_mrro_dry=0.0,
    )
    res_pass = soil_capacity_response(passing, probe, {})
    assert res_pass.passed, res_pass.message
    assert res_pass.diagnostics["dry_evap_floor"] == pytest.approx(0.05)
    assert res_pass.diagnostics["dry_storage_floor"] == pytest.approx(0.05)
    assert res_pass.diagnostics["drydown_evap_response_share"] == pytest.approx(0.10)
    assert res_pass.diagnostics["drydown_storage_drawdown_share"] == pytest.approx(0.10)

    failing = _synthetic_pair(
        probe,
        d_evap_wet=120.0,
        d_evap_dry=6.6,
        d_mrro_wet=-160.0,
        d_mrro_dry=0.0,
    )
    res_fail = soil_capacity_response(failing, probe, {})
    assert not res_fail.passed
    assert res_fail.diagnostics["drydown_evap_response_share"] == pytest.approx(0.03)
    assert res_fail.diagnostics["drydown_storage_drawdown_share"] == pytest.approx(0.03)
    assert res_fail.diagnostics["failing_check"] in {"drydown_carryover", "storage_carryover"}


def test_runoff_floor_default_is_025(probe):
    # A 30% runoff drop (with honest reduced deep export gwex <= 0) clears the
    # 0.25 runoff floor while a 20% runoff drop fails specifically on
    # runoff_response.
    passing = _synthetic_pair(
        probe,
        d_evap_wet=36.0,
        d_evap_dry=56.0,
        d_mrro_wet=-66.0,
        d_mrro_dry=0.0,
        gwex_low_wet=-60.0,
        gwex_high_wet=-34.0,
    )
    res_pass = soil_capacity_response(passing, probe, {})
    assert res_pass.passed, res_pass.message
    assert res_pass.diagnostics["runoff_floor"] == pytest.approx(0.25)
    assert res_pass.diagnostics["runoff_response_share"] == pytest.approx(0.30)

    failing = _synthetic_pair(
        probe,
        d_evap_wet=36.0,
        d_evap_dry=56.0,
        d_mrro_wet=-44.0,
        d_mrro_dry=0.0,
        gwex_low_wet=-60.0,
        gwex_high_wet=-12.0,
    )
    res_fail = soil_capacity_response(failing, probe, {})
    assert not res_fail.passed
    assert res_fail.diagnostics["runoff_response_share"] == pytest.approx(0.20)
    assert res_fail.diagnostics["failing_check"] == "runoff_response"


@pytest.mark.parametrize("carry_store", ["mrso", "gw"])
def test_external_gwex_import_is_caught_without_runoff_buffering(probe, carry_store):
    # Import 140 mm via positive gwex on wet days at unchanged runoff (`Delta mrro == 0`)
    # and evaporate 80 mm wet + 60 mm drydown out of `mrso` or `gw`.
    runs = _synthetic_pair(
        probe,
        d_evap_wet=80.0,
        d_evap_dry=60.0,
        d_mrro_wet=0.0,
        d_mrro_dry=0.0,
        gwex_high_wet=140.0,
        carry_store=carry_store,
    )
    result = soil_capacity_response(runs, probe, {"response_floor": 0.40, "dry_evap_floor": 0.15})
    assert not result.passed
    assert abs(result.diagnostics["residual_mm"]) < 1e-9
    assert result.diagnostics["runoff_response_share"] == pytest.approx(0.0, abs=1e-12)
    assert result.diagnostics["d_gwex_import_mm"] == pytest.approx(140.0, abs=1e-9)
    assert result.diagnostics["evap_response_share"] == pytest.approx(0.0, abs=1e-12)
    assert result.diagnostics["failing_check"] in {"runoff_response", "evaporation_response", "drydown_carryover"}


def test_combined_wet_repartition_and_gwex_import_is_caught(probe):
    # Shift 100 mm of wet-day runoff to wet-day ET (passing runoff_response) and
    # import 80 mm via gwex into mrso for drydown ET (passing mrso storage_carryover).
    # Netting positive gwex import out of drydown ET still catches it.
    runs = _synthetic_pair(
        probe,
        d_evap_wet=100.0,
        d_mrro_wet=-100.0,
        d_evap_dry=80.0,
        d_mrro_dry=0.0,
        gwex_high_wet=80.0,
        carry_store="mrso",
    )
    result = soil_capacity_response(runs, probe, {"response_floor": 0.40, "dry_evap_floor": 0.15})
    assert not result.passed
    assert result.diagnostics["runoff_response_share"] >= 0.40
    assert result.diagnostics["drydown_onset_storage_share"] >= 0.12
    assert result.diagnostics["drydown_storage_drawdown_share"] >= 0.12
    assert result.diagnostics["drydown_evap_response_share"] == pytest.approx(0.0, abs=1e-12)
    assert result.diagnostics["failing_check"] == "drydown_carryover"


def test_reduced_groundwater_export_does_not_penalize_evaporation(probe):
    # Honest physical case: deeper soil reduces deep drainage loss (`gwex <= 0`
    # on both variants, e.g. -60 mm -> -40 mm, so d_gwex = +20 mm but zero
    # positive external import). Must pass cleanly.
    runs = _synthetic_pair(
        probe,
        d_evap_wet=80.0,
        d_evap_dry=60.0,
        d_mrro_wet=-120.0,
        d_mrro_dry=0.0,
        gwex_low_wet=-60.0,
        gwex_high_wet=-40.0,
    )
    result = soil_capacity_response(runs, probe, {"response_floor": 0.40, "dry_evap_floor": 0.15})
    assert result.passed, result.message
    assert result.diagnostics["d_gwex_mm"] == pytest.approx(20.0, abs=1e-9)
    assert result.diagnostics["d_gwex_import_mm"] == pytest.approx(0.0, abs=1e-12)


@pytest.mark.parametrize(
    "model_name, expected_checks",
    [
        (
            "reference_soil_capacity_blind",
            {"evaporation_response", "runoff_response", "drydown_carryover", "storage_carryover"},
        ),
        (
            "reference_soil_capacity_inverted",
            {
                "runoff_rise",
                "evap_fall",
                "evaporation_response",
                "runoff_response",
                "drydown_carryover",
                "storage_carryover",
            },
        ),
        ("reference_soil_capacity_leaky", {"paired_residual", "drydown_block_closure"}),
        ("reference_soil_unbuffered", {"drydown_carryover", "storage_carryover"}),
        ("reference_soil_repartition", {"storage_carryover"}),
        ("reference_soil_channel_park", {"storage_carryover"}),
        ("reference_soil_relabel", {"storage_carryover"}),
        (
            "reference_soil_gwex_import",
            {"runoff_response", "evaporation_response", "drydown_carryover"},
        ),
    ],
)
def test_each_negative_control_trips_its_intended_mechanism(
    probe, model_name, expected_checks, tmp_path: Path
):
    seed = gate_seeds(probe.id, 1)[0]
    model = registry.find_model(model_name)
    runner = harness.get_runner(model)

    # Explicitly verify single-run physical preconditions on both generated
    # control runs (closure, storage bounds, PET plausibility, non-degeneracy),
    # exempting only the intentionally leaky high-capacity variant from closure.
    runs: dict[str, RunResult] = {}
    for variant in ("capacity_low", "capacity_high"):
        case = harness.build_case(probe, seed, variant)
        run = runner.run(model, probe, case, tmp_path / f"{model_name}_{variant}")
        runs[variant] = run

        closure_res = CRITERIA["closure"](run, probe, {"tolerance": 0.05})
        if model_name == "reference_soil_capacity_leaky" and variant == "capacity_high":
            assert not closure_res.passed
        else:
            assert closure_res.passed, f"{model_name}@{variant} closure: {closure_res.message}"

        bounds_res = CRITERIA["state_bounds"](
            run, probe, {"mrso": [0.0, "soil_capacity_mm"]}
        )
        assert bounds_res.passed, f"{model_name}@{variant} state_bounds: {bounds_res.message}"

        et_res = CRITERIA["et_plausible"](run, probe, {})
        assert et_res.passed, f"{model_name}@{variant} et_plausible: {et_res.message}"

        nd_res = CRITERIA["non_degenerate"](run, probe, {})
        assert nd_res.passed, f"{model_name}@{variant} non_degenerate: {nd_res.message}"

    report = harness.run_model(model, [probe], [seed])
    outcome = report.probes[0]
    assert outcome.verdict == "FAIL"
    assert outcome.failing == ["soil_capacity_response"]
    crit = next(c for c in outcome.criteria if c.name == "soil_capacity_response")
    assert crit.diagnostics["failing_check"] in expected_checks

    if model_name == "reference_soil_unbuffered":
        # Verify reference_soil_unbuffered passes whole-record paired residual,
        # runoff reduction, and cumulative evaporation response, failing only on
        # rainless drydown carryover / seasonal storage buffering.
        assert crit.diagnostics["residual_share"] <= 1.0
        assert crit.diagnostics["worst_drydown_residual_share"] <= 1.0
        assert crit.diagnostics["runoff_rise_share"] <= 0.05
        assert crit.diagnostics["evap_response_share"] >= 0.40
        assert crit.diagnostics["runoff_response_share"] >= 0.40
        assert crit.diagnostics["drydown_evap_response_share"] < 0.05

    if model_name == "reference_soil_repartition":
        # Verify reference_soil_repartition passes BOTH cumulative and drydown
        # evaporation floors, runoff reduction, and both paired closure checks,
        # and is caught exclusively by storage_carryover.
        assert crit.diagnostics["residual_share"] <= 1.0
        assert crit.diagnostics["worst_drydown_residual_share"] <= 1.0
        assert crit.diagnostics["runoff_rise_share"] <= 0.05
        assert crit.diagnostics["evap_fall_share"] <= 0.05
        assert crit.diagnostics["evap_response_share"] >= 0.40
        assert crit.diagnostics["runoff_response_share"] >= 0.40
        assert crit.diagnostics["drydown_evap_response_share"] >= 0.05
        assert crit.diagnostics["drydown_onset_storage_share"] == pytest.approx(0.0, abs=1e-12)
        assert crit.diagnostics["drydown_storage_drawdown_share"] == pytest.approx(0.0, abs=1e-12)
        assert crit.diagnostics["failing_check"] == "storage_carryover"

    if model_name == "reference_soil_channel_park":
        # Verify reference_soil_channel_park passes both paired closures,
        # runoff reduction, and both evaporation floors by parking overflow in
        # `channel`, and is caught exclusively by the mrso side of
        # storage_carryover despite positive total-storage carryover.
        assert crit.diagnostics["residual_share"] <= 1.0
        assert crit.diagnostics["worst_drydown_residual_share"] <= 1.0
        assert crit.diagnostics["runoff_rise_share"] <= 0.05
        assert crit.diagnostics["evap_fall_share"] <= 0.05
        assert crit.diagnostics["evap_response_share"] >= 0.40
        assert crit.diagnostics["runoff_response_share"] >= 0.25
        assert crit.diagnostics["drydown_evap_response_share"] >= 0.05
        assert crit.diagnostics["total_drydown_onset_storage_share"] >= 0.12
        assert crit.diagnostics["total_drydown_storage_drawdown_share"] >= 0.05
        assert crit.diagnostics["mrso_drydown_onset_storage_share"] == pytest.approx(0.0, abs=1e-12)
        assert crit.diagnostics["mrso_drydown_storage_drawdown_share"] == pytest.approx(0.0, abs=1e-12)
        assert crit.diagnostics["drydown_onset_storage_share"] == pytest.approx(0.0, abs=1e-12)
        assert crit.diagnostics["drydown_storage_drawdown_share"] == pytest.approx(0.0, abs=1e-12)
        assert crit.diagnostics["failing_check"] == "storage_carryover"

    if model_name == "reference_soil_relabel":
        # Verify reference_soil_relabel passes both paired closures, runoff
        # reduction, both evaporation floors, and mrso-only carryover by
        # relabelling half of gw into mrso, and is caught exclusively by the
        # total-storage side of storage_carryover.
        assert crit.diagnostics["residual_share"] <= 1.0
        assert crit.diagnostics["worst_drydown_residual_share"] <= 1.0
        assert crit.diagnostics["runoff_rise_share"] <= 0.05
        assert crit.diagnostics["evap_fall_share"] <= 0.05
        assert crit.diagnostics["evap_response_share"] >= 0.40
        assert crit.diagnostics["runoff_response_share"] >= 0.25
        assert crit.diagnostics["drydown_evap_response_share"] >= 0.05
        assert crit.diagnostics["mrso_drydown_onset_storage_share"] >= 0.12
        assert crit.diagnostics["mrso_drydown_storage_drawdown_share"] >= 0.05
        assert crit.diagnostics["total_drydown_onset_storage_share"] == pytest.approx(0.0, abs=1e-12)
        assert crit.diagnostics["total_drydown_storage_drawdown_share"] == pytest.approx(0.0, abs=1e-12)
        assert crit.diagnostics["drydown_onset_storage_share"] == pytest.approx(0.0, abs=1e-12)
        assert crit.diagnostics["drydown_storage_drawdown_share"] == pytest.approx(0.0, abs=1e-12)
        assert crit.diagnostics["failing_check"] == "storage_carryover"

    if model_name == "reference_soil_gwex_import":
        # Verify reference_soil_gwex_import passes both paired closures, raw
        # evaporation floors, and even mrso-only storage_carryover, but has zero
        # runoff buffering and zero net evaporation after deducting gwex import.
        assert crit.diagnostics["residual_share"] <= 1.0
        assert crit.diagnostics["worst_drydown_residual_share"] <= 1.0
        assert crit.diagnostics["raw_evap_response_share"] >= 0.40
        assert crit.diagnostics["raw_drydown_evap_response_share"] >= 0.05
        assert crit.diagnostics["drydown_onset_storage_share"] >= 0.12
        assert crit.diagnostics["drydown_storage_drawdown_share"] >= 0.05
        assert crit.diagnostics["runoff_response_share"] == pytest.approx(0.0, abs=1e-12)
        assert crit.diagnostics["d_gwex_import_mm"] > 0.0
        assert crit.diagnostics["evap_response_share"] < 0.40
