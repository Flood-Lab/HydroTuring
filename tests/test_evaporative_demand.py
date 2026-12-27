"""Evaporative demand response: paired forcing counterfactual tests."""

import pytest
import pandas as pd

from hydroturing import registry
from hydroturing.criteria import get, is_paired
from hydroturing.harness import run_probe
from hydroturing.protocol import Case, RunResult
from hydroturing.seeds import gate_seeds

PROBE = "mass/evaporative-demand-response"
POSITIVE = ("reference_bucket", "flex_lumped", "flex_topo", "sacsma_snow17")
NEGATIVE = ("reference_thirsty", "reference_demand_leak")


def _probe():
    return registry.find_probe(PROBE)


def _params():
    return dict(_probe().criteria[0].params)


def _forcing(pet_high: float = 4.0, pr_last: float = 1.0) -> pd.DataFrame:
    return pd.DataFrame({
        "time": ["2000-01-01", "2000-01-02"],
        "pr": [0.0, pr_last],
        "tas": [10.0, 10.0],
        "pet": [2.0, pet_high],
    })


def _run(pet: float = 4.0, *, et: float = 0.0, mrro: float = 0.0,
         gwex: float = 0.0, storage: float = 0.0,
         forcing: pd.DataFrame | None = None) -> RunResult:
    case = Case(
        probe_id=PROBE, seed=1,
        forcing=_forcing(pet) if forcing is None else forcing,
        static={"soil_capacity_mm": 320.0}, spinup_steps=1, timestep="PT1D",
    )
    table = pd.DataFrame({
        "evspsbl": [0.0, et], "mrro": [0.0, mrro], "gwex": [0.0, gwex],
        "mrso": [0.0, storage], "snw": [0.0, 0.0], "canopy": [0.0, 0.0],
    })
    return RunResult(case=case, table=table, meta={}, wall_seconds=0.0)


def _low(**kw):
    return _run(pet=2.0, **kw)


def _high(**kw):
    return _run(pet=4.0, **kw)


def _score(low: RunResult, high: RunResult):
    return get("evaporative_demand_response")(
        {"demand_low": low, "demand_high": high}, _probe(), _params())


def test_the_criterion_is_paired():
    assert is_paired("evaporative_demand_response")


def test_the_probe_declares_the_pair_and_optional_stores():
    probe = _probe()
    assert probe.variants == ("demand_low", "demand_high")
    assert probe.requires_states == ("mrso",)
    assert [c.name for c in probe.criteria] == ["evaporative_demand_response"]


@pytest.mark.parametrize("model", POSITIVE)
def test_positive_references_respond_and_close(model):
    outcome = run_probe(registry.find_model(model), _probe(),
                        gate_seeds(PROBE, 1))
    assert outcome.verdict == "PASS", outcome.failing


@pytest.mark.parametrize("model", NEGATIVE)
def test_negative_controls_fail(model):
    outcome = run_probe(registry.find_model(model), _probe(),
                        gate_seeds(PROBE, 1))
    assert outcome.verdict == "FAIL"
    assert "evaporative_demand_response" in outcome.failing


def test_the_controls_trip_the_checks_they_are_built_for():
    diagnostics = {}
    for model in NEGATIVE:
        outcome = run_probe(registry.find_model(model), _probe(),
                            gate_seeds(PROBE, 1))
        diagnostics[model] = outcome.criteria[0].diagnostics
    assert diagnostics["reference_thirsty"]["failing_check"] == "evaporation_response"
    assert diagnostics["reference_demand_leak"]["failing_check"] == "residual"


def test_a_conserving_response_passes():
    # dpet = 2 mm; dE = 1 mm, dQ = -1 mm, no other term: R = 0 and response = 0.5
    result = _score(_low(et=0.0, mrro=0.0), _high(et=1.0, mrro=-1.0))
    assert result.passed, result.message
    assert result.diagnostics["residual_mm"] == pytest.approx(0.0, abs=1e-12)
    assert result.diagnostics["evap_response_share"] == pytest.approx(0.5)


def test_a_declared_gwex_is_a_source_in_the_paired_budget():
    # dE = 3, dQ = -1, d_gwex = +2: R = 3 - 1 - 2 = 0 (flipping gwex sign gives R = 4 > 1),
    # and net catchment evaporation response is (3 - 2) / 2 = 0.50 >= 0.015.
    result = _score(_low(et=0.0, mrro=0.0, gwex=0.0),
                    _high(et=3.0, mrro=-1.0, gwex=2.0))
    assert result.passed, result.message
    assert result.diagnostics["residual_mm"] == pytest.approx(0.0, abs=1e-12)
    assert result.diagnostics["d_gwex_import_mm"] == pytest.approx(2.0)
    assert result.diagnostics["net_d_evspsbl_mm"] == pytest.approx(1.0)


def test_extra_positive_gwex_cannot_buy_evaporation_response():
    # Importing water via positive gwex closes the paired budget (R = 0),
    # but extra imported gwex is subtracted from the evaporation response.
    result = _score(_low(et=0.0, gwex=0.0), _high(et=1.0, gwex=1.0))
    assert not result.passed
    assert result.diagnostics["residual_mm"] == pytest.approx(0.0, abs=1e-12)
    assert result.diagnostics["net_d_evspsbl_mm"] == pytest.approx(0.0, abs=1e-12)
    assert result.diagnostics["failing_check"] == "evaporation_response"


def test_reduced_gwex_export_is_not_treated_as_imported_water():
    # Less negative gwex (less groundwater export under higher demand) is not positive import.
    result = _score(_low(et=0.0, mrro=0.0, gwex=-1.0),
                    _high(et=1.0, mrro=0.0, gwex=0.0))
    assert result.passed, result.message
    assert result.diagnostics["d_gwex_import_mm"] == pytest.approx(0.0)
    assert result.diagnostics["evap_response_share"] == pytest.approx(0.5)


def test_demand_blind_model_importing_water_via_gwex_fails(monkeypatch):
    # Reproduces the attack where reference_thirsty adds 0.15 * pet to both
    # evspsbl and gwex: the paired budget closes, yet the response floor catches it.
    from dataclasses import replace
    from hydroturing import harness
    from hydroturing.runner import get_runner

    model = registry.find_model("reference_thirsty")
    real_runner = get_runner(model)

    class ImportingRunner:
        def run(self, m, probe, case, io_dir):
            res = real_runner.run(m, probe, case, io_dir)
            tbl = res.table.copy()
            bonus = 0.15 * case.forcing["pet"].to_numpy(dtype=float)
            tbl["evspsbl"] = tbl["evspsbl"].to_numpy(dtype=float) + bonus
            base_gwex = tbl["gwex"].to_numpy(dtype=float) if "gwex" in tbl.columns else 0.0
            tbl["gwex"] = base_gwex + bonus
            return replace(res, table=tbl)

    monkeypatch.setattr(harness, "get_runner", lambda _m: ImportingRunner())
    outcome = run_probe(model, _probe(), [71161184, 960001])
    assert outcome.verdict == "FAIL"
    assert "evaporative_demand_response" in outcome.failing
    assert outcome.criteria[0].diagnostics["failing_check"] == "evaporation_response"


def test_response_floor_is_0015():
    # dpet = 2.0 mm: 1.4% (0.028 mm) fails, 1.6% (0.032 mm) passes.
    below = _score(_low(et=0.0, mrro=0.0), _high(et=0.028, mrro=-0.028))
    above = _score(_low(et=0.0, mrro=0.0), _high(et=0.032, mrro=-0.032))
    assert not below.passed
    assert below.diagnostics["failing_check"] == "evaporation_response"
    assert above.passed, above.message


def test_a_demand_blind_model_fails_the_response_floor():
    result = _score(_low(et=0.0, mrro=0.0), _high(et=0.0, mrro=0.0))
    assert not result.passed
    assert result.diagnostics["failing_check"] == "evaporation_response"


def test_runoff_rising_with_demand_is_caught():
    # dE = 1, dQ = +1, storage falls by 2: the budget closes, the direction does not.
    result = _score(_low(et=0.0, mrro=0.0, storage=0.0),
                    _high(et=1.0, mrro=1.0, storage=-2.0))
    assert not result.passed
    assert result.diagnostics["failing_check"] == "runoff_rise"


def test_evaporation_falling_with_demand_is_caught():
    result = _score(_low(et=1.0, mrro=0.0), _high(et=0.0, mrro=1.0))
    assert not result.passed
    assert result.diagnostics["failing_check"] == "evap_fall"


def test_a_non_closing_response_is_caught_by_the_residual():
    # dE = 2 mm, dQ = 0, no storage: R = 2 mm against the 1 mm allowance.
    result = _score(_low(et=0.0), _high(et=2.0))
    assert not result.passed
    assert result.diagnostics["failing_check"] == "residual"


def test_the_residual_allowance_uses_the_water_moved():
    # dE = 25, dQ = -23.7: R = 1.3 mm; allowance = max(5% * 25, 1) = 1.25 mm.
    result = _score(_low(et=0.0), _high(et=25.0, mrro=-23.7))
    assert not result.passed
    assert result.diagnostics["failing_check"] == "residual"
    assert result.diagnostics["residual_allowance_mm"] == pytest.approx(1.25)


def test_a_non_pet_forcing_column_may_not_change():
    high = _run(forcing=_forcing(pet_high=4.0, pr_last=2.0))
    with pytest.raises(ValueError, match="only the prescribed potential evaporation"):
        _score(_low(), high)


def test_the_demand_must_rise():
    with pytest.raises(ValueError, match="must exceed"):
        _score(_run(pet=4.0), _run(pet=4.0))


@pytest.mark.parametrize("bad", [float("nan"), float("inf"), float("-inf")])
@pytest.mark.parametrize("variant", ["demand_low", "demand_high"])
def test_non_finite_optional_gwex_cannot_bypass_residual_failure(bad, variant):
    # A non-closing response (dE=2, R=2 mm > 1 mm allowance) must still fail
    # even when optional gwex carries a blank/NaN or infinity.
    low = _low(et=0.0, gwex=bad if variant == "demand_low" else 0.0)
    high = _high(et=2.0, gwex=bad if variant == "demand_high" else 0.0)
    result = _score(low, high)
    assert not result.passed
    assert "gwex" in result.message
    assert variant in result.message
    assert result.diagnostics["non_finite_terms"]


@pytest.mark.parametrize("col", ["evspsbl", "mrro", "mrso", "canopy"])
@pytest.mark.parametrize("bad", [float("nan"), float("inf")])
def test_non_finite_flux_or_store_in_scored_window_fails(col, bad):
    low = _low(et=0.0, mrro=0.0)
    high = _high(et=2.0, mrro=0.0)
    high.table.loc[1, col] = bad
    result = _score(low, high)
    assert not result.passed
    assert col in result.message
    assert "demand_high" in result.message


@pytest.mark.parametrize("col", ["mrso", "canopy"])
def test_non_finite_spinup_end_state_fails(col):
    low = _low(et=0.0, mrro=0.0)
    high = _high(et=2.0, mrro=0.0)
    high.table.loc[0, col] = float("nan")
    result = _score(low, high)
    assert not result.passed
    assert col in result.message
    assert "spinup" in result.message


def test_omitted_optional_gwex_still_passes():
    low = _low(et=0.0, mrro=0.0)
    high = _high(et=1.0, mrro=-1.0)
    low.table = low.table.drop(columns=["gwex"])
    high.table = high.table.drop(columns=["gwex"])
    result = _score(low, high)
    assert result.passed, result.message


def test_paired_budget_overflow_fails():
    low = _low(et=0.0, mrro=0.0)
    high = _high(et=1e308, mrro=1e308)
    result = _score(low, high)
    assert not result.passed
    assert "non-finite" in result.message

def test_runoff_rise_relative_to_net_evaporation_gain_is_caught():
    # dpet = 2: dE = 0.02 (1% response, above floor), dQ = +0.015 (0.75% of dpet,
    # below the absolute 5% limit), but the rise is 75% of the evaporation gain,
    # over the 0.5 relative limit; storage closes R = 0.02 + 0.015 - 0.035 = 0.
    result = _score(_low(et=0.0, mrro=0.0, storage=0.0),
                    _high(et=0.02, mrro=0.015, storage=-0.035))
    assert not result.passed
    assert result.diagnostics["failing_check"] == "runoff_gain_ratio"


def test_water_moved_uses_net_not_gross_evaporation():
    # dE = 3, dQ = -1, dgwex = +2: net dE = 1; the water-moved scale is max(1, 1) = 1,
    # not the gross evaporation 3.
    result = _score(_low(et=0.0, mrro=0.0, gwex=0.0),
                    _high(et=3.0, mrro=-1.0, gwex=2.0))
    assert result.passed, result.message
    assert result.diagnostics["water_moved_mm"] == pytest.approx(1.0)
    assert result.diagnostics["residual_allowance_mm"] == pytest.approx(1.0)

