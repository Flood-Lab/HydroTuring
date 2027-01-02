"""Unit tests for mass/rainfall-intermittency-response and its criterion."""

from __future__ import annotations

import dataclasses
import importlib.util
import math
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from hydroturing import registry
from hydroturing.criteria.base import FAIL, PASS, CriterionIncompatibleError
from hydroturing.criteria.intermittency import rainfall_intermittency_response
from hydroturing.harness import build_case, evaluate_criteria, run_model
from hydroturing.protocol import Case, RunResult
from hydroturing.seeds import gate_seeds

REPO_ROOT = Path(__file__).resolve().parents[1]
GEN_PATH = (
    REPO_ROOT
    / "probes"
    / "mass"
    / "rainfall-intermittency-response"
    / "generate.py"
)


def _load_generator():
    spec = importlib.util.spec_from_file_location("rir_generate", GEN_PATH)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


def _make_synthetic_pair(
    seed: int = 42,
    *,
    q_shift_frac: float = 0.15,
    e_shift_frac: float = -0.15,
    gwex_conc_frac: float = 0.0,
    leak_conc_frac: float = 0.0,
    nan_field: str | None = None,
):
    """Build exact-closure synthetic dispersed/concentrated runs for unit testing."""
    gen = _load_generator()
    probe = registry.find_probe("mass/rainfall-intermittency-response")
    runs: dict[str, RunResult] = {}
    for variant in ("dispersed", "concentrated"):
        forcing, static = gen.generate(seed, variant)
        n = len(forcing)
        pr = forcing["pr"].to_numpy(dtype=float)
        # Keep simple exact water balance with constant store:
        # pr + gwex = evspsbl + mrro + dS  (with dS = 0).
        if variant == "dispersed":
            q_frac = 0.30
            e_frac = 0.70
            g_frac = 0.0
            leak = 0.0
        else:
            q_frac = 0.30 + q_shift_frac
            e_frac = 0.70 + e_shift_frac
            g_frac = gwex_conc_frac
            leak = leak_conc_frac

        gwex = g_frac * pr
        # Balance: mrro + evspsbl = pr + gwex - leak * pr
        mrro = q_frac * pr
        evs = e_frac * pr
        # Absorb any mismatch (except deliberate leak) into store change so
        # only deliberate leak opens the paired budget.
        store = np.zeros(n, dtype=float)
        s = 100.0
        for t in range(n):
            s = s + pr[t] + gwex[t] - evs[t] - mrro[t] - leak * pr[t]
            store[t] = s

        table = pd.DataFrame({
            "time": forcing["time"],
            "pr": pr,
            "evspsbl": evs,
            "mrro": mrro,
            "gwex": gwex,
            "mrso": store,
        })
        if nan_field is not None and variant == "concentrated":
            table.loc[400, nan_field] = np.nan

        case = Case(
            probe_id=f"{probe.id}@{variant}",
            seed=seed,
            forcing=forcing,
            static=static,
            spinup_steps=probe.spinup_days,
            timestep=probe.timestep,
        )
        runs[variant] = RunResult(
            case=case, table=table, meta={"status": "ok"}, wall_seconds=0.0
        )
    return runs, probe


def test_generator_determinism_and_block_conservation():
    gen = _load_generator()
    f1, s1 = gen.generate(777, "dispersed")
    f2, s2 = gen.generate(777, "dispersed")
    assert f1.equals(f2)
    assert s1 == s2

    fc, sc = gen.generate(777, "concentrated")
    assert s1 == sc
    assert f1["tas"].equals(fc["tas"])
    assert f1["pet"].equals(fc["pet"])
    # Constant tas and pet across the whole record.
    assert float(f1["tas"].std()) == 0.0
    assert float(f1["pet"].std()) == 0.0
    assert 16.0 <= float(f1["tas"].iloc[0]) <= 23.0
    assert 3.6 <= float(f1["pet"].iloc[0]) <= 4.1

    # Exact block-by-block rainfall conservation across all 24 scored blocks.
    scored_d = f1["pr"].to_numpy()[gen.SPINUP_DAYS:]
    scored_c = fc["pr"].to_numpy()[gen.SPINUP_DAYS:]
    assert math.isclose(scored_d.sum(), scored_c.sum(), rel_tol=1e-12)
    for b in range(gen.SCORED_BLOCKS):
        sl = slice(b * gen.BLOCK_DAYS, (b + 1) * gen.BLOCK_DAYS)
        assert math.isclose(scored_d[sl].sum(), scored_c[sl].sum(), rel_tol=1e-12)
    # 15-day rainless tail at end of scored record.
    assert np.all(scored_d[-15:] == 0.0)
    assert np.all(scored_c[-15:] == 0.0)


def test_exact_synthetic_passes():
    runs, probe = _make_synthetic_pair(q_shift_frac=0.15, e_shift_frac=-0.15)
    params = probe.criteria[-1].params
    res = rainfall_intermittency_response(runs, probe, params)
    assert res.status == PASS, res.message
    assert math.isclose(res.diagnostics["dQ_net_share"], 0.15, abs_tol=1e-9)
    assert math.isclose(res.diagnostics["dE_share"], -0.15, abs_tol=1e-9)
    assert abs(res.diagnostics["R_pair_mm"]) < 1e-6


def test_paired_closure_leak_fails():
    runs, probe = _make_synthetic_pair(q_shift_frac=0.15, e_shift_frac=-0.15, leak_conc_frac=0.10)
    res = rainfall_intermittency_response(runs, probe, probe.criteria[-1].params)
    assert res.status == FAIL
    assert "paired differential mass residual" in res.message


def test_extra_gwex_import_cannot_buy_runoff_shift():
    # Runoff rises +15% only because extra gwex imports +14% -> net shift +1% < +3%.
    runs, probe = _make_synthetic_pair(
        q_shift_frac=0.15, e_shift_frac=-0.03, gwex_conc_frac=0.14
    )
    res = rainfall_intermittency_response(runs, probe, probe.criteria[-1].params)
    assert res.status == FAIL
    assert "netting" in res.message


def test_gwex_counts_in_the_paired_budget():
    # The concentrated run also imports 10% of its rain. Its budget, and so the
    # paired one, closes only with that import counted.
    runs, probe = _make_synthetic_pair(
        q_shift_frac=0.25, e_shift_frac=-0.15, gwex_conc_frac=0.10
    )
    res = rainfall_intermittency_response(runs, probe, probe.criteria[-1].params)
    assert res.status == PASS, res.message


@pytest.mark.parametrize(
    ("q_shift", "e_shift", "missed"),
    [(0.025, -0.025, "floor"), (0.035, -0.015, "decrease bound")],
)
def test_a_shift_just_short_of_a_floor_fails(q_shift, e_shift, missed):
    runs, probe = _make_synthetic_pair(q_shift_frac=q_shift, e_shift_frac=e_shift)
    res = rainfall_intermittency_response(runs, probe, probe.criteria[-1].params)
    assert res.status == FAIL
    assert missed in res.message


def _at_demand_pair(
    *, short=(0.0, 0.0), lost=(0.0, 0.0), runoff=0.0, imported=0.0, swing=0.0, start=1000.0
):
    """Runs that evaporate at pet every day and release the rest evenly from a deep store.

    The arguments but `start` are shares of the mean rain. `short` and `lost` hold one
    value for each run: evaporation missing below pet, and water missing from the reported
    budget. `runoff` and `imported` are added to the concentrated run. `swing` moves that
    share of its evaporation from every second day to the next. `start` is the soil
    store in mm before the first day.
    """
    runs, probe = _make_synthetic_pair()
    for i, (variant, run) in enumerate(runs.items()):
        pr, pet = run.case.forcing["pr"], run.case.forcing["pet"]
        mean_pr = pr.mean()
        evs = pet - short[i] * mean_pr
        mrro = mean_pr - pet
        gwex = 0.0 * pr
        if variant == "concentrated":
            evs = evs * (1.0 + swing * (-1.0) ** np.arange(len(pr)))
            mrro = mrro + runoff * mean_pr
            gwex = gwex + imported * mean_pr
        store = start + (pr + gwex - evs - mrro - lost[i] * mean_pr).cumsum()
        table = run.table.assign(evspsbl=evs, mrro=mrro, gwex=gwex, mrso=store, gw=2000.0)
        runs[variant] = dataclasses.replace(run, table=table)
    return runs, probe


@pytest.mark.parametrize(
    "case",
    [
        {},
        {"short": (0.0, 0.04)},  # evaporation falls enough, runoff does not rise
        {"runoff": 0.04},  # runoff rises enough, evaporation cannot fall
        {"runoff": -0.02},  # both miss, by a little in the wrong direction
        {"short": (0.01, 0.0)},
        {"runoff": 0.02, "imported": 0.02},
    ],
)
def test_a_small_response_with_evaporation_at_demand_is_not_judged(case):
    runs, probe = _at_demand_pair(**case)
    with pytest.raises(CriterionIncompatibleError, match="water hardly limits it"):
        rainfall_intermittency_response(runs, probe, probe.criteria[-1].params)


@pytest.mark.parametrize(
    "case",
    [
        {"short": (0.0, 0.06), "runoff": 0.02},  # water limits evaporation in one run
        {"swing": 0.5},  # evaporation matches the demand only on average
        {"runoff": -0.04},  # runoff falls
        {"short": (0.03, 0.0)},  # evaporation rises
        {"runoff": 0.04, "imported": 0.04},  # the extra runoff is imported
        {"runoff": 0.06},  # the extra runoff drains the store
        {"imported": -0.06},  # part of the storms leaves as an export
        {"start": -500.0},  # the evaporated water was never in the store
        # The harness drops every result of an N/A seed, so open budgets fail here too.
        {"lost": (0.06, 0.06)},
        {"lost": (-0.04, 0.04), "short": (0.0, 0.04)},
    ],
)
def test_evaporation_at_demand_excuses_nothing_else(case):
    runs, probe = _at_demand_pair(**case)
    res = rainfall_intermittency_response(runs, probe, probe.criteria[-1].params)
    assert res.status == FAIL


def test_a_full_response_close_to_demand_passes():
    runs, probe = _at_demand_pair(short=(0.0, 0.04), runoff=0.04)
    res = rainfall_intermittency_response(runs, probe, probe.criteria[-1].params)
    assert res.status == PASS, res.message


@pytest.mark.parametrize("slow", [True, False])
def test_runoff_from_a_slow_groundwater_store_is_not_degenerate(slow):
    # Such runoff varies little and peaks long after the storms, but it shifts the
    # right way. Spread evenly over the record, the same runoff is degenerate.
    probe = registry.find_probe("mass/rainfall-intermittency-response")
    runs = {}
    for variant in probe.variants:
        case = build_case(probe, gate_seeds(probe.id, 1)[0], variant)
        soil, ground, rows = 100.0, 200.0, []
        for pr, pet in zip(case.forcing["pr"], case.forcing["pet"], strict=True):
            soil += pr
            evs = min(pet, soil)
            percolation = 0.05 * (soil - evs)
            soil -= evs + percolation
            ground += percolation
            mrro = 0.007 * ground
            ground -= mrro
            rows.append((pr, evs, mrro, soil, ground))
        table = pd.DataFrame(rows, columns=["pr", "evspsbl", "mrro", "mrso", "gw"])
        table.insert(0, "time", case.forcing["time"])
        if not slow:
            table["mrro"] = table["mrro"].mean()
        runs[variant] = RunResult(case=case, table=table, meta={"status": "ok"}, wall_seconds=0.0)
    failing = [r.name for r in evaluate_criteria(runs, probe) if not r.passed]
    if slow:
        assert failing == []
    else:
        assert "non_degenerate" in failing


def test_insufficient_evap_drop_and_upper_runoff_bound_and_nan_fail():
    probe = registry.find_probe("mass/rainfall-intermittency-response")
    params = probe.criteria[-1].params

    # Runoff rises +10%, but evaporation rises instead of falling.
    runs_evap, _ = _make_synthetic_pair(q_shift_frac=0.10, e_shift_frac=+0.01)
    res_evap = rainfall_intermittency_response(runs_evap, probe, params)
    assert res_evap.status == FAIL
    assert "evaporation" in res_evap.message

    # Unphysical runoff blow-up above 1.00.
    runs_blow, _ = _make_synthetic_pair(q_shift_frac=1.05, e_shift_frac=-1.05)
    res_blow = rainfall_intermittency_response(runs_blow, probe, params)
    assert res_blow.status == FAIL
    assert "upper bound" in res_blow.message

    # Non-finite values fail immediately.
    for col in ("mrro", "evspsbl", "mrso", "gwex"):
        runs_nan, _ = _make_synthetic_pair(nan_field=col)
        res_nan = rainfall_intermittency_response(runs_nan, probe, params)
        assert res_nan.status == FAIL
        assert "non-finite" in res_nan.message


@pytest.mark.parametrize(
    ("column", "message"), [("pet", "forcing differs"), ("pr", "precipitation differs")]
)
def test_pair_integrity_guard_rejects_mismatched_forcing(column, message):
    runs, probe = _make_synthetic_pair()
    forcing_bad = runs["concentrated"].case.forcing.copy()
    forcing_bad[column] *= 1.01
    runs["concentrated"] = RunResult(
        case=Case(
            probe_id=runs["concentrated"].case.probe_id,
            seed=runs["concentrated"].case.seed,
            forcing=forcing_bad,
            static=runs["concentrated"].case.static,
            spinup_steps=runs["concentrated"].case.spinup_steps,
            timestep=runs["concentrated"].case.timestep,
        ),
        table=runs["concentrated"].table,
        meta={"status": "ok"},
        wall_seconds=0.0,
    )
    with pytest.raises(ValueError, match=message):
        rainfall_intermittency_response(runs, probe, probe.criteria[-1].params)


@pytest.mark.parametrize(
    "model_name",
    ["reference_bucket", "flex_lumped", "flex_topo", "sacsma_snow17"],
)
def test_canonical_physical_models_pass(model_name: str):
    probe = registry.find_probe("mass/rainfall-intermittency-response")
    rep = run_model(registry.find_model(model_name), [probe], gate_seeds(probe.id, 1))
    assert rep.probes[0].verdict == "PASS", rep.probes[0].failing


def test_linear_and_block_budyko_pass_rain_demand_timing_but_fail_here():
    timing = registry.find_probe("mass/rain-demand-timing")
    interm = registry.find_probe("mass/rainfall-intermittency-response")
    for name in ("reference_linear_reservoir", "reference_block_budyko"):
        m = registry.find_model(name)
        r_timing = run_model(m, [timing], gate_seeds(timing.id, 1))
        assert r_timing.probes[0].verdict == "PASS", f"{name} should pass rain-demand-timing"
        r_interm = run_model(m, [interm], gate_seeds(interm.id, 1))
        assert r_interm.probes[0].verdict == "FAIL"
        assert r_interm.probes[0].failing == ["rainfall_intermittency_response"]
