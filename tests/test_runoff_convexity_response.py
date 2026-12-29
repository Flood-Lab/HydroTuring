"""Unit and integration tests for mass/runoff-convexity-response."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from hydroturing import registry
from hydroturing.criteria.base import FAIL, PASS
from hydroturing.criteria.convexity import runoff_convexity_response
from hydroturing.harness import run_probe
from hydroturing.protocol import Case, RunResult
from hydroturing.scoring import PASS as VERDICT_PASS
from hydroturing.spec import REPO_ROOT

PROBE_ID = "mass/runoff-convexity-response"
GEN_PATH = REPO_ROOT / "probes" / "mass" / "runoff-convexity-response" / "generate.py"


def _load_gen():
    spec = importlib.util.spec_from_file_location("gen_runoff_convexity", GEN_PATH)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _synthetic_runs(
    *,
    q_rates: dict[str, float],
    e_rates: dict[str, float],
    g_rates: dict[str, float] | None = None,
    s_end: dict[str, float] | None = None,
    pr_scales: dict[str, float] | None = None,
    pet_override: dict[str, float] | None = None,
    inject_nan: tuple[str, str, int] | None = None,
    inject_init_nan: tuple[str, str] | None = None,
) -> tuple[dict[str, RunResult], object]:
    probe = registry.find_probe(PROBE_ID)
    n_spin = 10
    n_scored = 100
    n_total = n_spin + n_scored
    scales = pr_scales or {"high": 1.75, "mid": 1.0, "low": 0.25}
    g_rates = g_rates or {"high": 0.0, "mid": 0.0, "low": 0.0}
    time = pd.date_range("2001-01-01", periods=n_total, freq="D").strftime("%Y-%m-%d")

    runs: dict[str, RunResult] = {}
    for variant in ("high", "mid", "low"):
        pr = np.full(n_total, 4.0, dtype=float)
        pr[n_spin:] *= scales[variant]
        pet_val = pet_override[variant] if pet_override and variant in pet_override else 3.6
        forcing = pd.DataFrame({
            "time": time,
            "pr": pr,
            "tas": np.full(n_total, 19.0),
            "pet": np.full(n_total, pet_val),
        })
        static = {"area_km2": 150.0, "soil_capacity_mm": 140.0, "canopy_capacity_mm": 2.0}
        case = Case(
            probe_id=f"{PROBE_ID}@{variant}",
            seed=7,
            timestep="PT1D",
            spinup_steps=n_spin,
            forcing=forcing,
            static=static,
        )
        # Construct storage trajectory that closes each single run unless s_end overrides it.
        q_arr = np.full(n_total, q_rates[variant], dtype=float)
        e_arr = np.full(n_total, e_rates[variant], dtype=float)
        g_arr = np.full(n_total, g_rates[variant], dtype=float)
        s0 = 80.0
        ds_needed = float(pr[n_spin:].sum() + g_arr[n_spin:].sum() - e_arr[n_spin:].sum() - q_arr[n_spin:].sum())
        final_s = s_end[variant] if s_end and variant in s_end else s0 + ds_needed
        mrso = np.full(n_total, s0, dtype=float)
        mrso[n_spin:] = np.linspace(s0, final_s, n_scored)
        table = pd.DataFrame({
            "time": time,
            "pr": pr,
            "evspsbl": e_arr,
            "mrro": q_arr,
            "gwex": g_arr,
            "mrso": mrso,
            "snw": np.zeros(n_total),
            "canopy": np.zeros(n_total),
        })
        if inject_nan and inject_nan[0] == variant:
            table.loc[n_spin + inject_nan[2], inject_nan[1]] = np.nan
        if inject_init_nan and inject_init_nan[0] == variant:
            table.loc[n_spin - 1, inject_init_nan[1]] = np.nan
        runs[variant] = RunResult(case=case, table=table, meta={"status": "ok"}, wall_seconds=0.05)
    return runs, probe


def test_generator_determinism_and_exact_zero_second_difference():
    gen = _load_gen()
    f_h1, s_h1 = gen.generate(12345, "high")
    f_h2, s_h2 = gen.generate(12345, "high")
    f_m, s_m = gen.generate(12345, "mid")
    f_l, s_l = gen.generate(12345, "low")

    assert f_h1.equals(f_h2)
    assert s_h1 == s_h2 == s_m == s_l
    assert len(f_h1) == gen.SPINUP_DAYS + gen.SCORED_DAYS

    # Identical spinup, tas, and pet across all three variants.
    assert np.allclose(f_h1["pr"].iloc[: gen.SPINUP_DAYS], f_m["pr"].iloc[: gen.SPINUP_DAYS])
    assert np.allclose(f_l["pr"].iloc[: gen.SPINUP_DAYS], f_m["pr"].iloc[: gen.SPINUP_DAYS])
    assert np.allclose(f_h1["tas"], f_m["tas"]) and np.allclose(f_l["tas"], f_m["tas"])
    assert np.allclose(f_h1["pet"], f_m["pet"]) and np.allclose(f_l["pet"], f_m["pet"])

    # Exact vanishing second difference of precipitation at every single timestep.
    d2_pr = f_h1["pr"].to_numpy() - 2.0 * f_m["pr"].to_numpy() + f_l["pr"].to_numpy()
    assert float(np.abs(d2_pr).max()) < 1e-12


def test_criterion_passes_on_valid_convex_partition():
    # P = (7.0, 4.0, 1.0) mm/d -> dP = 3.0 mm/d
    # Q = (3.6, 1.2, 0.2) -> dry slope 1.0/3=0.333, wet slope 2.4/3=0.800 -> kappa_Q = +0.467
    # E = (3.4, 2.8, 0.8) -> dry slope 2.0/3=0.667, wet slope 0.6/3=0.200 -> kappa_E = -0.467
    runs, probe = _synthetic_runs(
        q_rates={"high": 3.6, "mid": 1.2, "low": 0.2},
        e_rates={"high": 3.4, "mid": 2.8, "low": 0.8},
    )
    res = runoff_convexity_response(runs, probe, {})
    assert res.status == PASS
    assert res.diagnostics["kappa_q"] == pytest.approx(1.4 / 3.0, rel=1e-6)
    assert res.diagnostics["kappa_e"] == pytest.approx(-1.4 / 3.0, rel=1e-6)
    assert abs(res.diagnostics["r_curv_mm"]) < 1e-9


def test_criterion_rejects_linear_zero_curvature():
    runs, probe = _synthetic_runs(
        q_rates={"high": 3.5, "mid": 2.0, "low": 0.5},
        e_rates={"high": 3.5, "mid": 2.0, "low": 0.5},
    )
    res = runoff_convexity_response(runs, probe, {})
    assert res.status == FAIL
    assert "runoff convexity" in res.message
    assert "evaporation concavity" in res.message


def test_criterion_rejects_concave_runoff_and_gwex_subsidy():
    # Concave runoff (wet slope < dry slope) and convex ET
    runs, probe = _synthetic_runs(
        q_rates={"high": 2.2, "mid": 1.6, "low": 0.4},
        e_rates={"high": 4.8, "mid": 2.4, "low": 0.6},
    )
    res = runoff_convexity_response(runs, probe, {})
    assert res.status == FAIL
    assert res.diagnostics["kappa_q"] < 0.0
    assert res.diagnostics["kappa_e"] > 0.0

    # Extra gwex import on high cannot buy fake runoff convexity.
    runs_gw, probe = _synthetic_runs(
        q_rates={"high": 4.5, "mid": 2.0, "low": 0.5},
        e_rates={"high": 3.5, "mid": 2.0, "low": 0.5},
        g_rates={"high": 1.0, "mid": 0.0, "low": 0.0},
    )
    res_gw = runoff_convexity_response(runs_gw, probe, {})
    assert res_gw.status == FAIL
    assert res_gw.diagnostics["kappa_q"] == pytest.approx(0.0, abs=1e-9)


def test_criterion_rejects_second_order_closure_violation_and_nans():
    runs, probe = _synthetic_runs(
        q_rates={"high": 3.6, "mid": 1.2, "low": 0.2},
        e_rates={"high": 3.4, "mid": 2.8, "low": 0.8},
        s_end={"mid": 55.0},  # breaks second-order budget
    )
    res = runoff_convexity_response(runs, probe, {})
    assert res.status == FAIL
    assert "second-order water budget residual" in res.message

    # NaN in flux, optional gwex, or pre-window initial store must fail cleanly.
    for kw in (
        {"inject_nan": ("mid", "mrro", 5)},
        {"inject_nan": ("high", "gwex", 3)},
        {"inject_init_nan": ("low", "mrso")},
    ):
        bad_runs, _ = _synthetic_runs(
            q_rates={"high": 3.6, "mid": 1.2, "low": 0.2},
            e_rates={"high": 3.4, "mid": 2.8, "low": 0.8},
            **kw,
        )
        bad_res = runoff_convexity_response(bad_runs, probe, {})
        assert bad_res.status == FAIL
        assert "non-finite" in bad_res.message


def test_criterion_enforces_triplet_integrity_guards():
    runs_pet, probe = _synthetic_runs(
        q_rates={"high": 3.6, "mid": 1.2, "low": 0.2},
        e_rates={"high": 3.4, "mid": 2.8, "low": 0.8},
        pet_override={"high": 4.2},
    )
    with pytest.raises(ValueError, match="differs from 'mid' in pet"):
        runoff_convexity_response(runs_pet, probe, {})

    runs_asym, _ = _synthetic_runs(
        q_rates={"high": 3.6, "mid": 1.2, "low": 0.2},
        e_rates={"high": 3.4, "mid": 2.8, "low": 0.8},
        pr_scales={"high": 1.9, "mid": 1.0, "low": 0.25},
    )
    with pytest.raises(ValueError, match="not symmetric"):
        runoff_convexity_response(runs_asym, probe, {})


def test_linear_partition_passes_existing_probes_and_fails_convexity_only():
    lin = registry.find_model("reference_linear_partition")
    for other_id in (
        "mass/catchment-closure",
        "mass/precipitation-counterfactual",
        "mass/rain-demand-timing",
    ):
        other_probe = registry.find_probe(other_id)
        outcome = run_probe(lin, other_probe, seeds=[42, 43])
        assert outcome.verdict == VERDICT_PASS, f"expected PASS on {other_id}, got {outcome.failing}"

    convex_probe = registry.find_probe(PROBE_ID)
    outcome = run_probe(lin, convex_probe, seeds=[42, 43])
    assert outcome.failing == ["runoff_convexity_response"]
