"""Unit tests for energy/soil-heat-capacity-response and its criterion."""

from __future__ import annotations

import importlib.util
import math
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from hydroturing import registry
from hydroturing.criteria.base import FAIL, PASS
from hydroturing.criteria.thermal import soil_heat_capacity_response, soil_heat_storage
from hydroturing.harness import run_model
from hydroturing.protocol import Case, RunResult
from hydroturing.seeds import gate_seeds

REPO_ROOT = Path(__file__).resolve().parents[1]
GEN_PATH = (
    REPO_ROOT
    / "probes"
    / "energy"
    / "soil-heat-capacity-response"
    / "generate.py"
)


def _load_generator():
    spec = importlib.util.spec_from_file_location("shcr_generate", GEN_PATH)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


def _solve_4layer_fourier(
    forcing: pd.DataFrame,
    static: dict,
    *,
    k_soil: float = 0.8,
    g_h: float = 15.0,
) -> pd.DataFrame:
    """Independent 4-layer implicit Fourier soil column (Noah-MP layer depths)."""
    sigma = 5.670374419e-8
    albedo = 0.2
    eps = 0.96
    dt = 3600.0

    dz = np.array([float(static["soil_layer_depth_m"]), 0.3, 0.6, 1.0], dtype=float)
    cv1 = float(static["soil_heat_capacity_areal"]) / dz[0]
    cap = np.array([cv1 * dz[0], cv1 * dz[1], cv1 * dz[2], cv1 * dz[3]], dtype=float)
    t_init = float(static["soil_temperature_initial"])
    t = np.full(4, t_init, dtype=float)

    # Conductance between adjacent layer centres.
    g_int = np.array([
        2.0 * k_soil / (dz[i] + dz[i + 1]) for i in range(3)
    ], dtype=float)
    g_top = 2.0 * k_soil / dz[0]

    rows = []
    for _, step in forcing.iterrows():
        t_air = float(step["tas"]) + 273.15
        rsds = float(step["rsds"])
        rlds = float(step["rlds"])
        absorbed = (1.0 - albedo) * rsds + eps * rlds

        # Implicit backward-Euler step with linearized surface skin (fixed-point Newton).
        t_new = t.copy()
        for _ in range(15):
            # Solve skin temperature given current t_new[0].
            ts = t_new[0]
            for _ in range(15):
                f = eps * sigma * ts**4 + g_h * (ts - t_air) + g_top * (ts - t_new[0]) - absorbed
                df = 4.0 * eps * sigma * ts**3 + g_h + g_top
                step_ts = f / df
                ts -= step_ts
                if abs(step_ts) < 1e-11:
                    break
            # Linearized tridiagonal solve for 4 soil layers with top boundary at ts.
            a = np.zeros((4, 4), dtype=float)
            b = np.zeros(4, dtype=float)
            # Layer 0
            a[0, 0] = cap[0] / dt + g_top + g_int[0]
            a[0, 1] = -g_int[0]
            b[0] = cap[0] / dt * t[0] + g_top * ts
            # Layers 1, 2
            for i in (1, 2):
                a[i, i - 1] = -g_int[i - 1]
                a[i, i] = cap[i] / dt + g_int[i - 1] + g_int[i]
                a[i, i + 1] = -g_int[i]
                b[i] = cap[i] / dt * t[i]
            # Layer 3 (insulated base)
            a[3, 2] = -g_int[2]
            a[3, 3] = cap[3] / dt + g_int[2]
            b[3] = cap[3] / dt * t[3]
            t_next = np.linalg.solve(a, b)
            if np.max(np.abs(t_next - t_new)) < 1e-10:
                t_new = t_next
                break
            t_new = t_next

        hfg = g_top * (ts - t_new[0])
        hfg_bot = g_int[0] * (t_new[0] - t_new[1])
        t = t_new
        rows.append({
            "time": step["time"],
            "pr": float(step["pr"]),
            "hfg": hfg,
            "hfg_bottom": hfg_bot,
            "tsoil_layer": float(t[0]),
        })
    return pd.DataFrame(rows)


def _make_pair_from_fourier(seed: int = 42, k_soil: float = 0.8, g_h: float = 15.0):
    gen = _load_generator()
    probe = registry.find_probe("energy/soil-heat-capacity-response")
    runs = {}
    for variant in ("low_cap", "high_cap"):
        forcing, static = gen.generate(seed, variant)
        table = _solve_4layer_fourier(forcing, static, k_soil=k_soil, g_h=g_h)
        case = Case(
            probe_id=f"{probe.id}@{variant}",
            seed=seed,
            forcing=forcing,
            static=static,
            spinup_steps=24,
            timestep=probe.timestep,
        )
        runs[variant] = RunResult(
            case=case,
            table=table,
            meta={"status": "ok"},
            wall_seconds=0.0,
        )
    return runs, probe


def test_generator_determinism_and_capacity_ratio():
    gen = _load_generator()
    f1, s1 = gen.generate(999, "low_cap")
    f2, s2 = gen.generate(999, "low_cap")
    assert f1.equals(f2)
    assert s1 == s2

    fh, sh = gen.generate(999, "high_cap")
    assert f1.equals(fh)
    assert math.isclose(
        sh["soil_heat_capacity_areal"] / s1["soil_heat_capacity_areal"],
        2.5,
        rel_tol=1e-12,
    )
    for key in (
        "soil_layer_depth_m",
        "soil_temperature_initial",
        "soil_porosity",
        "soil_water_content_initial",
        "canopy_capacity_mm",
    ):
        assert s1[key] == sh[key]
    assert s1["canopy_capacity_mm"] == 0.0


@pytest.mark.parametrize("seed", [42, 8820000, 8820001, 8820020, 8820044])
@pytest.mark.parametrize(
    "k_soil,g_h",
    [
        (0.15, 5.0),
        (0.15, 40.0),
        (0.8, 15.0),
        (2.5, 5.0),
        (2.5, 40.0),
    ],
)
def test_4layer_fourier_column_passes_across_parameter_sweep(
    seed: int, k_soil: float, g_h: float
):
    runs, probe = _make_pair_from_fourier(seed=seed, k_soil=k_soil, g_h=g_h)
    single_params = probe.criteria[0].params
    paired_params = probe.criteria[1].params
    for v in ("low_cap", "high_cap"):
        res_single = soil_heat_storage(runs[v], probe, single_params)
        assert res_single.status == PASS, res_single.message
    res = soil_heat_capacity_response(runs, probe, paired_params)
    assert res.status == PASS, res.message
    assert 0.38 <= res.diagnostics["dT_ratio"] <= 0.92
    assert res.diagnostics["energy_ratio"] >= 0.95
    assert res.diagnostics["f_high"] > res.diagnostics["f_low"]


def test_paired_closure_violation_fails():
    runs, probe = _make_pair_from_fourier(seed=42)
    # Corrupt high_cap hfg by +20 W m-2 during heating without changing T.
    tbl = runs["high_cap"].table.copy()
    tbl.loc[24:35, "hfg"] += 20.0
    runs["high_cap"] = RunResult(
        case=runs["high_cap"].case, table=tbl, meta={"status": "ok"}, wall_seconds=0.0
    )
    res = soil_heat_capacity_response(runs, probe, probe.criteria[1].params)
    assert res.status == FAIL
    assert "paired differential closure" in res.message


def test_excitation_guard_fails_on_zero_response():
    runs, probe = _make_pair_from_fourier(seed=42)
    for v in ("low_cap", "high_cap"):
        t0 = runs[v].case.static["soil_temperature_initial"]
        tbl = runs[v].table.copy()
        tbl["hfg"] = 0.0
        tbl["hfg_bottom"] = 0.0
        tbl["tsoil_layer"] = t0
        runs[v] = RunResult(
            case=runs[v].case, table=tbl, meta={"status": "ok"}, wall_seconds=0.0
        )
    res = soil_heat_capacity_response(runs, probe, probe.criteria[1].params)
    assert res.status == FAIL
    assert "excitation too weak" in res.message


def test_lower_and_upper_inertia_bounds_and_recovery_memory_and_nan():
    runs, probe = _make_pair_from_fourier(seed=42)
    params = probe.criteria[1].params

    # Non-finite value fails immediately.
    tbl_nan = runs["low_cap"].table.copy()
    tbl_nan.loc[30, "tsoil_layer"] = np.nan
    runs_nan = {
        "low_cap": RunResult(case=runs["low_cap"].case, table=tbl_nan, meta={}, wall_seconds=0.0),
        "high_cap": runs["high_cap"],
    }
    res_nan = soil_heat_capacity_response(runs_nan, probe, params)
    assert res_nan.status == FAIL
    assert "non-finite" in res_nan.message

    # Recovery memory failure when high_cap decays faster than low_cap after heating.
    tbl_fast = runs["high_cap"].table.copy()
    t0 = runs["high_cap"].case.static["soil_temperature_initial"]
    # Collapse high_cap recovery temperature back to t0 right after heating ends.
    tbl_fast.loc[36:, "tsoil_layer"] = t0
    runs_fast = {
        "low_cap": runs["low_cap"],
        "high_cap": RunResult(case=runs["high_cap"].case, table=tbl_fast, meta={}, wall_seconds=0.0),
    }
    res_rec = soil_heat_capacity_response(runs_fast, probe, params)
    assert res_rec.status == FAIL
    assert "recovery retention" in res_rec.message


def test_reference_baselines_and_isolation():
    probe = registry.find_probe("energy/soil-heat-capacity-response")
    seeds = gate_seeds(probe.id, 1)

    pass_report = run_model(registry.find_model("reference_soil_heat"), [probe], seeds)
    assert pass_report.probes[0].verdict == "PASS", pass_report.probes[0].failing

    for isolated in (
        "reference_capacity_blind_cheater",
        "reference_zero_soil_response",
        "reference_overdamped_soil",
    ):
        rep = run_model(registry.find_model(isolated), [probe], seeds)
        assert rep.probes[0].verdict == "FAIL"
        assert rep.probes[0].failing == ["soil_heat_capacity_response"]

    rep_raw = run_model(registry.find_model("reference_capacity_blind"), [probe], seeds)
    assert rep_raw.probes[0].verdict == "FAIL"
    assert "soil_heat_storage" in rep_raw.probes[0].failing
    assert "soil_heat_capacity_response" in rep_raw.probes[0].failing
