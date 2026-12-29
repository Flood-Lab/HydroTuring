"""Tests for energy/vpd-evaporative-response and penman_monteith_vpd_response."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from hydroturing import criteria, registry
from hydroturing.criteria import FAIL as CRIT_FAIL
from hydroturing.criteria import PASS as CRIT_PASS
from hydroturing.harness import run_model
from hydroturing.protocol import Case, RunResult
from hydroturing.scoring import FAIL, PASS
from hydroturing.seeds import gate_seeds

REPO_ROOT = Path(__file__).resolve().parents[1]
PROBE_ID = "energy/vpd-evaporative-response"


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


GEN = _load_module(
    "vpd_evaporative_response_gen",
    REPO_ROOT / "probes" / "energy" / "vpd-evaporative-response" / "generate.py",
)
PM_ADAPTER = _load_module(
    "reference_penman_monteith_adapter_test",
    REPO_ROOT / "models" / "reference_penman_monteith" / "ht_adapter.py",
)


def _independent_linearized_pm_table(
    forcing: pd.DataFrame, static: dict, *, albedo: float = 0.16, rs: float = 55.0
) -> pd.DataFrame:
    """Independent textbook linearized Penman-Monteith solver (separate albedo & rs).

    Uses a distinct surface albedo (0.16 vs 0.22), surface resistance (55 s/m vs
    30 s/m), bulk transfer coefficient (0.0055 vs 0.0045), and linearized
    radiative conductance around air temperature (zero soil thermal lag, G = 0),
    coupled to exact gray-body rlus and exact water bucket conservation.
    """
    eps = float(static["eps"])
    soil_cap = float(static.get("soil_capacity_mm", 300.0))
    dt_days = 1.0 / 24.0
    sigma = 5.670374419e-8
    cp = 1004.67
    r_dry = 287.05
    eps_w = 0.62198

    mrso = 0.85 * soil_cap
    rows = []
    for rec in forcing.to_dict("records"):
        pr = float(rec["pr"])
        tas_c = float(rec["tas"])
        ta_k = tas_c + 273.15
        rsds = float(rec["rsds"])
        rlds = float(rec["rlds"])
        huss = float(rec["huss"])
        wind = float(rec["sfcWind"])
        ps = float(rec["ps"])

        rho_a = ps / (r_dry * ta_k)
        lam = 2.501e6 - 2361.0 * tas_c
        gamma = (cp * ps) / (eps_w * lam)
        es = 610.94 * np.exp((17.625 * tas_c) / (tas_c + 243.04))
        ea = (huss * ps) / (eps_w + (1.0 - eps_w) * huss)
        delta = es * 17.625 * 243.04 / ((tas_c + 243.04) ** 2)

        ra = 1.0 / (0.0055 * max(wind, 0.2))
        r_iso = (1.0 - albedo) * rsds + eps * (rlds - sigma * ta_k**4)
        g_r = 4.0 * eps * sigma * ta_k**3
        g_h = rho_a * cp / ra
        g_le = rho_a * cp / (gamma * (ra + rs))

        # Exact linearized balance: r_iso = (g_r + g_h + g_le*delta)*dT + g_le*(es - ea)
        dt_skin = (r_iso - g_le * (es - ea)) / (g_r + g_h + g_le * delta)
        ts = ta_k + dt_skin
        rlu = eps * sigma * ts**4 + (1.0 - eps) * rlds
        h_flux = g_h * (ts - ta_k)
        le = (1.0 - albedo) * rsds + rlds - rlu - h_flux  # G = 0, exact First-Law!
        evspsbl = le * 86400.0 / lam

        mrso_new = mrso + (pr - evspsbl) * dt_days
        if mrso_new > soil_cap:
            mrro = (mrso_new - soil_cap) / dt_days
            mrso = soil_cap
        else:
            mrro = 0.0
            mrso = max(0.0, mrso_new)

        rows.append(
            {
                "time": rec["time"],
                "pr": pr,
                "evspsbl": evspsbl,
                "mrro": mrro,
                "hfls": le,
                "hfss": h_flux,
                "hfg": 0.0,
                "rlus": rlu,
                "mrso": mrso,
                "snw": 0.0,
                "canopy": 0.0,
                "ts": ts,
            }
        )
    return pd.DataFrame(rows)


def _wrap_runs(seed: int, tables: dict[str, pd.DataFrame]) -> dict[str, RunResult]:
    runs: dict[str, RunResult] = {}
    for variant, table in tables.items():
        forcing, static = GEN.generate(seed, variant=variant)
        case = Case(
            probe_id=f"{PROBE_ID}@{variant}",
            seed=seed,
            timestep="PT1H",
            forcing=forcing,
            static=static,
            spinup_steps=5 * 24,
        )
        runs[variant] = RunResult(
            case=case,
            table=table,
            meta={"status": "ok"},
            wall_seconds=0.0,
        )
    return runs


def test_generator_deterministic_and_clausius_clapeyron_positive():
    f1, s1 = GEN.generate(12345, variant="humid")
    f2, s2 = GEN.generate(12345, variant="humid")
    pd.testing.assert_frame_equal(f1, f2)
    assert s1 == s2
    assert len(f1) == (5 + 10) * 24

    f_dry, s_dry = GEN.generate(12345, variant="dry_air")
    f_win, s_win = GEN.generate(12345, variant="windy_dry")
    assert s1 == s_dry == s_win
    for col in ("time", "pr", "tas", "pet", "rsds", "rlds", "ps"):
        pd.testing.assert_series_equal(f1[col], f_dry[col])
        pd.testing.assert_series_equal(f_dry[col], f_win[col])

    # Exact Clausius-Clapeyron sub-saturation and orthogonal VPD / wind steps.
    for df in (f1, f_dry, f_win):
        es = GEN.saturation_vapor_pressure_pa(df["tas"].to_numpy())
        ea = (df["huss"].to_numpy() * df["ps"].to_numpy()) / (
            GEN.EPSILON_WATER + (1.0 - GEN.EPSILON_WATER) * df["huss"].to_numpy()
        )
        assert np.all(ea > 0.0)
        assert np.all(es - ea > 100.0)
    assert float(f_dry["huss"].mean()) < float(f1["huss"].mean())
    assert np.allclose(f_win["huss"], f_dry["huss"])
    assert np.allclose(f_win["sfcWind"] / f_dry["sfcWind"], 5.0 / 1.5)


def test_reference_penman_monteith_passes():
    probe = registry.find_probe(PROBE_ID)
    model = registry.find_model("reference_penman_monteith")
    report = run_model(model, [probe], gate_seeds(probe.id, 1))
    outcome = report.probes[0]
    assert outcome.verdict == PASS, outcome.failing


@pytest.mark.parametrize(
    "model_name",
    [
        "reference_vpd_blind",
        "reference_wind_blind",
        "reference_vpd_inverted",
        "reference_pm_energy_unbalanced",
    ],
)
def test_adversarial_controls_fail_only_penman_monteith_criterion(model_name: str):
    probe = registry.find_probe(PROBE_ID)
    model = registry.find_model(model_name)
    report = run_model(model, [probe], gate_seeds(probe.id, 1))
    outcome = report.probes[0]
    assert outcome.verdict == FAIL
    assert list(outcome.failing) == ["penman_monteith_vpd_response"]


@pytest.mark.parametrize(
    ("rs_s_m", "ch_coeff"),
    [(0.0, 0.0045), (40.0, 0.0045), (120.0, 0.0045), (30.0, 0.003), (30.0, 0.006)],
)
def test_parameter_sweep_across_surface_resistance_and_conductance(
    rs_s_m: float, ch_coeff: float
):
    probe = registry.find_probe(PROBE_ID)
    crit_spec = next(c for c in probe.criteria if c.name == "penman_monteith_vpd_response")
    fn = criteria.get("penman_monteith_vpd_response")

    tables = {}
    for variant in ("humid", "dry_air", "windy_dry"):
        forcing, static = GEN.generate(777, variant=variant)
        rows = PM_ADAPTER.solve_column(
            forcing.astype(str).to_dict("records"),
            static,
            mode="exact",
            rs_s_m=rs_s_m,
            ch_coeff=ch_coeff,
        )
        df = pd.DataFrame(rows)
        for col in df.columns:
            if col != "time":
                df[col] = df[col].astype(float)
        tables[variant] = df

    res = fn(_wrap_runs(777, tables), probe, crit_spec.params)
    assert res.status == CRIT_PASS, res.message


def test_independent_linearized_penman_monteith_solver_passes():
    probe = registry.find_probe(PROBE_ID)
    crit_spec = next(c for c in probe.criteria if c.name == "penman_monteith_vpd_response")
    fn = criteria.get("penman_monteith_vpd_response")

    tables = {
        variant: _independent_linearized_pm_table(*GEN.generate(2025, variant=variant))
        for variant in ("humid", "dry_air", "windy_dry")
    }
    res = fn(_wrap_runs(2025, tables), probe, crit_spec.params)
    assert res.status == CRIT_PASS, res.message


def test_open_water_aerodynamic_ceiling_rejects_unphysical_le_spike():
    probe = registry.find_probe(PROBE_ID)
    crit_spec = next(c for c in probe.criteria if c.name == "penman_monteith_vpd_response")
    fn = criteria.get("penman_monteith_vpd_response")

    tables = {
        variant: _independent_linearized_pm_table(*GEN.generate(99, variant=variant))
        for variant in ("humid", "dry_air", "windy_dry")
    }
    # Inject a huge (+400 W m-2) energy-balanced latent heat jump on dry_air
    # and windy_dry so First-Law energy still closes while exceeding open-water scaling.
    for v in ("dry_air", "windy_dry"):
        tables[v]["hfls"] = tables[v]["hfls"] + 400.0
        tables[v]["evspsbl"] = tables[v]["evspsbl"] + 400.0 * 86400.0 / 2.45e6
        tables[v]["hfss"] = tables[v]["hfss"] - 400.0

    res = fn(_wrap_runs(99, tables), probe, crit_spec.params)
    assert res.status == CRIT_FAIL
    assert "open-water aerodynamic bound" in res.message


def test_non_finite_and_supersaturated_guards():
    probe = registry.find_probe(PROBE_ID)
    crit_spec = next(c for c in probe.criteria if c.name == "penman_monteith_vpd_response")
    fn = criteria.get("penman_monteith_vpd_response")

    tables = {
        variant: _independent_linearized_pm_table(*GEN.generate(42, variant=variant))
        for variant in ("humid", "dry_air", "windy_dry")
    }
    runs = _wrap_runs(42, tables)

    # Non-finite output value
    bad_tables = {k: v.copy() for k, v in tables.items()}
    bad_tables["dry_air"].loc[200, "hfls"] = np.nan
    res_nan = fn(_wrap_runs(42, bad_tables), probe, crit_spec.params)
    assert res_nan.status == CRIT_FAIL
    assert "non-finite" in res_nan.message

    # Super-saturated forcing (ea >= es -> VPD <= 0)
    bad_forcing = runs["humid"].case.forcing.copy()
    bad_forcing["huss"] = 0.05  # far above saturation at ~23 degC
    bad_case = Case(
        probe_id=runs["humid"].case.probe_id,
        seed=42,
        timestep="PT1H",
        forcing=bad_forcing,
        static=runs["humid"].case.static,
        spinup_steps=5 * 24,
    )
    runs_sat = dict(runs)
    runs_sat["humid"] = RunResult(
        case=bad_case,
        table=tables["humid"],
        meta={"status": "ok"},
        wall_seconds=0.0,
    )
    res_sat = fn(runs_sat, probe, crit_spec.params)
    assert res_sat.status == CRIT_FAIL
    assert "Clausius-Clapeyron" in res_sat.message
