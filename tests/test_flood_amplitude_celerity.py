"""Unit and integration tests for momentum/flood-amplitude-celerity."""

from __future__ import annotations

import importlib.util

import numpy as np
import pandas as pd
import pytest

from hydroturing import registry
from hydroturing.criteria.base import FAIL, PASS
from hydroturing.criteria.flood_amplitude import (
    flood_amplitude_celerity,
    kinematic_wave_travel_time_hours,
    manning_normal_depth,
)
from hydroturing.harness import run_probe
from hydroturing.protocol import Case, RunResult
from hydroturing.scoring import PASS as VERDICT_PASS
from hydroturing.spec import REPO_ROOT

PROBE_ID = "momentum/flood-amplitude-celerity"
GEN_PATH = REPO_ROOT / "probes" / "momentum" / "flood-amplitude-celerity" / "generate.py"


def _load_gen():
    spec = importlib.util.spec_from_file_location("gen_flood_amp", GEN_PATH)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _shift_series(arr: np.ndarray, base: float, delay_h: float) -> np.ndarray:
    whole = int(np.floor(delay_h))
    frac = delay_h - whole
    out = np.full_like(arr, base, dtype=float)
    for i in range(len(arr)):
        ia = i - whole
        ib = ia - 1
        qa = arr[ia] if ia >= 0 else base
        qb = arr[ib] if ib >= 0 else base
        out[i] = (1.0 - frac) * qa + frac * qb
    return out


def _synthetic_runs(
    *,
    delay_small_h: float | None = None,
    delay_large_h: float | None = None,
    seed: int = 11,
    static_mismatch: bool = False,
    inject_nan: str | None = None,
) -> tuple[dict[str, RunResult], object]:
    gen = _load_gen()
    probe = registry.find_probe(PROBE_ID)
    runs: dict[str, RunResult] = {}

    f_small, st_small = gen.generate(seed, "small_wave")
    f_large, st_large = gen.generate(seed, "large_wave")
    if static_mismatch:
        st_large = dict(st_large, slope=st_large["slope"] * 1.1)

    spin = gen.SPINUP_DAYS * 24
    base_q = float(f_small["q_in"].iloc[0])
    exp_s = kinematic_wave_travel_time_hours(
        f_small["q_in"].iloc[spin:].to_numpy(float), base_q, st_small
    )
    exp_l = kinematic_wave_travel_time_hours(
        f_large["q_in"].iloc[spin:].to_numpy(float), base_q, st_small
    )
    ds = exp_s if delay_small_h is None else delay_small_h
    dl = exp_l if delay_large_h is None else delay_large_h

    for name, f, st, delay in (
        ("small_wave", f_small, st_small, ds),
        ("large_wave", f_large, st_large, dl),
    ):
        dis = _shift_series(f["q_in"].to_numpy(float), base_q, delay)
        table = pd.DataFrame({"time": f["time"], "dis": dis})
        if inject_nan == name:
            table.loc[spin + 5, "dis"] = np.nan
        case = Case(
            probe_id=f"{PROBE_ID}@{name}",
            seed=seed,
            timestep="PT1H",
            spinup_steps=spin,
            forcing=f,
            static=st,
        )
        runs[name] = RunResult(case=case, table=table, meta={"status": "ok"}, wall_seconds=0.05)
    return runs, probe


def test_generator_determinism_and_identical_geometry_and_baseflow():
    gen = _load_gen()
    f_s1, st_s1 = gen.generate(999, "small_wave")
    f_s2, st_s2 = gen.generate(999, "small_wave")
    f_l, st_l = gen.generate(999, "large_wave")

    assert f_s1.equals(f_s2)
    assert st_s1 == st_s2 == st_l
    assert len(f_s1) == gen.N_STEPS

    spin = gen.SPINUP_DAYS * 24
    assert np.allclose(f_s1["q_in"].iloc[:spin], f_l["q_in"].iloc[:spin])
    # Exact 20x ratio between large_wave (3.00) and small_wave (0.15) pulses.
    assert float(f_l["_pulse"].sum()) == pytest.approx(20.0 * float(f_s1["_pulse"].sum()), rel=1e-12)


def test_manning_normal_depth_and_kinematic_speed_ratio():
    w, s, n = 30.0, 8.0e-4, 0.03
    q = 40.0
    h = manning_normal_depth(q, w, s, n)
    area = w * h
    q_check = area * (area / (w + 2.0 * h)) ** (2.0 / 3.0) * (s ** 0.5) / n
    assert q_check == pytest.approx(q, rel=1e-10)

    gen = _load_gen()
    f_s, st = gen.generate(7, "small_wave")
    f_l, _ = gen.generate(7, "large_wave")
    spin = gen.SPINUP_DAYS * 24
    q0 = float(f_s["q_in"].iloc[0])
    t_s = kinematic_wave_travel_time_hours(f_s["q_in"].iloc[spin:].to_numpy(float), q0, st)
    t_l = kinematic_wave_travel_time_hours(f_l["q_in"].iloc[spin:].to_numpy(float), q0, st)
    assert 1.20 < (t_s / t_l) < 1.28


def test_criterion_passes_exact_manning_ratio_and_rejects_linear_inverted_and_overshoot():
    runs_ok, probe = _synthetic_runs()
    res_ok = flood_amplitude_celerity(runs_ok, probe, {})
    assert res_ok.status == PASS
    assert abs(res_ok.diagnostics["relative_residual"]) < 1e-4

    # Linear router: equal travel times -> FAIL
    runs_lin, _ = _synthetic_runs(delay_small_h=7.0, delay_large_h=7.0)
    res_lin = flood_amplitude_celerity(runs_lin, probe, {})
    assert res_lin.status == FAIL
    assert "did not speed up" in res_lin.message

    # Inverted router: larger wave slower -> FAIL
    runs_inv, _ = _synthetic_runs(delay_small_h=6.0, delay_large_h=8.0)
    res_inv = flood_amplitude_celerity(runs_inv, probe, {})
    assert res_inv.status == FAIL
    assert res_inv.diagnostics["observed_speed_ratio"] < 1.0

    # Right direction, wrong exponent (overshoots Manning ratio by > 5%) -> FAIL
    runs_over, _ = _synthetic_runs(delay_small_h=8.0, delay_large_h=5.0)
    res_over = flood_amplitude_celerity(runs_over, probe, {})
    assert res_over.status == FAIL
    assert "differs from Manning expectation" in res_over.message


def test_criterion_rejects_nans_short_travel_time_and_geometry_mismatch():
    runs_nan, probe = _synthetic_runs(inject_nan="large_wave")
    res_nan = flood_amplitude_celerity(runs_nan, probe, {})
    assert res_nan.status == FAIL
    assert "non-finite" in res_nan.message

    runs_fast, _ = _synthetic_runs(delay_small_h=0.1, delay_large_h=0.08)
    res_fast = flood_amplitude_celerity(runs_fast, probe, {})
    assert res_fast.status == FAIL
    assert "not above" in res_fast.message

    runs_bad_static, _ = _synthetic_runs(static_mismatch=True)
    with pytest.raises(ValueError, match="byte-identical static"):
        flood_amplitude_celerity(runs_bad_static, probe, {})


def test_linear_celerity_router_passes_sibling_momentum_probes_and_fails_here_only():
    lin = registry.find_model("reference_linear_celerity_router")
    for other_id in (
        "momentum/slope-roughness-monotonicity",
        "momentum/passive-reach-attenuation",
    ):
        other_probe = registry.find_probe(other_id)
        outcome = run_probe(lin, other_probe, seeds=[42, 43])
        assert outcome.verdict == VERDICT_PASS, f"expected PASS on {other_id}, got {outcome.failing}"

    amp_probe = registry.find_probe(PROBE_ID)
    outcome = run_probe(lin, amp_probe, seeds=[42, 43])
    assert outcome.failing == ["flood_amplitude_celerity"]
