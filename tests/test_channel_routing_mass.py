"""Unit and physics tests for momentum/channel-routing-mass."""

from __future__ import annotations

import importlib.util
import math

import numpy as np
import pandas as pd
import pytest

from hydroturing import criteria, harness, registry
from hydroturing.criteria.channel_mass import (
    _manning_wave_celerity,
    _rectangular_normal_depth,
)
from hydroturing.protocol import Case, RunResult


def _load_generator():
    probe = registry.find_probe("momentum/channel-routing-mass")
    path = probe.path / probe.generator
    spec = importlib.util.spec_from_file_location("channel_routing_mass_gen", path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _synthetic_run(
    df: pd.DataFrame,
    static: dict,
    dis: np.ndarray,
    channel_mm: np.ndarray,
    seed: int = 101,
    variant: str = "reference",
) -> RunResult:
    table = pd.DataFrame(
        {
            "time": df["time"],
            "dis": dis,
            "channel": channel_mm,
        }
    )
    case = Case(
        probe_id=f"momentum/channel-routing-mass@{variant}",
        seed=seed,
        forcing=df,
        static=static,
        spinup_steps=5 * 24,
        timestep="PT1H",
    )
    return RunResult(case=case, table=table, meta={"status": "ok"}, wall_seconds=0.0)


def test_generator_determinism_and_variant_invariants():
    gen = _load_generator()
    df_r1, st_r1 = gen.generate(42, "reference")
    df_r2, st_r2 = gen.generate(42, "reference")
    df_rough, st_rough = gen.generate(42, "rough")

    pd.testing.assert_frame_equal(df_r1, df_r2)
    assert st_r1 == st_r2
    assert len(df_r1) == 10 * 24
    pd.testing.assert_frame_equal(df_r1, df_rough)

    # Dry land-surface forcing so full-catchment routers isolate the reach.
    assert (df_r1["pr"] == 0.0).all()
    assert (df_r1["pet"] == 0.0).all()
    assert np.isclose(st_rough["manning_n"] / st_r1["manning_n"], 1.8, rtol=1e-4)
    for key in ("area_km2", "width_m", "cross_section_shape", "slope", "reach_length_m"):
        assert st_r1[key] == st_rough[key]

    with pytest.raises(ValueError):
        gen.generate(42, "bad_variant")


def test_reference_muskingum_cunge_exact_closure_and_pass():
    probe = registry.find_probe("momentum/channel-routing-mass")
    model = registry.find_model("reference_muskingum_cunge")
    for seed in (1001, 1002, 1003):
        outcome = harness.run_probe(model, probe, seeds=[seed])
        assert outcome.verdict == "PASS", outcome.criteria
        closure_res = next(c for c in outcome.criteria if c.name == "closure")
        mass_res = next(c for c in outcome.criteria if c.name == "channel_routing_mass")
        assert closure_res.value is not None and closure_res.value < 1e-10
        assert mass_res.value is not None and 1.30 < mass_res.value < 1.55


@pytest.mark.parametrize(
    "model_name,expected_criterion",
    [
        ("reference_cancelling_channel_bias", "closure"),
        ("reference_unstable_muskingum", "channel_routing_mass"),
        ("reference_storage_cheat_router", "channel_routing_mass"),
        ("reference_roughness_blind_router", "channel_routing_mass"),
    ],
)
def test_must_fail_only_controls_are_isolated(model_name, expected_criterion):
    probe = registry.find_probe("momentum/channel-routing-mass")
    model = registry.find_model(model_name)
    for seed in (101, 102):
        outcome = harness.run_probe(model, probe, seeds=[seed])
        assert outcome.verdict == "FAIL"
        failed = {c.name for c in outcome.criteria if not c.passed}
        assert failed == {expected_criterion}


def test_mass_leaky_reach_fails_closure():
    probe = registry.find_probe("momentum/channel-routing-mass")
    model = registry.find_model("reference_reach_mass_leaky")
    outcome = harness.run_probe(model, probe, seeds=[101, 102])
    assert outcome.verdict == "FAIL"
    closure_res = next(c for c in outcome.criteria if c.name == "closure")
    assert not closure_res.passed


def test_independent_classical_three_point_muskingum_cunge_passes():
    """Verify an independent classical 3-point sub-reached Muskingum-Cunge solver
    (X in [0, 0.5], C0 >= 0, C2 >= 0) passes both closure and channel_routing_mass.
    """
    gen = _load_generator()
    probe = registry.find_probe("momentum/channel-routing-mass")
    closure_fn = criteria.get("closure")
    mass_fn = criteria.get("channel_routing_mass")
    closure_params = next(c.params for c in probe.criteria if c.name == "closure")
    mass_params = next(c.params for c in probe.criteria if c.name == "channel_routing_mass")

    for seed in (201, 202, 203):
        runs = {}
        for variant in ("reference", "rough"):
            df, st = gen.generate(seed, variant)
            q_in = df["q_in"].to_numpy(dtype=float)
            dt_s = 3600.0
            width = st["width_m"]
            slope = st["slope"]
            n_val = st["manning_n"]
            length_m = st["reach_length_m"]
            area_km2 = st["area_km2"]

            q_ref = float(0.5 * (q_in.min() + q_in.max()))
            c_ref = _manning_wave_celerity(q_ref, width, slope, n_val)
            d_ref = q_ref / (2.0 * width * slope)

            # Choose sub-reach length dx >= 2*D/c so X = 0.5 - D/(c*dx) >= 0,
            # and sub-step dt_sub so C0 = (dt_sub - 2 K X) / denom >= 0 and C2 >= 0.
            dx_min = max(2.2 * d_ref / c_ref, 800.0)
            n_sub_reach = max(4, int(length_m // dx_min))
            dx = length_m / n_sub_reach
            k_s = dx / c_ref
            x_w = max(0.0, min(0.45, 0.5 - d_ref / (c_ref * dx)))
            # Keep 2*K*X <= dt_sub <= 2*K*(1-X) whenever possible.
            dt_lo = max(2.0 * k_s * x_w, 60.0)
            dt_hi = max(2.0 * k_s * (1.0 - x_w), dt_lo)
            dt_target = 0.5 * (dt_lo + dt_hi)
            m_sub = max(1, round(dt_s / dt_target))
            dt_sub = dt_s / m_sub
            denom = 2.0 * k_s * (1.0 - x_w) + dt_sub
            c0 = (dt_sub - 2.0 * k_s * x_w) / denom
            c1 = (dt_sub + 2.0 * k_s * x_w) / denom
            c2 = (2.0 * k_s * (1.0 - x_w) - dt_sub) / denom
            assert c0 >= -1e-12 and c1 >= 0.0 and c2 >= -1e-12

            q0 = float(q_in[0])
            h0 = _rectangular_normal_depth(q0, width, slope, n_val)
            vol = width * h0 * length_m
            prev_in = np.full(n_sub_reach, q0, dtype=float)
            prev_out = np.full(n_sub_reach, q0, dtype=float)
            dis_out = np.zeros(len(q_in), dtype=float)
            ch_mm = np.zeros(len(q_in), dtype=float)

            for t in range(len(q_in)):
                out_acc = 0.0
                for _ in range(m_sub):
                    up = float(q_in[t])
                    for j in range(n_sub_reach):
                        o_new = c0 * up + c1 * prev_in[j] + c2 * prev_out[j]
                        prev_in[j] = up
                        prev_out[j] = o_new
                        up = o_new
                    vol += (float(q_in[t]) - up) * dt_sub
                    out_acc += up
                dis_out[t] = out_acc / m_sub
                ch_mm[t] = vol / (area_km2 * 1.0e3)

            run = _synthetic_run(df, st, dis_out, ch_mm, seed=seed, variant=variant)
            c_res = closure_fn(run, probe, closure_params)
            assert c_res.passed, f"{variant}: {c_res.message}"
            runs[variant] = run

        m_res = mass_fn(runs, probe, mass_params)
        assert m_res.passed, m_res.message


def test_independent_hayami_convolution_ring_router_passes():
    """Verify a baseflow-linearized Hayami/RVIC convolution ring router passes."""
    gen = _load_generator()
    probe = registry.find_probe("momentum/channel-routing-mass")
    closure_fn = criteria.get("closure")
    mass_fn = criteria.get("channel_routing_mass")
    closure_params = next(c.params for c in probe.criteria if c.name == "closure")
    mass_params = next(c.params for c in probe.criteria if c.name == "channel_routing_mass")

    for seed in (301, 302, 303):
        runs = {}
        for variant in ("reference", "rough"):
            df, st = gen.generate(seed, variant)
            q_in = df["q_in"].to_numpy(dtype=float)
            dt_s = 3600.0
            q0 = float(q_in[0])
            c0 = _manning_wave_celerity(q0, st["width_m"], st["slope"], st["manning_n"])
            d0 = q0 / (2.0 * st["width_m"] * st["slope"])
            length_m = st["reach_length_m"]

            # Discrete inverse-Gaussian / Hayami impulse response (as in RVIC).
            lags = np.arange(1, 96, dtype=float) * dt_s
            h_pdf = (
                length_m
                / (2.0 * np.sqrt(math.pi * d0 * (lags ** 3)))
                * np.exp(-((length_m - c0 * lags) ** 2) / (4.0 * d0 * lags))
            )
            uh = h_pdf / h_pdf.sum()

            n_steps = len(q_in)
            dis_out = np.zeros(n_steps, dtype=float)
            ring = np.zeros(len(uh), dtype=float)
            # Initialize ring at steady base flow q0.
            tail_cum = np.cumsum(uh[::-1])[::-1]
            ring[:] = q0 * tail_cum
            ch_mm = np.zeros(n_steps, dtype=float)

            for t in range(n_steps):
                ring += q_in[t] * uh
                out = float(ring[0])
                ring[:-1] = ring[1:]
                ring[-1] = 0.0
                dis_out[t] = out
                ch_mm[t] = float(ring.sum() * dt_s) / (st["area_km2"] * 1.0e3)

            run = _synthetic_run(df, st, dis_out, ch_mm, seed=seed, variant=variant)
            c_res = closure_fn(run, probe, closure_params)
            assert c_res.passed, f"{variant}: {c_res.message}"
            runs[variant] = run

        m_res = mass_fn(runs, probe, mass_params)
        assert m_res.passed, m_res.message


def test_criterion_rejects_nan_and_negative_storage():
    gen = _load_generator()
    probe = registry.find_probe("momentum/channel-routing-mass")
    df_r, st_r = gen.generate(77, "reference")
    df_g, st_g = gen.generate(77, "rough")
    fn = criteria.get("channel_routing_mass")
    params = next(c.params for c in probe.criteria if c.name == "channel_routing_mass")

    n = len(df_r)
    dis_ok = df_r["q_in"].to_numpy(dtype=float).copy()
    ch_ok = np.full(n, 5.0)

    # NaN in channel storage must fail cleanly.
    ch_nan = ch_ok.copy()
    ch_nan[140] = np.nan
    res_nan = fn(
        {
            "reference": _synthetic_run(df_r, st_r, dis_ok, ch_nan, 77, "reference"),
            "rough": _synthetic_run(df_g, st_g, dis_ok, ch_ok, 77, "rough"),
        },
        probe,
        params,
    )
    assert not res_nan.passed
    assert "non-finite" in res_nan.message

    # Negative channel storage must fail cleanly.
    ch_neg = ch_ok.copy()
    ch_neg[140] = -0.2
    res_neg = fn(
        {
            "reference": _synthetic_run(df_r, st_r, dis_ok, ch_neg, 77, "reference"),
            "rough": _synthetic_run(df_g, st_g, dis_ok, ch_ok, 77, "rough"),
        },
        probe,
        params,
    )
    assert not res_neg.passed
    assert "negative channel storage" in res_neg.message
