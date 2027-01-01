"""Unit and physics tests for mass/infiltration-ponding-response."""

from __future__ import annotations

import importlib.util

import numpy as np
import pandas as pd
import pytest

from hydroturing import criteria, harness, registry
from hydroturing.protocol import Case, RunResult


def _load_generator():
    probe = registry.find_probe("mass/infiltration-ponding-response")
    path = probe.path / probe.generator
    spec = importlib.util.spec_from_file_location("infilt_ponding_gen", path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _synthetic_run(
    df: pd.DataFrame,
    static: dict,
    mrro: np.ndarray,
    evspsbl: np.ndarray,
    mrso: np.ndarray,
    seed: int = 101,
    variant: str = "ponding",
) -> RunResult:
    table = pd.DataFrame(
        {
            "time": df["time"],
            "pr": df["pr"],
            "evspsbl": evspsbl,
            "mrro": mrro,
            "mrso": mrso,
            "snw": np.zeros(len(df)),
            "canopy": np.zeros(len(df)),
        }
    )
    case = Case(
        probe_id=f"mass/infiltration-ponding-response@{variant}",
        seed=seed,
        forcing=df,
        static=static,
        spinup_steps=365,
        timestep="PT1D",
    )
    return RunResult(case=case, table=table, meta={"status": "ok"}, wall_seconds=0.0)


def test_generator_determinism_and_variant_invariants():
    gen = _load_generator()
    df_p1, st_p1 = gen.generate(42, "ponding")
    df_p2, st_p2 = gen.generate(42, "ponding")
    df_s, st_s = gen.generate(42, "sub_ponding")

    pd.testing.assert_frame_equal(df_p1, df_p2)
    assert st_p1 == st_p2 == st_s
    assert len(df_p1) == 365 + 120
    assert (df_p1["tas"] > 10.0).all()

    # Background forcing and phase labels must match byte-for-byte.
    pd.testing.assert_series_equal(df_p1["tas"], df_s["tas"])
    pd.testing.assert_series_equal(df_p1["pet"], df_s["pet"])
    pd.testing.assert_series_equal(df_p1["_phase"], df_s["_phase"])

    phase = df_p1["_phase"].to_numpy()
    storm = (phase == "early_storm") | (phase == "late_storm")
    assert np.allclose(df_p1.loc[~storm, "pr"], df_s.loc[~storm, "pr"])
    assert (df_p1.loc[phase == "pre_storm", "pr"] == 0.0).all()
    assert (df_p1.loc[phase == "recession", "pr"] == 0.0).all()

    # Constant storm rates and intensity ratio > 2.5.
    r_pond = df_p1.loc[storm, "pr"].to_numpy()
    r_sub = df_s.loc[storm, "pr"].to_numpy()
    assert np.allclose(r_pond, r_pond[0])
    assert np.allclose(r_sub, r_sub[0])
    assert r_pond[0] / r_sub[0] > 3.5

    with pytest.raises(ValueError):
        gen.generate(42, "unknown_variant")


def test_green_ampt_reference_exact_mass_and_ponding_physics():
    probe = registry.find_probe("mass/infiltration-ponding-response")
    model = registry.find_model("reference_green_ampt")
    for seed in (1001, 1002, 1003):
        outcome = harness.run_probe(model, probe, seeds=[seed])
        assert outcome.verdict == "PASS"
        closure_res = next(c for c in outcome.criteria if c.name == "closure")
        ponding_res = next(c for c in outcome.criteria if c.name == "infiltration_ponding")
        assert closure_res.value is not None and closure_res.value < 1e-10
        assert ponding_res.value is not None and ponding_res.value > 0.14


@pytest.mark.parametrize(
    "model_name",
    ["reference_bucket", "flex_lumped", "flex_topo", "sacsma_snow17"],
)
def test_all_four_physical_references_pass(model_name):
    probe = registry.find_probe("mass/infiltration-ponding-response")
    model = registry.find_model(model_name)
    outcome = harness.run_probe(model, probe, seeds=[101, 102, 103])
    assert outcome.verdict == "PASS"


@pytest.mark.parametrize(
    "model_name,expected_criterion",
    [
        ("reference_linear_infiltrator", "infiltration_ponding"),
        ("reference_constant_phi", "infiltration_ponding"),
        ("reference_ponding_inverted", "infiltration_ponding"),
        ("reference_phase_cancelling_infilt", "closure"),
    ],
)
def test_must_fail_only_controls_are_isolated(model_name, expected_criterion):
    probe = registry.find_probe("mass/infiltration-ponding-response")
    model = registry.find_model(model_name)
    for seed in (101, 102):
        outcome = harness.run_probe(model, probe, seeds=[seed])
        assert outcome.verdict == "FAIL"
        failed = {c.name for c in outcome.criteria if not c.passed}
        assert failed == {expected_criterion}


def test_criterion_rejects_nan_and_negative_cumulative_infiltration():
    gen = _load_generator()
    probe = registry.find_probe("mass/infiltration-ponding-response")
    df_p, st = gen.generate(77, "ponding")
    df_s, _ = gen.generate(77, "sub_ponding")
    fn = criteria.get("infiltration_ponding")
    params = next(c.params for c in probe.criteria if c.name == "infiltration_ponding")

    n = len(df_p)
    zero = np.zeros(n)
    mrso_ok = np.full(n, 80.0)

    # NaN in runoff must fail cleanly rather than pass or crash.
    mrro_nan = np.full(n, 1.0)
    mrro_nan[380] = np.nan
    res_nan = fn(
        {
            "ponding": _synthetic_run(df_p, st, mrro_nan, zero, mrso_ok, 77, "ponding"),
            "sub_ponding": _synthetic_run(df_s, st, zero, zero, mrso_ok, 77, "sub_ponding"),
        },
        probe,
        params,
    )
    assert not res_nan.passed
    assert "non-finite" in res_nan.message

    # Sudden soil-storage collapse during late_storm (negative cumulative infiltration).
    mrso_drop = np.full(n, 100.0)
    phase = df_p["_phase"].to_numpy()
    mrso_drop[phase == "early_storm"] = 180.0
    mrso_drop[phase == "late_storm"] = 20.0
    mrso_drop[phase == "recession"] = 20.0
    mrro_fake = np.where(phase == "late_storm", df_p["pr"].to_numpy() * 0.9, 0.0)
    res_drop = fn(
        {
            "ponding": _synthetic_run(df_p, st, mrro_fake, zero, mrso_drop, 77, "ponding"),
            "sub_ponding": _synthetic_run(df_s, st, zero, zero, mrso_ok, 77, "sub_ponding"),
        },
        probe,
        params,
    )
    assert not res_drop.passed
    assert "cumulative storm infiltration dropped" in res_drop.message


def test_independent_horton_infiltration_model_passes():
    """Verify an independent Horton infiltration-capacity solver passes."""
    gen = _load_generator()
    probe = registry.find_probe("mass/infiltration-ponding-response")
    fn = criteria.get("infiltration_ponding")
    params = next(c.params for c in probe.criteria if c.name == "infiltration_ponding")

    for seed in (501, 502, 503):
        runs = {}
        for variant in ("ponding", "sub_ponding"):
            df, st = gen.generate(seed, variant)
            soil_cap = st["soil_capacity_mm"]
            soil = 0.5 * soil_cap
            # Horton capacity decays exponentially with cumulative storm wetting
            # f_p = f_c + (f_0 - f_c) * exp(-k * t_wet)
            f0, fc, k_decay = 85.0, 12.0, 0.55
            t_wet = 0.0
            mrro, evsp, mrso = [], [], []
            for _, row in df.iterrows():
                p = float(row["pr"])
                pet = float(row["pet"])
                if p > 0.0:
                    f_cap = fc + (f0 - fc) * np.exp(-k_decay * t_wet)
                    infilt = min(p, f_cap, max(soil_cap - soil, 0.0))
                    surf = p - infilt
                    soil += infilt
                    t_wet += 1.0
                else:
                    surf = 0.0
                    t_wet = max(0.0, t_wet - 0.5)
                base = 0.02 * soil
                soil -= base
                ev = min(soil, pet * min(1.0, soil / (0.5 * soil_cap)))
                soil -= ev
                mrro.append(surf + base)
                evsp.append(ev)
                mrso.append(soil)
            runs[variant] = _synthetic_run(
                df, st, np.array(mrro), np.array(evsp), np.array(mrso), seed, variant
            )
        res = fn(runs, probe, params)
        assert res.passed, res.message
