"""Unit tests for momentum/gravity-friction-invariance and its criterion."""

from __future__ import annotations

import importlib.util
import math
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from hydroturing import registry
from hydroturing.criteria import CriterionIncompatibleError
from hydroturing.criteria.base import FAIL, PASS
from hydroturing.criteria.gravity_friction import (
    gravity_friction_invariance,
    normal_depth,
)
from hydroturing.harness import run_model
from hydroturing.protocol import Case, RunResult
from hydroturing.seeds import gate_seeds

REPO_ROOT = Path(__file__).resolve().parents[1]
GEN_PATH = (
    REPO_ROOT
    / "probes"
    / "momentum"
    / "gravity-friction-invariance"
    / "generate.py"
)


def _load_generator():
    spec = importlib.util.spec_from_file_location("gfi_generate", GEN_PATH)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


def _build_synthetic_runs(
    seed: int = 42,
    *,
    q_comp_scale: float = 1.0,
    q_steep_scale: float = 1.0,
    d_comp_scale: float = 1.0,
    d_steep_scale: float = 1.0,
    ripple_plateau: tuple[str, str] | None = None,
    stage_as_depth: bool = False,
    nan_on: tuple[str, str] | None = None,
    neg_depth_on: tuple[str, str] | None = None,
) -> tuple[dict[str, RunResult], object]:
    gen = _load_generator()
    probe = registry.find_probe("momentum/gravity-friction-invariance")
    runs: dict[str, RunResult] = {}
    for variant in ("base", "compensated", "steep"):
        forcing, static = gen.generate(seed, variant)
        area_m2 = static["area_km2"] * 1e6
        w = static["width_m"]
        bed = static["bed_elevation_m"]
        s = static["slope"]
        n = static["manning_n"]
        eff = np.maximum(forcing["pr"].to_numpy() - forcing["pet"].to_numpy(), 0.0)
        q = eff * 1e-3 * area_m2 / 86400.0
        if variant == "compensated":
            q = q * q_comp_scale
        elif variant == "steep":
            q = q * q_steep_scale

        depths = np.array([normal_depth(float(qi), w, n, s) for qi in q])
        if variant == "compensated":
            depths = depths * d_comp_scale
        elif variant == "steep":
            depths = depths * d_steep_scale

        if ripple_plateau is not None and ripple_plateau[0] == variant:
            mask = forcing["_plateau"].to_numpy() == ripple_plateau[1]
            idx = np.flatnonzero(mask)
            depths[idx] *= 1.0 + 0.15 * np.sin(np.arange(len(idx)) * 0.5)

        if neg_depth_on is not None and neg_depth_on[0] == variant:
            mask = forcing["_plateau"].to_numpy() == neg_depth_on[1]
            depths[mask] = -0.05

        stage = depths if stage_as_depth else bed + depths
        if nan_on is not None and nan_on[0] == variant:
            mask = forcing["_plateau"].to_numpy() == nan_on[1]
            idx = np.flatnonzero(mask)
            stage[idx[-1]] = np.nan

        table = pd.DataFrame({"time": forcing["time"], "dis": q, "stage": stage})
        case = Case(
            probe_id=f"{probe.id}@{variant}",
            seed=seed,
            forcing=forcing,
            static=static,
            spinup_steps=probe.spinup_days,
            timestep=probe.timestep,
        )
        runs[variant] = RunResult(
            case=case,
            table=table,
            meta={"status": "ok"},
            wall_seconds=0.0,
        )
    return runs, probe


def test_generator_determinism_and_variant_invariants():
    gen = _load_generator()
    f1, s1 = gen.generate(12345, "base")
    f2, s2 = gen.generate(12345, "base")
    assert f1.equals(f2)
    assert s1 == s2

    fc, sc = gen.generate(12345, "compensated")
    fs, ss = gen.generate(12345, "steep")
    assert f1.equals(fc) and f1.equals(fs)
    assert math.isclose(sc["slope"], 4.0 * s1["slope"], rel_tol=1e-12)
    assert math.isclose(sc["manning_n"], 2.0 * s1["manning_n"], rel_tol=1e-12)
    assert math.isclose(ss["slope"], 4.0 * s1["slope"], rel_tol=1e-12)
    assert math.isclose(ss["manning_n"], s1["manning_n"], rel_tol=1e-12)
    for key in ("area_km2", "width_m", "bed_elevation_m", "reach_length_m", "cross_section_shape"):
        assert s1[key] == sc[key] == ss[key]


def test_sampling_box_is_strictly_subcritical():
    gen = _load_generator()
    g = 9.80665
    for seed in range(1, 25):
        for variant in ("base", "compensated", "steep"):
            forcing, static = gen.generate(seed, variant)
            q_max = float((forcing["pr"] - forcing["pet"]).max()) * 1e-3 * static["area_km2"] * 1e6 / 86400.0
            d = normal_depth(q_max, static["width_m"], static["manning_n"], static["slope"])
            v = q_max / (static["width_m"] * d)
            fr = v / math.sqrt(g * d)
            assert fr < 0.6, f"seed {seed} {variant}: Fr={fr:.3f}"


def test_exact_synthetic_passes():
    runs, probe = _build_synthetic_runs()
    res = gravity_friction_invariance(runs, probe, probe.criteria[0].params)
    assert res.status == PASS, res.message
    assert res.diagnostics["max_comp_rel_error"] < 1e-12
    assert res.diagnostics["max_steep_ratio_rel_error"] < 1e-12


def test_discharge_shift_fails():
    runs, probe = _build_synthetic_runs(q_comp_scale=1.10)
    res = gravity_friction_invariance(runs, probe, probe.criteria[0].params)
    assert res.status == FAIL
    assert "discharge shifted" in res.message


def test_compensated_depth_mismatch_fails():
    runs, probe = _build_synthetic_runs(d_comp_scale=1.20)
    res = gravity_friction_invariance(runs, probe, probe.criteria[0].params)
    assert res.status == FAIL
    assert "compensated depth" in res.message


def test_steep_direction_failure():
    # Steep depth equals base depth (geometry-blind): ratio = 1 / r_pred > 1.
    runs, probe = _build_synthetic_runs(d_steep_scale=1.60)
    res = gravity_friction_invariance(runs, probe, probe.criteria[0].params)
    assert res.status == FAIL
    assert "did not lower depth" in res.message


def test_steep_magnitude_failure():
    runs, probe = _build_synthetic_runs(d_steep_scale=0.80)
    res = gravity_friction_invariance(runs, probe, probe.criteria[0].params)
    assert res.status == FAIL
    assert "steep depth ratio" in res.message


def test_non_finite_and_negative_depth_fail():
    runs_nan, probe = _build_synthetic_runs(nan_on=("compensated", "high"))
    res_nan = gravity_friction_invariance(runs_nan, probe, probe.criteria[0].params)
    assert res_nan.status == FAIL
    assert "finite" in res_nan.message

    runs_neg, _ = _build_synthetic_runs(neg_depth_on=("steep", "low"))
    res_neg = gravity_friction_invariance(runs_neg, probe, probe.criteria[0].params)
    assert res_neg.status == FAIL
    assert "bed_elevation_m" in res_neg.message


def test_depth_reported_as_stage_is_incompatible():
    runs, probe = _build_synthetic_runs(stage_as_depth=True)
    with pytest.raises(CriterionIncompatibleError):
        gravity_friction_invariance(runs, probe, probe.criteria[0].params)


def test_asymmetric_steadiness_skip_rule():
    # Skipping one plateau with no failure -> CriterionIncompatibleError (cannot buy a pass).
    runs_unsteady, probe = _build_synthetic_runs(ripple_plateau=("compensated", "medium"))
    with pytest.raises(CriterionIncompatibleError) as exc_info:
        gravity_friction_invariance(runs_unsteady, probe, probe.criteria[0].params)
    msg = str(exc_info.value)
    assert "medium" in msg
    assert "compensated" in msg
    assert "comp depth err" in msg
    assert "steep ratio err" in msg
    assert "CV Q/depth" in msg

    # Skipping one plateau while another steady plateau fails -> FAIL stands.
    runs_both, _ = _build_synthetic_runs(
        d_comp_scale=1.30, ripple_plateau=("compensated", "medium")
    )
    res = gravity_friction_invariance(runs_both, probe, probe.criteria[0].params)
    assert res.status == FAIL


@pytest.mark.parametrize(
    "rippled, wrong",
    [
        ("steep", {"d_comp_scale": 1.30}),
        ("compensated", {"d_steep_scale": 1.30}),
    ],
)
def test_an_unsteady_arm_does_not_hide_a_failure_between_the_other_two(rippled, wrong):
    runs, probe = _build_synthetic_runs(**wrong)
    for plateau in ("low", "medium", "high"):
        ripple, _ = _build_synthetic_runs(**wrong, ripple_plateau=(rippled, plateau))
        mask = runs[rippled].case.forcing["_plateau"] == plateau
        runs[rippled].table.loc[mask, "stage"] = ripple[rippled].table.loc[mask, "stage"]
    res = gravity_friction_invariance(runs, probe, probe.criteria[0].params)
    assert res.status == FAIL


@pytest.mark.parametrize(
    "scale", ["q_comp_scale", "q_steep_scale", "d_comp_scale", "d_steep_scale"]
)
@pytest.mark.parametrize(
    ("factor", "status"), [(0.949, FAIL), (0.951, PASS), (1.049, PASS), (1.051, FAIL)]
)
def test_each_limit_is_five_percent(scale, factor, status):
    runs, probe = _build_synthetic_runs(**{scale: factor})
    res = gravity_friction_invariance(runs, probe, probe.criteria[0].params)
    assert res.status == status, res.message


@pytest.mark.parametrize("variant", ["base", "compensated", "steep"])
@pytest.mark.parametrize("column", ["dis", "stage"])
@pytest.mark.parametrize(("cv", "steady"), [(0.014, True), (0.016, False)])
def test_a_ripple_above_the_cv_limit_costs_the_pass(variant, column, cv, steady):
    runs, probe = _build_synthetic_runs()
    table, bed = runs[variant].table, runs[variant].case.static["bed_elevation_m"]
    datum = bed if column == "stage" else 0.0
    sign = np.where(np.arange(len(table)) % 2, 1.0, -1.0)
    table[column] = datum + (table[column] - datum) * (1.0 + cv * sign)
    if steady:
        assert gravity_friction_invariance(runs, probe, probe.criteria[0].params).status == PASS
    else:
        with pytest.raises(CriterionIncompatibleError) as exc_info:
            gravity_friction_invariance(runs, probe, probe.criteria[0].params)
        msg = str(exc_info.value)
        assert variant in msg
        assert "CV Q/depth" in msg
        assert "comp depth err" in msg


def test_a_drift_above_the_trend_limit_costs_the_pass():
    runs, probe = _build_synthetic_runs()
    plateau = runs["steep"].case.forcing["_plateau"].to_numpy() == "medium"
    last = np.flatnonzero(plateau)[-90:]
    runs["steep"].table.loc[last, "dis"] *= np.linspace(0.99, 1.01, 90)
    with pytest.raises(CriterionIncompatibleError) as exc_info:
        gravity_friction_invariance(runs, probe, probe.criteria[0].params)
    assert "medium" in str(exc_info.value)
    assert "steep" in str(exc_info.value)


def test_normal_depth_carries_the_discharge_of_the_manning_formula():
    width, depth, n, slope = 120.0, 0.6, 0.03, 4e-4
    radius = width * depth / (width + 2 * depth)
    discharge = width * depth * radius ** (2 / 3) * slope**0.5 / n
    assert normal_depth(discharge, width, n, slope) == pytest.approx(depth, rel=1e-9)


def test_shallow_roughness_blind_model_cannot_hide_without_floor():
    # Without an absolute depth floor, a model reporting 2% of true depth while
    # ignoring roughness still fails by ~34% rather than sneaking under 5 mm.
    runs, probe = _build_synthetic_runs(d_comp_scale=0.66)
    for run in runs.values():
        bed = run.case.static["bed_elevation_m"]
        run.table["stage"] = bed + 0.02 * (run.table["stage"] - bed)
    res = gravity_friction_invariance(runs, probe, probe.criteria[0].params)
    assert res.status == FAIL
    assert "compensated depth" in res.message


def test_millimetre_rounded_exact_rating_passes_without_floor():
    runs, probe = _build_synthetic_runs()
    for run in runs.values():
        run.table["stage"] = np.round(run.table["stage"], 3)
    res = gravity_friction_invariance(runs, probe, probe.criteria[0].params)
    assert res.status == PASS, res.message


@pytest.mark.parametrize(
    "model_name",
    [
        "reference_bucket",
        "flex_lumped",
        "flex_topo",
        "sacsma_snow17",
        "reference_uniform_flow",
        "reference_saint_venant",
    ],
)
def test_positive_baselines_pass(model_name: str):
    probe = registry.find_probe("momentum/gravity-friction-invariance")
    report = run_model(registry.find_model(model_name), [probe], gate_seeds(probe.id, 1))
    assert report.probes[0].verdict == "PASS", report.probes[0].failing


@pytest.mark.parametrize(
    "model_name",
    [
        "reference_slope_blind",
        "reference_linear_slope",
        "reference_fixed_geometry",
        "reference_roughness_blind",
        "reference_clamped_roughness",
    ],
)
def test_negative_controls_fail_on_declared_criterion(model_name: str):
    probe = registry.find_probe("momentum/gravity-friction-invariance")
    report = run_model(registry.find_model(model_name), [probe], gate_seeds(probe.id, 1))
    assert report.probes[0].verdict == "FAIL"
    assert report.probes[0].failing == ["gravity_friction_invariance"]


def test_clamped_roughness_passes_friction_probe_and_fails_paired_probe():
    model = registry.find_model("reference_clamped_roughness")
    friction = registry.find_probe("momentum/uniform-flow-friction-consistency")
    paired = registry.find_probe("momentum/gravity-friction-invariance")
    r_friction = run_model(model, [friction], gate_seeds(friction.id, 5))
    r_paired = run_model(model, [paired], gate_seeds(paired.id, 5))
    assert r_friction.probes[0].verdict == "PASS", r_friction.probes[0].failing
    assert r_paired.probes[0].verdict == "FAIL"
    assert r_paired.probes[0].failing == ["gravity_friction_invariance"]
