"""Paired gravity-friction compensation invariance at steady uniform flow.

In steady uniform flow through a prismatic rectangular open channel,

    A * R_h^(2/3) = (n / sqrt(S_0)) * Q,

slope and roughness enter solely through the ratio n / sqrt(S_0). Scaling bed
slope by lambda^2 and roughness by lambda therefore preserves steady depth at
every discharge, while scaling slope alone must reduce depth by the exact
rectangular Manning ratio.
"""

from __future__ import annotations

import math

import numpy as np

from hydroturing.criteria.base import (
    FAIL,
    PASS,
    CriterionIncompatibleError,
    CriterionResult,
    criterion,
    depth_series,
    make_window,
    segments,
)
from hydroturing.criteria.uniform_flow import _cv, _relative_quarter_shift
from hydroturing.protocol import RunResult
from hydroturing.spec import ProbeSpec

CRITERION_NAME = "gravity_friction_invariance"


def _failure(message: str, **diagnostics) -> CriterionResult:
    return CriterionResult(
        CRITERION_NAME,
        FAIL,
        message,
        diagnostics=diagnostics,
    )


def _rectangular_capacity(depth: float, width: float, roughness: float, slope: float) -> float:
    area = width * depth
    radius = area / (width + 2.0 * depth)
    return area * radius ** (2.0 / 3.0) * math.sqrt(slope) / roughness


def normal_depth(discharge: float, width: float, roughness: float, slope: float) -> float:
    """Exact rectangular-channel Manning normal depth solved by bisection."""
    if discharge <= 0.0:
        return 0.0
    lo, hi = 0.0, 1.0
    while _rectangular_capacity(hi, width, roughness, slope) < discharge:
        hi *= 2.0
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        if _rectangular_capacity(mid, width, roughness, slope) < discharge:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def _read_static_geometry(run: RunResult) -> tuple[float, float, float, float]:
    static = run.case.static
    required = (
        "width_m",
        "bed_elevation_m",
        "slope",
        "manning_n",
        "cross_section_shape",
    )
    absent = [name for name in required if name not in static]
    if absent:
        raise ValueError(f"case is missing static value(s): {', '.join(absent)}")
    shape = str(static["cross_section_shape"]).strip().lower()
    if shape != "rectangular":
        raise ValueError(
            f"{CRITERION_NAME} requires cross_section_shape='rectangular', "
            f"not {static['cross_section_shape']!r}"
        )
    try:
        width = float(static["width_m"])
        bed = float(static["bed_elevation_m"])
        slope = float(static["slope"])
        roughness = float(static["manning_n"])
    except (TypeError, ValueError):
        raise ValueError("reach geometry and roughness must be numeric") from None
    values = np.asarray([width, bed, slope, roughness], dtype=float)
    if not np.isfinite(values).all():
        raise ValueError("reach geometry and roughness must be finite")
    if width <= 0.0 or slope <= 0.0 or roughness <= 0.0:
        raise ValueError("width_m, slope and manning_n must be positive")
    return width, bed, slope, roughness


@criterion(CRITERION_NAME, paired=True)
def gravity_friction_invariance(
    runs: dict[str, RunResult],
    probe: ProbeSpec,
    params: dict,
) -> CriterionResult:
    """Score paired gravity-friction compensation and uncompensated slope response."""
    base_name = str(params.get("base", "base"))
    comp_name = str(params.get("compensated", "compensated"))
    steep_name = str(params.get("steep", "steep"))
    variant_names = (base_name, comp_name, steep_name)
    missing_variants = [v for v in variant_names if v not in runs]
    if missing_variants:
        raise ValueError(
            f"{CRITERION_NAME} missing variant run(s): {', '.join(missing_variants)}"
        )

    discharge_tol = float(params.get("discharge_tolerance", 0.05))
    comp_tol = float(params.get("compensation_tolerance", 0.05))
    steep_tol = float(params.get("steep_ratio_tolerance", 0.05))
    max_cv = float(params.get("max_cv", 0.015))
    max_shift = float(params.get("max_relative_trend", 0.01))
    steady_days = float(params.get("steady_days", 90.0))
    if (
        not all(np.isfinite(x) for x in (discharge_tol, comp_tol, steep_tol, max_cv, max_shift, steady_days))
        or discharge_tol < 0.0
        or comp_tol < 0.0
        or steep_tol < 0.0
        or max_cv < 0.0
        or max_shift < 0.0
        or steady_days <= 0.0
    ):
        raise ValueError(f"{CRITERION_NAME} tolerances must be finite and valid")

    # Validate static geometry and forcing identity across the three variants.
    geom = {v: _read_static_geometry(runs[v]) for v in variant_names}
    w_base, bed_base, s_base, n_base = geom[base_name]
    w_comp, bed_comp, s_comp, n_comp = geom[comp_name]
    w_steep, bed_steep, s_steep, n_steep = geom[steep_name]

    if not (math.isclose(w_base, w_comp, rel_tol=1e-9, abs_tol=1e-9)
            and math.isclose(w_base, w_steep, rel_tol=1e-9, abs_tol=1e-9)):
        raise ValueError(f"{CRITERION_NAME} requires identical width_m across variants")
    if not (math.isclose(bed_base, bed_comp, rel_tol=1e-9, abs_tol=1e-9)
            and math.isclose(bed_base, bed_steep, rel_tol=1e-9, abs_tol=1e-9)):
        raise ValueError(f"{CRITERION_NAME} requires identical bed_elevation_m across variants")

    ratio_base = n_base / math.sqrt(s_base)
    ratio_comp = n_comp / math.sqrt(s_comp)
    if not math.isclose(ratio_comp, ratio_base, rel_tol=1e-6, abs_tol=1e-12):
        raise ValueError(
            f"{CRITERION_NAME} requires n/sqrt(S_0) to match between {base_name!r} "
            f"and {comp_name!r}"
        )
    if math.isclose(s_comp, s_base, rel_tol=1e-6) or math.isclose(n_comp, n_base, rel_tol=1e-6):
        raise ValueError(
            f"{CRITERION_NAME} requires {comp_name!r} to change both slope and manning_n"
        )
    if not (s_steep > s_base and math.isclose(n_steep, n_base, rel_tol=1e-6)):
        raise ValueError(
            f"{CRITERION_NAME} requires {steep_name!r} to raise slope at unchanged manning_n"
        )

    windows = {v: make_window(runs[v], probe) for v in variant_names}
    for v in variant_names:
        missing = [col for col in ("dis", "stage") if col not in windows[v].table.columns]
        if missing:
            return _failure(
                f"{v}: missing required output(s): {', '.join(missing)}",
                variant=v,
            )

    base_forcing = windows[base_name].forcing
    for v in (comp_name, steep_name):
        other_forcing = windows[v].forcing
        if len(other_forcing) != len(base_forcing):
            raise ValueError(f"{CRITERION_NAME}: variant {v!r} forcing length differs from {base_name!r}")
        for col in ("pr", "pet", "tas"):
            if col in base_forcing.columns and col in other_forcing.columns:
                if not np.allclose(
                    base_forcing[col].to_numpy(dtype=float),
                    other_forcing[col].to_numpy(dtype=float),
                    rtol=1e-9,
                    atol=1e-12,
                ):
                    raise ValueError(
                        f"{CRITERION_NAME}: variant {v!r} forcing '{col}' differs from {base_name!r}"
                    )

    # Compute flow depths via the shared datum-checking helper before scoring.
    depths = {
        v: depth_series(runs[v])[runs[v].case.spinup_steps:]
        for v in variant_names
    }

    steady_steps = max(1, int(round(steady_days / windows[base_name].dt_days)))
    expected = [str(x) for x in params.get("plateaus", ["low", "medium", "high"])]
    blocks = segments(windows[base_name], "_plateau")
    by_label = {label: (start, stop) for label, start, stop in blocks}
    missing_plateaus = [label for label in expected if label not in by_label]
    if missing_plateaus:
        raise ValueError(
            f"{CRITERION_NAME} generator is missing plateau(s): {', '.join(missing_plateaus)}"
        )

    steady_labels: list[str] = []
    skipped_labels: list[str] = []
    unsteady_notes: list[str] = []
    failures: list[str] = []
    plateau_diag: dict[str, dict] = {}
    worst_rel_error = 0.0
    max_comp_rel = 0.0
    max_steep_rel = 0.0
    max_q_rel = 0.0

    for label in expected:
        start, stop = by_label[label]
        if stop - start < steady_steps:
            raise ValueError(
                f"plateau {label!r} needs {steady_steps} rows, generator supplied {stop - start}"
            )
        sl = slice(stop - steady_steps, stop)

        q_means: dict[str, float] = {}
        d_means: dict[str, float] = {}
        variant_steady: dict[str, bool] = {}
        variant_stats: dict[str, dict[str, float | bool]] = {}

        for v in variant_names:
            q_arr = np.asarray(windows[v].table["dis"].iloc[sl], dtype=float)
            d_arr = np.asarray(depths[v][sl], dtype=float)
            if not np.isfinite(q_arr).all() or not np.isfinite(d_arr).all():
                return _failure(
                    f"{label} plateau ({v}): discharge and depth must be finite",
                    plateau=label,
                    variant=v,
                )
            if np.any(q_arr <= 0.0):
                return _failure(
                    f"{label} plateau ({v}): wet plateau reported non-positive discharge",
                    plateau=label,
                    variant=v,
                    min_discharge_m3s=float(np.min(q_arr)),
                )
            if np.any(d_arr <= 0.0):
                return _failure(
                    f"{label} plateau ({v}): stage is at or below bed_elevation_m",
                    plateau=label,
                    variant=v,
                    min_depth_m=float(np.min(d_arr)),
                )
            q_cv = _cv(q_arr)
            d_cv = _cv(d_arr)
            q_shift = _relative_quarter_shift(q_arr)
            d_shift = _relative_quarter_shift(d_arr)
            is_steady = (
                max(q_cv, d_cv) <= max_cv
                and max(q_shift, d_shift) <= max_shift
            )
            q_means[v] = float(np.mean(q_arr))
            d_means[v] = float(np.mean(d_arr))
            variant_steady[v] = is_steady
            variant_stats[v] = {
                "steady": is_steady,
                "mean_discharge_m3s": q_means[v],
                "mean_depth_m": d_means[v],
                "discharge_cv": q_cv,
                "depth_cv": d_cv,
                "discharge_quarter_shift": q_shift,
                "depth_quarter_shift": d_shift,
            }

        all_steady = all(variant_steady.values())
        q_base = q_means[base_name]
        q_comp = q_means[comp_name]
        q_steep = q_means[steep_name]
        d_base = d_means[base_name]
        d_comp = d_means[comp_name]
        d_steep = d_means[steep_name]

        q_comp_rel = abs(q_comp - q_base) / q_base
        q_steep_rel = abs(q_steep - q_base) / q_base

        comp_diff = d_comp - d_base
        comp_abs = abs(comp_diff)
        comp_rel = comp_abs / d_base

        d_n_base = normal_depth(q_base, w_base, n_base, s_base)
        d_n_steep = normal_depth(q_base, w_steep, n_steep, s_steep)
        r_pred = d_n_steep / d_n_base
        r_obs = d_steep / d_base
        steep_rel = abs(r_obs - r_pred) / r_pred

        # Each pair is scored when both of its own arms are steady, so a third
        # arm that never settles cannot hide a failure between the other two.
        # A pass still needs every arm steady on every plateau.
        score_comp = variant_steady[base_name] and variant_steady[comp_name]
        score_steep = variant_steady[base_name] and variant_steady[steep_name]

        plateau_diag[label] = {
            "steady": all_steady,
            "scored_compensated": score_comp,
            "scored_steep": score_steep,
            "variants": variant_stats,
            "q_comp_rel_diff": q_comp_rel,
            "q_steep_rel_diff": q_steep_rel,
            "comp_depth_diff_m": comp_diff,
            "comp_depth_rel_error": comp_rel,
            "steep_ratio_obs": r_obs,
            "steep_ratio_pred": r_pred,
            "steep_ratio_rel_error": steep_rel,
        }

        if all_steady:
            steady_labels.append(label)
        else:
            skipped_labels.append(label)
            unsteady_vars = [v for v in variant_names if not variant_steady[v]]
            unsteady_details = ", ".join(
                f"{v} CV Q/depth {variant_stats[v]['discharge_cv']:.2%}/"
                f"{variant_stats[v]['depth_cv']:.2%}, "
                f"quarter shift {variant_stats[v]['discharge_quarter_shift']:.2%}/"
                f"{variant_stats[v]['depth_quarter_shift']:.2%}"
                for v in unsteady_vars
            )
            unsteady_notes.append(
                f"{label} comp depth err {comp_rel:.2%}, steep ratio err {steep_rel:.2%}, "
                f"unsteady in {unsteady_details}"
            )

        if score_comp:
            max_q_rel = max(max_q_rel, q_comp_rel)
            max_comp_rel = max(max_comp_rel, comp_rel)
            worst_rel_error = max(worst_rel_error, q_comp_rel, comp_rel)
        if score_steep:
            max_q_rel = max(max_q_rel, q_steep_rel)
            max_steep_rel = max(max_steep_rel, steep_rel)
            worst_rel_error = max(worst_rel_error, q_steep_rel, steep_rel)

        # Check 1: steady discharge invariance across channel geometry changes.
        if score_comp and q_comp_rel > discharge_tol:
            failures.append(
                f"{label} discharge shifted {q_comp_rel:.1%} under compensated geometry "
                f"(limit {discharge_tol:.0%})"
            )
        if score_steep and q_steep_rel > discharge_tol:
            failures.append(
                f"{label} discharge shifted {q_steep_rel:.1%} under steep geometry "
                f"(limit {discharge_tol:.0%})"
            )

        # Check 2: gravity-friction compensation invariance.
        if score_comp and comp_rel > comp_tol:
            failures.append(
                f"{label} compensated depth {d_comp:.3f} m differs from base "
                f"{d_base:.3f} m by {comp_rel:.1%} (limit {comp_tol:.0%})"
            )

        # Check 3 & 4: uncompensated steep arm must lower depth by r_pred.
        if score_steep and d_steep >= d_base:
            failures.append(
                f"{label} steeper slope did not lower depth "
                f"(steep {d_steep:.3f} m vs base {d_base:.3f} m; expected ratio {r_pred:.3f})"
            )
        elif score_steep and steep_rel > steep_tol:
            failures.append(
                f"{label} steep depth ratio {r_obs:.3f} differs from Manning "
                f"{r_pred:.3f} by {steep_rel:.1%} (limit {steep_tol:.0%})"
            )

    if not steady_labels and not failures:
        raise CriterionIncompatibleError(
            "steady uniform-flow precondition was not reached on any plateau: "
            + "; ".join(unsteady_notes)
        )

    if skipped_labels and not failures:
        raise CriterionIncompatibleError(
            "a pass requires every plateau steady in all three variants; skipped: "
            + "; ".join(unsteady_notes)
        )

    status = FAIL if failures else PASS
    if failures:
        message = "; ".join(failures[:3])
        if len(failures) > 3:
            message += f" (+{len(failures) - 3} more)"
        if skipped_labels:
            message += "; skipped non-steady: " + ", ".join(skipped_labels)
    else:
        message = (
            f"compensated depth matches base within {max_comp_rel:.2%}, "
            f"steep depth ratio matches Manning within {max_steep_rel:.2%}, "
            f"steady Q within {max_q_rel:.2%} across {len(steady_labels)} plateaus"
        )

    return CriterionResult(
        CRITERION_NAME,
        status,
        message,
        value=worst_rel_error,
        threshold=max(discharge_tol, comp_tol, steep_tol),
        diagnostics={
            "max_q_rel_diff": max_q_rel,
            "max_comp_rel_error": max_comp_rel,
            "max_steep_ratio_rel_error": max_steep_rel,
            "steady_plateaus": steady_labels,
            "skipped_plateaus": skipped_labels,
            "plateaus": plateau_diag,
            "geometry": {
                v: {"width_m": geom[v][0], "slope": geom[v][2], "manning_n": geom[v][3]}
                for v in variant_names
            },
        },
    )
