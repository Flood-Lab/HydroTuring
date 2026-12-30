"""Paired channel-roughness response on steady rectangular-section plateaus."""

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
from hydroturing.criteria.response import pick
from hydroturing.criteria.uniform_flow import _cv, _relative_quarter_shift
from hydroturing.protocol import RunResult
from hydroturing.spec import ProbeSpec


def _capacity(depth: float, width: float, roughness: float, slope: float) -> float:
    area = width * depth
    radius = area / (width + 2.0 * depth)
    return area * radius ** (2.0 / 3.0) * math.sqrt(slope) / roughness


def normal_depth(discharge: float, width: float, roughness: float, slope: float) -> float:
    """Exact rectangular-section Manning normal depth by bisection."""
    if discharge <= 0.0:
        return 0.0
    lo, hi = 0.0, 1.0
    while _capacity(hi, width, roughness, slope) < discharge:
        hi *= 2.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if _capacity(mid, width, roughness, slope) < discharge:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def _failure(message: str, **diagnostics) -> CriterionResult:
    return CriterionResult(
        "roughness_response",
        FAIL,
        message,
        diagnostics=diagnostics,
    )


def _same_forcing(smooth_w, rough_w) -> None:
    if len(smooth_w.forcing) != len(rough_w.forcing):
        raise ValueError("variants produced forcing records of different lengths")
    for col in smooth_w.forcing.columns:
        if col not in rough_w.forcing.columns:
            raise ValueError(f"forcing column '{col}' missing from rough variant")
        a = smooth_w.forcing[col].to_numpy()
        b = rough_w.forcing[col].to_numpy()
        if a.dtype.kind in "fc" or b.dtype.kind in "fc":
            if not np.allclose(
                np.asarray(a, dtype=float), np.asarray(b, dtype=float),
                rtol=0, atol=1e-9, equal_nan=True,
            ):
                raise ValueError(f"forcing column '{col}' differs between variants")
        elif not np.array_equal(a.astype(str), b.astype(str)):
            raise ValueError(f"forcing column '{col}' differs between variants")


@criterion("roughness_response", paired=True)
def roughness_response(
    runs: dict[str, RunResult],
    probe: ProbeSpec,
    params: dict,
) -> CriterionResult:
    smooth_run = pick(runs, params, "smooth", "smooth")
    rough_run = pick(runs, params, "rough", "rough")
    smooth_w = make_window(smooth_run, probe)
    rough_w = make_window(rough_run, probe)
    _same_forcing(smooth_w, rough_w)

    for label, w in (("smooth", smooth_w), ("rough", rough_w)):
        missing = [c for c in ("dis", "stage") if c not in w.table.columns]
        if missing:
            return _failure(f"{label} variant missing required output(s): {', '.join(missing)}")

    static_names = ("width_m", "bed_elevation_m", "slope", "manning_n", "cross_section_shape")
    for label, run in (("smooth", smooth_run), ("rough", rough_run)):
        absent = [k for k in static_names if k not in run.case.static]
        if absent:
            raise ValueError(f"{label} variant missing static value(s): {', '.join(absent)}")

    s_stat, r_stat = smooth_run.case.static, rough_run.case.static
    for k in ("width_m", "bed_elevation_m", "slope"):
        if not np.isclose(float(s_stat[k]), float(r_stat[k]), rtol=0, atol=1e-9):
            raise ValueError(f"static '{k}' differs between smooth and rough variants")
    if str(s_stat["cross_section_shape"]).strip().lower() != "rectangular" or \
       str(r_stat["cross_section_shape"]).strip().lower() != "rectangular":
        raise ValueError("roughness_response requires cross_section_shape='rectangular'")

    width = float(s_stat["width_m"])
    slope = float(s_stat["slope"])
    n_smooth = float(s_stat["manning_n"])
    n_rough = float(r_stat["manning_n"])
    if not np.isfinite([width, slope, n_smooth, n_rough]).all():
        raise ValueError("reach geometry and roughness must be finite")
    if width <= 0.0 or slope <= 0.0 or n_smooth <= 0.0 or n_rough <= n_smooth:
        raise ValueError("rough manning_n must exceed smooth manning_n > 0")

    smooth_depth = depth_series(smooth_run)[smooth_run.case.spinup_steps:]
    rough_depth = depth_series(rough_run)[rough_run.case.spinup_steps:]

    steady_days = float(params.get("steady_days", 90.0))
    steady_steps = max(1, int(round(steady_days / smooth_w.dt_days)))
    max_cv = float(params.get("max_cv", 0.015))
    max_shift = float(params.get("max_relative_trend", 0.01))
    tolerance = float(params.get("tolerance", 0.05))
    expected = [str(v) for v in params.get("plateaus", ["low", "medium", "high"])]

    by_label = {label: (start, stop) for label, start, stop in segments(smooth_w, "_plateau")}
    missing_plateaus = [p for p in expected if p not in by_label]
    if missing_plateaus:
        raise ValueError("missing plateau(s): " + ", ".join(missing_plateaus))

    steady_labels: list[str] = []
    skipped_labels: list[str] = []
    unsteady: list[str] = []
    failures: list[str] = []
    plateau_diag: dict[str, dict] = {}
    worst_ratio_err = 0.0
    worst_q_err = 0.0

    for label in expected:
        start, stop = by_label[label]
        q_s = np.asarray(smooth_w.table.iloc[stop - steady_steps:stop]["dis"], dtype=float)
        q_r = np.asarray(rough_w.table.iloc[stop - steady_steps:stop]["dis"], dtype=float)
        d_s = np.asarray(smooth_depth[stop - steady_steps:stop], dtype=float)
        d_r = np.asarray(rough_depth[stop - steady_steps:stop], dtype=float)

        if not (np.isfinite(q_s).all() and np.isfinite(q_r).all()
                and np.isfinite(d_s).all() and np.isfinite(d_r).all()):
            return _failure(f"{label} plateau: discharge and depth must be finite", plateau=label)
        if np.any(q_s <= 0.0) or np.any(q_r <= 0.0):
            return _failure(f"{label} plateau: reported discharge is non-positive", plateau=label)
        if np.any(d_s <= 0.0) or np.any(d_r <= 0.0):
            return _failure(f"{label} plateau: stage is at or below bed", plateau=label)

        s_steady = (
            max(_cv(q_s), _cv(d_s)) <= max_cv
            and max(_relative_quarter_shift(q_s), _relative_quarter_shift(d_s)) <= max_shift
        )
        r_steady = (
            max(_cv(q_r), _cv(d_r)) <= max_cv
            and max(_relative_quarter_shift(q_r), _relative_quarter_shift(d_r)) <= max_shift
        )
        both_steady = s_steady and r_steady

        qm_s, qm_r = float(np.mean(q_s)), float(np.mean(q_r))
        dm_s, dm_r = float(np.mean(d_s)), float(np.mean(d_r))
        q_err = abs(qm_r - qm_s) / qm_s
        r_obs = dm_r / dm_s
        d_pred_s = normal_depth(qm_s, width, n_smooth, slope)
        d_pred_r = normal_depth(qm_s, width, n_rough, slope)
        r_pred = d_pred_r / d_pred_s
        ratio_err = abs(r_obs / r_pred - 1.0)

        plateau_diag[label] = {
            "steady_smooth": s_steady,
            "steady_rough": r_steady,
            "steady": both_steady,
            "q_smooth_m3s": qm_s,
            "q_rough_m3s": qm_r,
            "q_rel_diff": q_err,
            "depth_smooth_m": dm_s,
            "depth_rough_m": dm_r,
            "r_obs": r_obs,
            "r_pred": r_pred,
            "ratio_rel_err": ratio_err,
        }

        if not both_steady:
            skipped_labels.append(label)
            unsteady.append(f"{label} (smooth={s_steady}, rough={r_steady}, ratio_err={ratio_err:.2%}, q_diff={q_err:.2%})")
            continue

        steady_labels.append(label)
        worst_ratio_err = max(worst_ratio_err, ratio_err)
        worst_q_err = max(worst_q_err, q_err)
        if q_err > tolerance:
            failures.append(f"{label} steady discharge changed by {q_err:.2%} (limit {tolerance:.2%})")
        if dm_r < dm_s:
            failures.append(f"{label} rougher channel was shallower ({dm_r:.3f} m < {dm_s:.3f} m)")
        if ratio_err > tolerance:
            failures.append(
                f"{label} depth ratio {r_obs:.3f} vs expected {r_pred:.3f} "
                f"(error {ratio_err:.2%}, limit {tolerance:.2%})"
            )

    if not steady_labels:
        raise CriterionIncompatibleError(
            "paired steady precondition was not reached on any plateau: " + "; ".join(unsteady)
        )
    if skipped_labels and not failures:
        raise CriterionIncompatibleError(
            "a pass needs every plateau steady in both variants; skipped: " + "; ".join(unsteady)
        )

    worst = max(worst_ratio_err, worst_q_err)
    status = FAIL if failures else PASS
    summary = ", ".join(
        f"{p} r_obs={plateau_diag[p]['r_obs']:.3f} vs r_pred={plateau_diag[p]['r_pred']:.3f} "
        f"({plateau_diag[p]['ratio_rel_err']:.2%})"
        for p in steady_labels
    )
    message = ("; ".join(failures) + (f"; skipped plateaus: {skipped_labels}" if skipped_labels else "")) if failures else f"paired roughness response matches Manning scaling: {summary}"
    return CriterionResult(
        "roughness_response",
        status,
        message,
        value=worst,
        threshold=tolerance,
        diagnostics={
            "worst_ratio_rel_err": worst_ratio_err,
            "worst_q_rel_diff": worst_q_err,
            "steady_plateaus": steady_labels,
            "skipped_plateaus": skipped_labels,
            "plateaus": plateau_diag,
        },
    )
