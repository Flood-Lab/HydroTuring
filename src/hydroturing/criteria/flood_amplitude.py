"""Finite-amplitude nonlinear flood-wave celerity criterion.

Compares the centroid travel time of a small flood wave and a large subcritical
flood wave riding on the exact same settled base flow through the exact same
prismatic rectangular reach. By integrated continuity dA/dt + dQ/dx = 0 and the
concavity of Manning cross-sectional area A_n(Q), the larger wave must arrive
faster and the observed speed ratio T_small / T_large must agree with the exact
Manning finite-amplitude area-excess ratio (independent of reach length L).
"""

from __future__ import annotations

import math

import numpy as np
import pandas as pd

from hydroturing.criteria.base import FAIL, PASS, CriterionResult, criterion, make_window
from hydroturing.criteria.response import lookup
from hydroturing.criteria.slope_roughness import PULSE, _measure
from hydroturing.protocol import RunResult
from hydroturing.spec import ProbeSpec


def manning_normal_depth(q: float, width_m: float, slope: float, manning_n: float) -> float:
    """Exact rectangular Manning normal depth via bisection (no wide-channel approximation)."""
    if q <= 0.0:
        return 0.0
    if width_m <= 0.0 or slope <= 0.0 or manning_n <= 0.0:
        raise ValueError("width_m, slope, and manning_n must be strictly positive")

    sqrt_s_over_n = math.sqrt(slope) / manning_n

    def discharge(h: float) -> float:
        area = width_m * h
        rh = area / (width_m + 2.0 * h)
        return area * (rh ** (2.0 / 3.0)) * sqrt_s_over_n

    lo, hi = 0.0, 1.0
    while discharge(hi) < q:
        hi *= 2.0
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        if discharge(mid) < q:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def kinematic_wave_travel_time_hours(
    inflow_m3s: np.ndarray, base_in: float, static: dict
) -> float:
    """Exact finite-amplitude kinematic centroid travel time from integrated continuity.

        T_kin = L * integral(A_n(Q_in(t)) - A_n(Q_0)) dt / integral(Q_in(t) - Q_0) dt
    """
    shape = str(static.get("cross_section_shape", "")).strip().lower()
    if shape != "rectangular":
        raise ValueError(
            f"flood_amplitude_celerity requires cross_section_shape='rectangular', got {shape!r}"
        )
    width_m = float(static["width_m"])
    slope = float(static["slope"])
    manning_n = float(static["manning_n"])
    length_m = float(static["reach_length_m"])
    if length_m <= 0.0:
        raise ValueError("reach_length_m must be strictly positive")

    dq = inflow_m3s - base_in
    active = dq > 0.0
    if not np.any(active):
        raise ValueError("inflow has no positive flood excess above base flow")

    area0 = width_m * manning_normal_depth(base_in, width_m, slope, manning_n)
    areas = np.array(
        [
            width_m * manning_normal_depth(float(q), width_m, slope, manning_n)
            for q in inflow_m3s[active]
        ],
        dtype=float,
    )
    excess_area = float(np.sum(areas - area0))
    excess_q = float(np.sum(dq[active]))
    return length_m * (excess_area / excess_q) / 3600.0


def _check_amplitude_pairing(
    small_run: RunResult, large_run: RunResult, probe: ProbeSpec
) -> tuple[np.ndarray, np.ndarray, float]:
    """Verify identical reach geometry, base flow, and strictly larger flood volume."""
    if small_run.case.static != large_run.case.static:
        raise ValueError(
            "small_wave and large_wave must share byte-identical static reach attributes"
        )
    w_small = make_window(small_run, probe)
    w_large = make_window(large_run, probe)
    if len(w_small.table) != len(w_large.table) or abs(w_small.dt_days - w_large.dt_days) > 1e-12:
        raise ValueError("small_wave and large_wave must share window length and timestep")

    q_small = pd.to_numeric(w_small.forcing["q_in"], errors="coerce").to_numpy(dtype=float)
    q_large = pd.to_numeric(w_large.forcing["q_in"], errors="coerce").to_numpy(dtype=float)
    p_small = pd.to_numeric(w_small.forcing[PULSE], errors="coerce").to_numpy(dtype=float)
    p_large = pd.to_numeric(w_large.forcing[PULSE], errors="coerce").to_numpy(dtype=float)

    if not (
        np.isfinite(q_small).all()
        and np.isfinite(q_large).all()
        and np.isfinite(p_small).all()
        and np.isfinite(p_large).all()
    ):
        raise ValueError("inflow or pulse forcing contains non-finite values")

    first_s = int(np.flatnonzero(p_small > 0.0)[0])
    first_l = int(np.flatnonzero(p_large > 0.0)[0])
    if first_s < 2 or first_s != first_l:
        raise ValueError("small_wave and large_wave must share the same pre-pulse baseline window")

    base_s = float(q_small[:first_s].mean())
    base_l = float(q_large[:first_l].mean())
    if base_s <= 0.0 or abs(base_l - base_s) > 1e-6 * base_s:
        raise ValueError(
            f"variants must share positive base flow (got small={base_s:.4g}, large={base_l:.4g})"
        )

    vol_s = float(p_small.sum())
    vol_l = float(p_large.sum())
    if vol_s <= 0.0 or vol_l <= vol_s:
        raise ValueError(
            f"large_wave flood volume ({vol_l:.4g}) must strictly exceed small_wave ({vol_s:.4g})"
        )

    hours = np.arange(len(q_small), dtype=float) * w_small.dt_days * 24.0
    c_small = float(hours @ p_small / vol_s)
    c_large = float(hours @ p_large / vol_l)
    if abs(c_large - c_small) > 1e-6 * max(c_small, 1.0):
        raise ValueError("small_wave and large_wave must share identical inflow pulse timing")

    return q_small, q_large, base_s


@criterion("flood_amplitude_celerity", paired=True)
def flood_amplitude_celerity(
    runs: dict[str, RunResult], probe: ProbeSpec, params: dict
) -> CriterionResult:
    """Verify strict nonlinear flood speedup and Manning finite-amplitude speed-ratio scaling."""
    small_name = str(params.get("small", "small_wave"))
    large_name = str(params.get("large", "large_wave"))
    rel_tol = float(params.get("relative_tolerance", 0.05))
    min_tt_h = float(params.get("min_travel_time_hours", 0.25))
    min_speedup = float(params.get("min_speedup_fraction", 0.02))

    small_run = lookup(runs, small_name, "small")
    large_run = lookup(runs, large_name, "large")
    q_small, q_large, base_in = _check_amplitude_pairing(small_run, large_run, probe)

    measured = {}
    for key, name, run in (("small", small_name, small_run), ("large", large_name, large_run)):
        pulse = _measure(run, probe)
        if isinstance(pulse, str):
            return CriterionResult(
                "flood_amplitude_celerity", FAIL, f"{name}: {pulse}", value=1.0, threshold=rel_tol
            )
        if pulse.travel_time_h is None:
            return CriterionResult(
                "flood_amplitude_celerity",
                FAIL,
                f"{name}: no measurable flood pulse at the outlet",
                value=1.0,
                threshold=rel_tol,
            )
        if pulse.travel_time_h <= min_tt_h:
            return CriterionResult(
                "flood_amplitude_celerity",
                FAIL,
                f"{name}: travel time {pulse.travel_time_h:.3g} h is not above {min_tt_h:g} h",
                value=1.0,
                threshold=rel_tol,
            )
        measured[key] = pulse

    t_small = float(measured["small"].travel_time_h)
    t_large = float(measured["large"].travel_time_h)
    obs_ratio = t_small / t_large

    static = small_run.case.static
    exp_t_small = kinematic_wave_travel_time_hours(q_small, base_in, static)
    exp_t_large = kinematic_wave_travel_time_hours(q_large, base_in, static)
    exp_ratio = exp_t_small / exp_t_large
    residual = obs_ratio / exp_ratio - 1.0

    failures: list[str] = []
    if obs_ratio <= 1.0 + min_speedup:
        failures.append(
            f"larger flood wave did not speed up enough (T_small/T_large={obs_ratio:.4f}, "
            f"required > {1.0 + min_speedup:.2f})"
        )
    if abs(residual) > rel_tol:
        failures.append(
            f"amplitude speed ratio {obs_ratio:.4f} differs from Manning expectation "
            f"{exp_ratio:.4f} by {100.0 * residual:+.2f}% (limit +/-{100.0 * rel_tol:g}%)"
        )

    summary = (
        f"speed ratio {obs_ratio:.4f} against Manning {exp_ratio:.4f} "
        f"({100.0 * residual:+.2f}%; T_small={t_small:.2f} h, T_large={t_large:.2f} h)"
    )
    return CriterionResult(
        "flood_amplitude_celerity",
        FAIL if failures else PASS,
        "; ".join(failures) if failures else summary,
        value=abs(residual),
        threshold=rel_tol,
        diagnostics={
            "t_small_h": t_small,
            "t_large_h": t_large,
            "exp_t_small_h": exp_t_small,
            "exp_t_large_h": exp_t_large,
            "observed_speed_ratio": obs_ratio,
            "expected_speed_ratio": exp_ratio,
            "relative_residual": residual,
        },
    )
