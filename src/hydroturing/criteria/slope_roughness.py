"""Travel-time response of one reach to its bed slope and its roughness."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from hydroturing.criteria.base import FAIL, PASS, CriterionResult, criterion, make_window
from hydroturing.criteria.wave_celerity import _kinematic_celerity
from hydroturing.protocol import RunResult
from hydroturing.spec import ProbeSpec

VARIANTS = ("baseline", "steep", "rough")
PULSE = "_pulse"
# An outflow pulse below this share of the inflow pulse has no centroid worth
# timing. Rounding a constant outflow to three decimals already leaves 0.5 percent.
# `pulse_volume` fails such a run anyway.
MIN_VOLUME_SHARE = 0.01


@dataclass(frozen=True)
class _Pulse:
    """One run's pulse, measured from its own settled outflow."""

    base_in: float
    base_error: float
    base_variation: float
    volume_ratio: float
    travel_time_h: float | None


def _measure(run: RunResult, probe: ProbeSpec) -> _Pulse | str:
    """The pulse, or the reason the model's answer cannot be measured."""
    window = make_window(run, probe)
    pulse_in = pd.to_numeric(window.forcing[PULSE]).to_numpy(float)
    inflow = pd.to_numeric(window.forcing["q_in"]).to_numpy(float)
    first = int(np.flatnonzero(pulse_in > 0)[0])
    if first < 2:
        raise ValueError("the pulse needs at least two scored rows before it")
    base_in = float(inflow[:first].mean())

    outflow = pd.to_numeric(window.table["dis"], errors="coerce").to_numpy(float)
    if not np.isfinite(outflow).all():
        return f"{int((~np.isfinite(outflow)).sum())} non-finite discharge values"

    # The pulse is measured from the outflow the model itself settled on. A
    # base flow off by a tenth of a percent, summed over the week, would
    # otherwise outweigh the volume of the pulse.
    base_out = float(outflow[:first].mean())
    pulse_out = outflow - base_out
    volume_in, volume_out = float(pulse_in.sum()), float(pulse_out.sum())
    hours = np.arange(len(outflow)) * window.dt_days * 24.0
    travel_time = None
    if volume_out > MIN_VOLUME_SHARE * volume_in:
        delay = float(hours @ pulse_out / volume_out - hours @ pulse_in / volume_in)
        # Finite but enormous discharges can still overflow the sums.
        travel_time = delay if np.isfinite(delay) else None
    return _Pulse(
        base_in=base_in,
        base_error=abs(base_out - base_in) / base_in,
        base_variation=float(np.abs(outflow[:first] - base_out).max()) / base_in,
        volume_ratio=volume_out / volume_in,
        travel_time_h=travel_time,
    )


@criterion("pulse_volume")
def pulse_volume(run: RunResult, probe: ProbeSpec, params: dict) -> CriterionResult:
    """The outlet settles on the inflow, and the whole pulse leaves the reach."""
    tolerance = float(params.get("relative_tolerance", 0.05))
    base_tolerance = float(params.get("base_flow_relative_tolerance", 0.01))
    pulse = _measure(run, probe)
    if isinstance(pulse, str):
        return CriterionResult("pulse_volume", FAIL, pulse, threshold=tolerance)

    residual = abs(pulse.volume_ratio - 1.0)
    failures = []
    if max(pulse.base_error, pulse.base_variation) > base_tolerance:
        failures.append(
            f"outflow before the pulse is {100 * pulse.base_error:.2f}% off the base "
            f"inflow and varies by {100 * pulse.base_variation:.2f}% "
            f"(limit {100 * base_tolerance:g}%)"
        )
    if residual > tolerance:
        failures.append(
            f"{100 * pulse.volume_ratio:.1f}% of the pulse left the reach "
            f"(limit 100 +/- {100 * tolerance:g}%)"
        )
    return CriterionResult(
        "pulse_volume",
        FAIL if failures else PASS,
        "; ".join(failures) or f"{100 * pulse.volume_ratio:.2f}% of the pulse left the reach",
        value=residual,
        threshold=tolerance,
        diagnostics={
            "volume_ratio": pulse.volume_ratio,
            "base_relative_error": pulse.base_error,
            "base_relative_variation": pulse.base_variation,
        },
    )


def _check_pairing(runs: dict[str, RunResult]) -> None:
    """The variants may differ in slope or in roughness, and in nothing else."""
    if set(runs) != set(VARIANTS):
        raise ValueError(f"expected variants {sorted(VARIANTS)}, got {sorted(runs)}")
    control = runs["baseline"].case
    for name, changed in (("steep", "slope"), ("rough", "manning_n")):
        case = runs[name].case
        if not case.forcing.equals(control.forcing):
            raise ValueError(f"variant '{name}' must have the control's forcing")
        differs = {
            key
            for key in set(case.static) | set(control.static)
            if case.static.get(key) != control.static.get(key)
        }
        if differs != {changed} or float(case.static[changed]) <= float(control.static[changed]):
            raise ValueError(f"variant '{name}' must raise '{changed}' and change nothing else")


def _travel_times(
    runs: dict[str, RunResult], probe: ProbeSpec, params: dict
) -> tuple[dict[str, float], float] | str:
    """Travel time per variant and the base inflow, or why there is none."""
    _check_pairing(runs)
    floor = float(params.get("min_travel_time_hours", 0.25))
    times, base_in = {}, 0.0
    for name in VARIANTS:
        pulse = _measure(runs[name], probe)
        if isinstance(pulse, str):
            return f"{name}: {pulse}"
        if pulse.travel_time_h is None:
            return f"{name}: no pulse at the outlet to time"
        if pulse.travel_time_h <= floor:
            return (
                f"{name}: travel time {pulse.travel_time_h:.3g} h is not above "
                f"{floor:g} h"
            )
        times[name], base_in = pulse.travel_time_h, pulse.base_in
    return times, base_in


@criterion("slope_roughness_ordering", paired=True)
def slope_roughness_ordering(
    runs: dict[str, RunResult], probe: ProbeSpec, params: dict
) -> CriterionResult:
    """A steeper bed shortens the travel time and a rougher bed lengthens it."""
    measured = _travel_times(runs, probe, params)
    if isinstance(measured, str):
        return CriterionResult("slope_roughness_ordering", FAIL, measured, value=1.0, threshold=0.0)
    times, _ = measured
    failures = []
    if times["steep"] >= times["baseline"]:
        failures.append("a steeper bed does not speed the pulse up")
    if times["rough"] <= times["baseline"]:
        failures.append("a rougher bed does not slow the pulse down")
    summary = ", ".join(f"{name} {times[name]:.2f} h" for name in VARIANTS)
    return CriterionResult(
        "slope_roughness_ordering",
        FAIL if failures else PASS,
        "; ".join([*failures, f"travel time {summary}"]),
        value=float(len(failures)),
        threshold=0.0,
        diagnostics={"travel_time_h": times},
    )


@criterion("slope_roughness_scaling", paired=True)
def slope_roughness_scaling(
    runs: dict[str, RunResult], probe: ProbeSpec, params: dict
) -> CriterionResult:
    """Travel-time ratios match the ratios of the Manning celerity dQ/dA."""
    tolerance = float(params.get("relative_tolerance", 0.05))
    measured = _travel_times(runs, probe, params)
    if isinstance(measured, str):
        return CriterionResult(
            "slope_roughness_scaling", FAIL, measured, value=1.0, threshold=tolerance
        )
    times, base_in = measured
    celerity = {
        name: _kinematic_celerity(base_in, runs[name].case.static, name) for name in VARIANTS
    }
    residuals, parts, diagnostics = [], [], {"travel_time_h": times, "c_kin_m_s": celerity}
    for name, label in (("steep", "slope"), ("rough", "roughness")):
        observed = times["baseline"] / times[name]
        expected = celerity[name] / celerity["baseline"]
        residual = observed / expected - 1.0
        residuals.append(abs(residual))
        parts.append(
            f"{label} speed ratio {observed:.3f} against {expected:.3f} ({100 * residual:+.1f}%)"
        )
        diagnostics[label] = {"observed": observed, "expected": expected, "residual": residual}
    worst = max(residuals)
    return CriterionResult(
        "slope_roughness_scaling",
        PASS if worst <= tolerance else FAIL,
        "; ".join(parts),
        value=worst,
        threshold=tolerance,
        diagnostics=diagnostics,
    )
