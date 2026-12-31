"""Bounds on a flood routed through a reach that adds no water."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from hydroturing.criteria.base import FAIL, PASS, CriterionResult, criterion, make_window
from hydroturing.protocol import RunResult
from hydroturing.spec import ProbeSpec

VARIANTS = ("short", "long")
FLOOD = "_flood"


@dataclass(frozen=True)
class _Flood:
    """One run's flood, as shares of the prescribed one."""

    base_error: float
    base_variation: float
    volume_ratio: float
    peak: float
    dip: float


def _measure(run: RunResult, probe: ProbeSpec) -> _Flood | str:
    """The routed flood, or the reason the model's answer cannot be measured."""
    window = make_window(run, probe)
    flood_in = pd.to_numeric(window.forcing[FLOOD]).to_numpy(float)
    inflow = pd.to_numeric(window.forcing["q_in"]).to_numpy(float)
    first = int(np.flatnonzero(flood_in > 0)[0])
    if first < 2:
        raise ValueError("the flood needs at least two scored rows before it")
    base_in, amplitude = float(inflow[:first].mean()), float(flood_in.max())

    outflow = pd.to_numeric(window.table["dis"], errors="coerce").to_numpy(float)
    if not np.isfinite(outflow).all():
        return f"{int((~np.isfinite(outflow)).sum())} non-finite discharge values"

    base_out = float(outflow[:first].mean())
    return _Flood(
        base_error=abs(base_out - base_in) / base_in,
        base_variation=float(np.abs(outflow[:first] - base_out).max()) / base_in,
        # Volume is measured from the outflow the model settled on: an offset
        # inside the precondition, summed over the window, could otherwise
        # outweigh the tolerance. Peak and dip are read against the inflow.
        volume_ratio=float((outflow - base_out).sum() / flood_in.sum()),
        peak=float(outflow.max() - base_in) / amplitude,
        dip=float(base_in - outflow.min()) / amplitude,
    )


@criterion("flood_volume")
def flood_volume(run: RunResult, probe: ProbeSpec, params: dict) -> CriterionResult:
    """The outlet settles on the inflow, and the whole flood leaves the reach."""
    tolerance = float(params.get("relative_tolerance", 0.05))
    base_tolerance = float(params.get("base_flow_relative_tolerance", 0.01))
    flood = _measure(run, probe)
    if isinstance(flood, str):
        return CriterionResult("flood_volume", FAIL, flood, threshold=tolerance)
    residual = abs(flood.volume_ratio - 1.0)
    failures = []
    if max(flood.base_error, flood.base_variation) > base_tolerance:
        failures.append(
            f"outflow before the flood is {100 * flood.base_error:.2f}% off the base "
            f"inflow and varies by {100 * flood.base_variation:.2f}% "
            f"(limit {100 * base_tolerance:g}%)"
        )
    if residual > tolerance:
        failures.append(
            f"{100 * flood.volume_ratio:.1f}% of the flood left the reach "
            f"(limit 100 +/- {100 * tolerance:g}%)"
        )
    return CriterionResult(
        "flood_volume",
        FAIL if failures else PASS,
        "; ".join(failures) or f"{100 * flood.volume_ratio:.2f}% of the flood left the reach",
        value=residual,
        threshold=tolerance,
        diagnostics={
            "volume_ratio": flood.volume_ratio,
            "base_relative_error": flood.base_error,
            "base_relative_variation": flood.base_variation,
        },
    )


def _reaches(runs: dict[str, RunResult], probe: ProbeSpec) -> dict[str, _Flood] | str:
    """Both reaches measured, once it is certain they differ in length alone."""
    if set(runs) != set(VARIANTS):
        raise ValueError(f"expected variants {sorted(VARIANTS)}, got {sorted(runs)}")
    short, long = runs["short"].case, runs["long"].case
    if not short.forcing.equals(long.forcing):
        raise ValueError("the two reaches must have the same forcing")
    differs = {
        key
        for key in set(short.static) | set(long.static)
        if short.static.get(key) != long.static.get(key)
    }
    if differs != {"reach_length_m"} or (
        float(long.static["reach_length_m"]) <= float(short.static["reach_length_m"])
    ):
        raise ValueError("the long reach must be longer and otherwise identical")
    measured = {}
    for name in VARIANTS:
        flood = _measure(runs[name], probe)
        if isinstance(flood, str):
            return f"{name}: {flood}"
        measured[name] = flood
    return measured


def _bounded(name: str, values: dict[str, float], tolerance: float, what: str) -> CriterionResult:
    worst = max(values.values())
    return CriterionResult(
        name,
        PASS if worst <= tolerance else FAIL,
        f"{what} "
        + ", ".join(f"{key} {100 * value:+.1f}%" for key, value in values.items())
        + f" of the flood amplitude (limit {100 * tolerance:g}%)",
        value=worst,
        threshold=tolerance,
        diagnostics=dict(values),
    )


@criterion("flood_peak_growth", paired=True)
def flood_peak_growth(
    runs: dict[str, RunResult], probe: ProbeSpec, params: dict
) -> CriterionResult:
    """Neither reach delivers a higher peak than it was given."""
    tolerance = float(params.get("relative_tolerance", 0.05))
    floods = _reaches(runs, probe)
    if isinstance(floods, str):
        return CriterionResult("flood_peak_growth", FAIL, floods, value=1.0, threshold=tolerance)
    growth = {name: flood.peak - 1.0 for name, flood in floods.items()}
    return _bounded("flood_peak_growth", growth, tolerance, "outlet peak above the inlet peak:")


@criterion("flood_dip", paired=True)
def flood_dip(runs: dict[str, RunResult], probe: ProbeSpec, params: dict) -> CriterionResult:
    """Neither reach falls below the base flow it settled on."""
    tolerance = float(params.get("relative_tolerance", 0.05))
    floods = _reaches(runs, probe)
    if isinstance(floods, str):
        return CriterionResult("flood_dip", FAIL, floods, value=1.0, threshold=tolerance)
    dip = {name: flood.dip for name, flood in floods.items()}
    return _bounded("flood_dip", dip, tolerance, "outflow below base flow:")


@criterion("flood_peak_length_order", paired=True)
def flood_peak_length_order(
    runs: dict[str, RunResult], probe: ProbeSpec, params: dict
) -> CriterionResult:
    """The longer reach does not deliver the higher peak."""
    tolerance = float(params.get("relative_tolerance", 0.05))
    floods = _reaches(runs, probe)
    if isinstance(floods, str):
        return CriterionResult(
            "flood_peak_length_order", FAIL, floods, value=1.0, threshold=tolerance
        )
    excess = {"long over short": floods["long"].peak - floods["short"].peak}
    return _bounded("flood_peak_length_order", excess, tolerance, "peak excess:")
