"""Paired test for future temperature information in runoff and snow outputs."""

from __future__ import annotations

import numpy as np

from hydroturing.criteria.base import (
    FAIL,
    PASS,
    CriterionIncompatibleError,
    CriterionResult,
    criterion,
    make_window,
    refuse_non_finite,
)
from hydroturing.criteria.response import lookup
from hydroturing.criteria.snow_response import _declares_no_snow
from hydroturing.protocol import RunResult
from hydroturing.spec import ProbeSpec


def _prefix_errors(
    a: dict[str, np.ndarray], b: dict[str, np.ndarray], split: int, rtol: float
) -> dict[str, float]:
    """Peak errors in units of each output's tolerance, over the common history."""
    ratios = {}
    for name in a:
        reference = a[name][:split]
        tolerance = rtol * max(1.0, float(np.max(np.abs(reference))))
        ratios[name] = float(np.max(np.abs(reference - b[name][:split]))) / tolerance
    return ratios


@criterion("temperature_causality", paired=True)
def temperature_causality(
    runs: dict[str, RunResult], probe: ProbeSpec, params: dict
) -> CriterionResult:
    """A response before the first temperature change always takes precedence."""
    control_name = str(params.get("control", "control"))
    cooled_name = str(params.get("cooled", "cool4"))
    control = lookup(runs, control_name, "control")
    cold = lookup(runs, cooled_name, "cooled")
    a, b = (make_window(run, probe) for run in (control, cold))
    if not control.case.forcing[["time", "pr", "pet"]].equals(
        cold.case.forcing[["time", "pr", "pet"]]
    ):
        raise ValueError("temperature causality requires identical time, pr and pet")
    spin = control.case.spinup_steps
    if spin != cold.case.spinup_steps or not control.case.forcing.iloc[:spin].equals(
        cold.case.forcing.iloc[:spin]
    ):
        raise ValueError("the two runs need identical spinup")
    delta = b.forcing["tas"].to_numpy(float) - a.forcing["tas"].to_numpy(float)
    changed = np.flatnonzero(delta)
    if not np.isfinite(delta).all() or not len(changed) or changed[0] == 0:
        raise ValueError("tas must first change inside the scored window")
    split = int(changed[0])
    when = str(a.forcing["time"].iloc[split])

    columns = ["mrro"]
    for name in ("snw", "snm"):
        if name in a.table or name in b.table:
            columns.append(name)
    for name in columns:
        if name not in a.table or name not in b.table:
            raise ValueError(f"both runs must report {name}")
    refused = refuse_non_finite(
        "temperature_causality", {control_name: a, cooled_name: b}, columns
    )
    if refused:
        return refused
    left = {name: a.table[name].to_numpy(dtype=float) for name in columns}
    right = {name: b.table[name].to_numpy(dtype=float) for name in columns}

    rtol = float(params.get("rtol", 1e-6))
    limit = float(params.get("min_response_mm_day", 0.01))
    if not (np.isfinite(rtol) and np.isfinite(limit) and rtol > 0 and limit >= 0):
        raise ValueError("expected positive rtol and nonnegative response floor")
    ratios = _prefix_errors(left, right, split, rtol)
    worst = max(ratios, key=ratios.get)
    response = float(np.max(np.abs(left["mrro"][split:] - right["mrro"][split:])))
    diagnostics = {
        "cause_step": split,
        "cause_time": when,
        "prefix_ratios": ratios,
        "peak_response_mm_day": response,
        "min_response_mm_day": limit,
    }
    early = ratios[worst] > 1.0
    if early:
        message = f"{worst} changes before {when} by {ratios[worst]:.3g} times tolerance"
    elif response <= limit:
        # A declaration can excuse a weak response only if both snow series
        # support it. It can never erase a measured early change.
        if (
            _declares_no_snow(control)
            and _declares_no_snow(cold)
            and "snw" in left
            and not left["snw"].any()
            and not right["snw"].any()
        ):
            raise CriterionIncompatibleError(
                "declared no snow module, zero snow in both runs and no measurable runoff response"
            )
        return CriterionResult(
            "temperature_causality", FAIL,
            f"insufficient sensitivity: runoff changes by at most {response:.4g} mm/day "
            f"from {when} onward (must exceed {limit:g})",
            diagnostics=diagnostics,
        )
    else:
        message = f"outputs agree before {when}, runoff then changes by {response:.4g} mm/day"

    return CriterionResult(
        "temperature_causality", FAIL if early else PASS, message,
        value=ratios[worst], threshold=1.0, diagnostics=diagnostics,
    )
