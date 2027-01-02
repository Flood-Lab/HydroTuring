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
from hydroturing.criteria.paired_causality import first_change, paired_columns, prefix_errors
from hydroturing.criteria.response import lookup
from hydroturing.criteria.snow_response import _declares_no_snow
from hydroturing.protocol import RunResult
from hydroturing.spec import ProbeSpec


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
    split = first_change(control, cold, "tas")
    when = str(a.forcing["time"].iloc[split])
    columns = paired_columns(a, b, required=("mrro",), optional=("snw", "snm"))
    refused = refuse_non_finite(
        "temperature_causality", {control_name: a, cooled_name: b}, columns
    )
    if refused:
        return refused

    rtol = float(params.get("rtol", 1e-6))
    limit = float(params.get("min_response_mm_day", 0.01))
    if not (np.isfinite(rtol) and np.isfinite(limit) and rtol > 0 and limit >= 0):
        raise ValueError("expected positive rtol and nonnegative response floor")
    errors = prefix_errors(
        a, b, split, columns=columns,
        tolerance=lambda x: rtol * max(1.0, float(np.max(np.abs(x)))),
    )
    ratios = {name: error.ratio for name, error in errors.items()}
    worst = max(ratios, key=ratios.get)
    runoff = b.table["mrro"].to_numpy(float) - a.table["mrro"].to_numpy(float)
    response = float(np.max(np.abs(runoff[split:])))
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
            and "snw" in columns
            and not a.table["snw"].to_numpy(float).any()
            and not b.table["snw"].to_numpy(float).any()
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
