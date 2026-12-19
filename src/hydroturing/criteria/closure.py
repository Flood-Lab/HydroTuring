"""Conservation closure, and the fidelity check that protects its denominator.

The 5 percent engineering rule is the accept threshold: if the budget closes
to better than 5 percent of the driving flux, it counts as closed. Two notes
that belong in the methods section of any paper using this.

First, 5 percent is loose next to what a physics model achieves, which is
nearer 1e-6. The rule states engineering acceptability, not numerical rigour,
and the report always carries the measured residual alongside the verdict.

Second, a percentage needs a denominator that does not pass through zero.
Precipitation and channel inflow are strictly non-negative, so they work
directly, and the same series is both the budget's source and its
denominator. Net radiation changes sign every night, so the two cannot be
the same series: the budget needs the signed radiation and the denominator
its absolute value. That is why an energy budget is not a denominator of
this criterion but a criterion of its own, `energy_closure`, which also
applies the absolute floor the night needs and does not difference the
water stores this one does. This module once offered `sum_abs_rn`, which
put |Rn| into the budget itself, so a budget that closed exactly on every
step failed by twice the night-time radiation. It is refused by name.
"""

from __future__ import annotations

import numpy as np

from hydroturing.criteria.base import (
    FAIL, PASS, CriterionResult, Window, criterion, make_window, reported_states, segments,
    storage_at,
)
from hydroturing.protocol import RunResult
from hydroturing.spec import ProbeSpec

DENOMINATORS = {
    "sum_pr": "pr",
    "sum_inflow": "q_in",
}


def denominator_column(
    denom_key: str, criterion_name: str, allowed: tuple[str, ...] | None = None
) -> str:
    """The forcing column a water-budget denominator accumulates.

    Each one is non-negative, so the series is both the budget's source and
    its denominator. `sum_abs_rn` is refused by name rather than as unknown,
    so an author following an older copy of the docs is told where to go.
    `allowed` narrows the choice for a criterion that cannot use them all, so
    the list an unknown key is answered with names only what it accepts.
    """
    if denom_key == "sum_abs_rn":
        raise ValueError(
            f"{criterion_name} has no 'sum_abs_rn' denominator: net radiation "
            "changes sign, so its absolute value cannot be the budget's source. "
            "Score an energy budget with energy_closure, which keeps the signed "
            "radiation in the residual and divides by accumulated |rn|"
        )
    accepted = DENOMINATORS if allowed is None else {
        key: DENOMINATORS[key] for key in allowed
    }
    if denom_key not in accepted:
        raise ValueError(
            f"unknown denominator '{denom_key}' for {criterion_name}; "
            f"expected one of {sorted(accepted)}"
        )
    return accepted[denom_key]


def driving_depth(
    run: RunResult, w: Window, denom_key: str, forcing_var: str, criterion_name: str
) -> np.ndarray:
    """Per-row depth (mm) the denominator's forcing column delivers.

    The driver is taken from the forcing, never from what the model echoed
    back. Rain is a rate in mm/day, so a row delivers the rate times the step.
    q_in is a volumetric river inflow (m3/s), while water-budget sinks and
    storages are catchment-equivalent depths (mm), so it is spread over the
    catchment's area first:

      m3/s * 86400 s/day * dt_days / (area_km2 * 1e6 m2) * 1000 mm/m
      = q_in * 86.4 * dt_days / area_km2.

    Every water-budget criterion takes its driver from here, so no two of them
    can score the same budget in different units.
    """
    if denom_key != "sum_inflow":
        return w.volume(w.forcing[forcing_var])
    message = f"{criterion_name} denominator 'sum_inflow' needs positive static 'area_km2'"
    try:
        area_km2 = float(run.case.static["area_km2"])
    except (KeyError, TypeError, ValueError):
        raise ValueError(message) from None
    if not np.isfinite(area_km2) or area_km2 <= 0:
        raise ValueError(message)
    return np.asarray(w.forcing[forcing_var], dtype=float) * 86.4 * w.dt_days / area_km2


@criterion("closure")
def closure(run: RunResult, probe: ProbeSpec, params: dict) -> CriterionResult:
    """Cumulative budget residual as a share of the driving flux."""
    threshold = float(params.get("threshold", 0.05))
    floor = params.get("floor")
    denom_key = params.get("denominator", "sum_pr")
    forcing_var = denominator_column(denom_key, "closure")

    # A periodic probe may ask for closure on each selected evaluation cycle.
    # The phase window supplies the state immediately before that cycle, so
    # the first interval is not silently dropped from the budget.
    w = make_window(run, probe, params.get("phase"))
    if forcing_var not in w.forcing.columns:
        raise ValueError(
            f"closure denominator '{denom_key}' needs forcing column "
            f"'{forcing_var}', which this probe's generator does not produce"
        )

    # A model that quietly rescales its input is caught separately by
    # forcing_fidelity, not by silently changing the denominator here.
    drive = driving_depth(run, w, denom_key, forcing_var, "closure")

    sinks = params.get("sinks", ["evspsbl", "mrro"])
    optional_sinks = set(params.get("optional_sinks", []))
    outflow = np.zeros(len(w.table))
    for var in sinks:
        if var not in w.table.columns:
            if var in optional_sinks:
                continue
            raise ValueError(f"closure needs '{var}' in the model result")
        outflow += w.volume(w.table[var])

    # A model with an explicit exchange with the outside, a regional
    # groundwater term, an inter-basin transfer, may declare it as `gwex`
    # (positive into the catchment). Declared, it is a source in the budget
    # and the budget can close; hidden, it is the residual. The denominator
    # stays the rain, so a declared source does not dilute the residual.
    sources = params.get("sources", ["gwex"])
    declared = np.zeros(len(w.table))
    for var in sources:
        if var in w.table.columns:
            declared += w.volume(w.table[var])
    drive = drive + declared

    states = params.get("states")
    if states is None:
        states = reported_states(w, probe)
    else:
        states = tuple(states)

    storage = w.storage(states)
    storage_change = float(storage[-1]) - w.storage_initial(states)

    step_residual = drive - outflow - np.diff(storage, prepend=w.storage_initial(states))
    cumulative = float(drive.sum() - outflow.sum() - storage_change)

    # Optionally score each contiguous labelled regime separately. Summing
    # absolute regime residuals prevents an error in one regime from being
    # cancelled by an opposite error in another.
    segment_column = params.get("segment_column")
    segment_residuals = []
    if segment_column is not None:
        cumulative = 0.0
        for label, start, stop in segments(w, segment_column):
            storage_start = storage_at(w, states, start)
            storage_end = float(storage[stop - 1])
            storage_change_segment = storage_end - storage_start
            residual = float(
                drive[start:stop].sum()
                - outflow[start:stop].sum()
                - storage_change_segment
            )
            cumulative += abs(residual)
            segment_residuals.append(
                {
                    "label": label,
                    "start": start,
                    "stop": stop,
                    "residual": residual,
                }
            )

    total_drive = float((drive - declared).sum())
    if total_drive <= 0:
        return CriterionResult(
            name="closure", status=FAIL,
            message=f"denominator {denom_key} accumulated to zero; case is degenerate",
        )

    relative = abs(cumulative) / total_drive
    ok = relative <= threshold
    if floor is not None and not ok:
        # The absolute floor rescues a case where the denominator is small but
        # the residual is physically negligible.
        mean_abs = float(np.abs(step_residual).mean())
        if mean_abs <= float(floor):
            ok = True

    # Closing to machine precision on every step is not physics, it is
    # arithmetic: a model that solves for one budget term as the residual
    # produces exactly this. Flag it rather than reward it.
    suspicious = bool(relative < 1e-10 and np.abs(step_residual).max() < 1e-9)

    return CriterionResult(
        name="closure",
        status=PASS if ok else FAIL,
        value=relative,
        threshold=threshold,
        message=(
            f"cumulative residual {relative:.4%} of {denom_key} "
            f"(limit {threshold:.1%})"
        ),
        diagnostics={
            "cumulative_residual": cumulative,
            "denominator_total": total_drive,
            "declared_sources_total": float(declared.sum()),
            "storage_change": storage_change,
            "max_step_residual": float(np.abs(step_residual).max()),
            "mean_step_residual": float(np.abs(step_residual).mean()),
            "suspicious_exact": suspicious,
            "segment_residuals": segment_residuals,
        },
    )


@criterion("forcing_fidelity")
def forcing_fidelity(run: RunResult, probe: ProbeSpec, params: dict) -> CriterionResult:
    """The model must report back the forcing it was actually given.

    Without this, a model could rescale its input precipitation and close a
    budget against its own private version of the driver.
    """
    rtol = float(params.get("rtol", 1e-6))
    variables = params.get("variables", ["pr"])
    w = make_window(run, probe)

    worst_var, worst = None, 0.0
    for var in variables:
        if var not in w.table.columns or var not in w.forcing.columns:
            continue
        given = np.asarray(w.forcing[var], dtype=float)
        echoed = np.asarray(w.table[var], dtype=float)
        scale = max(float(np.abs(given).mean()), 1e-12)
        deviation = float(np.abs(echoed - given).max() / scale)
        if deviation > worst:
            worst_var, worst = var, deviation

    ok = worst <= rtol
    return CriterionResult(
        name="forcing_fidelity",
        status=PASS if ok else FAIL,
        value=worst,
        threshold=rtol,
        message=(
            "reported forcing matches the input"
            if ok
            else f"'{worst_var}' deviates from the given forcing by {worst:.3e} (relative)"
        ),
        diagnostics={"worst_variable": worst_var},
    )
