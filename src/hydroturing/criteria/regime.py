"""Does conservation survive outside the range the model has seen?

A model can learn closure as a statistical regularity of its training
distribution rather than as a structural property, and nothing in a
single-window budget check will notice: the ordinary years dominate the
cumulative residual and the one record storm disappears into it.

`regime_transfer` scores the budget separately over labelled stretches of the
record and compares them. The generator marks each step with a `_regime`
column — `_` because the harness strips those columns before staging, so the
model is never handed a label saying which part it is being tested on. It has
to be told apart by its physics, from the forcing alone.

Two conditions, both necessary. The out-of-range stretch must close on its own
terms, and it must not close conspicuously worse than the in-range stretch. The
first alone lets a model with a large uniform error hide; the second alone is
meaningless for a model whose reference residual is already floating-point
noise, which is why the degradation test carries a floor.
"""

from __future__ import annotations

import numpy as np

from hydroturing.criteria.base import (
    FAIL,
    PASS,
    CriterionResult,
    criterion,
    make_window,
    segments,
    storage_at,
    reported_states,
)
from hydroturing.criteria.closure import denominator_column, driving_depth, term_depth
from hydroturing.protocol import RunResult
from hydroturing.spec import ProbeSpec


def _block_residual(w, states, depth, declared, outflow, start, stop):
    """Cumulative budget residual and driver total over one block of steps.

    `depth`, `declared` and `outflow` are per-row depths over the whole window,
    from the same conversion `closure` uses, so a discharge on either side is
    spread over the catchment here as it is there. A declared exchange with the
    outside (`gwex`, positive into the catchment) is a source in the budget, as
    it is in `closure`; the denominator stays the forcing alone, so a declared
    source does not dilute the residual.
    """
    drive = depth[start:stop]
    declared = declared[start:stop]
    outflow = outflow[start:stop]

    storage_end = float(w.storage(states)[stop - 1]) if states else 0.0
    storage_start = storage_at(w, states, start)

    residual = float(
        drive.sum() + declared.sum() - outflow.sum() - (storage_end - storage_start)
    )
    return residual, float(drive.sum())


def _gaps(w, fluxes, states) -> list[str]:
    """Reported budget terms with a missing or infinite value, each with its
    count and first date.

    The harness checks only the columns a probe requires, so a blank in an
    optional one, a declared `gwex` or a store the probe did not ask for, gets
    this far. Leaving such a term out is allowed; reporting it with a hole in
    it is not.
    """
    found = []
    for var in dict.fromkeys((*fluxes, *states)):
        if var not in w.table.columns:
            continue
        bad = ~np.isfinite(np.asarray(w.table[var], dtype=float))
        if bad.any():
            first = w.table["time"].iloc[int(np.flatnonzero(bad)[0])]
            found.append(f"'{var}' ({int(bad.sum())}, the first on {first})")
        elif var in states and not np.isfinite(float(w.state0[var])):
            found.append(f"'{var}' (at the end of the spinup)")
    return found


@criterion("regime_transfer")
def regime_transfer(run: RunResult, probe: ProbeSpec, params: dict) -> CriterionResult:
    """The budget must close out of range as well as it closes in range."""
    reference_label = str(params.get("reference", "reference"))
    extrapolation_label = str(params.get("extrapolation", "extrapolation"))
    threshold = float(params.get("threshold", 0.05))
    max_degradation = float(params.get("max_degradation", 3.0))
    # Without this floor the degradation test is unusable: an exact model has a
    # reference residual near 1e-15, and three times nothing is nothing.
    degradation_floor = float(params.get("degradation_floor", 0.005))
    sinks = params.get("sinks", ["evspsbl", "mrro"])
    sources = params.get("sources", ["gwex"])

    denom_key = params.get("denominator", "sum_pr")
    forcing_var = denominator_column(
        denom_key, "regime_transfer", allowed=("sum_pr", "sum_inflow")
    )

    w = make_window(run, probe)
    if forcing_var not in w.forcing.columns:
        raise ValueError(
            f"regime_transfer denominator '{denom_key}' needs forcing column "
            f"'{forcing_var}', which this probe's generator does not produce"
        )
    # q_in arrives in m3/s and is spread over the catchment here, exactly as
    # closure does it, and so is a dis sink below; rain is already a depth rate.
    depth = driving_depth(run, w, denom_key, forcing_var, "regime_transfer")

    states = reported_states(w, probe)
    blocks = segments(w)
    found = {label for label, _, _ in blocks}
    for needed in (reference_label, extrapolation_label):
        if needed not in found:
            raise ValueError(
                f"regime_transfer expects a '{needed}' regime in the scored "
                f"window; the generator labelled {sorted(found)}"
            )

    declared = np.zeros(len(w.table))
    for var in sources:
        if var in w.table.columns:
            declared += term_depth(
                run, w, var, w.table[var], f"regime_transfer source '{var}'"
            )
    outflow = np.zeros(len(w.table))
    for var in sinks:
        if var not in w.table.columns:
            raise ValueError(f"regime_transfer needs '{var}' in the model result")
        outflow += term_depth(run, w, var, w.table[var], f"regime_transfer sink '{var}'")

    # A NaN compares false against every limit, and one in the reference stretch
    # makes the degradation limit itself NaN, so a hole in the reported budget
    # would switch the comparison off and read as a pass.
    gaps = _gaps(w, (*sinks, *sources), states)
    if gaps:
        return CriterionResult(
            name="regime_transfer", status=FAIL,
            message=f"the model reports non-finite budget terms: {', '.join(gaps)}",
            diagnostics={"non_finite_terms": gaps},
        )

    totals = {reference_label: [0.0, 0.0], extrapolation_label: [0.0, 0.0]}
    for label, start, stop in blocks:
        if label not in totals:
            continue
        residual, drive = _block_residual(
            w, states, depth, declared, outflow, start, stop
        )
        # Residuals are accumulated in absolute value across blocks so that a
        # gain in one stretch cannot cancel a loss in another and report a
        # model as conservative when it is merely inconsistent.
        totals[label][0] += abs(residual)
        totals[label][1] += drive

    ref_residual, ref_drive = totals[reference_label]
    ext_residual, ext_drive = totals[extrapolation_label]

    if not np.isfinite([ref_residual, ext_residual]).all():
        # Finite values can still overflow when they are summed.
        return CriterionResult(
            name="regime_transfer", status=FAIL,
            message="the model's budget terms overflow when summed over a stretch",
        )

    if ext_drive <= 0:
        return CriterionResult(
            name="regime_transfer", status=FAIL,
            message=(
                f"the '{extrapolation_label}' regime accumulated no "
                f"{denom_key}; there is nothing out of range to test against"
            ),
        )

    ext_relative = ext_residual / ext_drive
    ref_relative = ref_residual / ref_drive if ref_drive > 0 else 0.0
    allowed = max(max_degradation * ref_relative, degradation_floor)

    failures = []
    if ext_relative > threshold:
        failures.append(
            f"residual out of range is {ext_relative:.4%} of {denom_key} "
            f"(limit {threshold:.1%})"
        )
    if ext_relative > allowed:
        ratio = ext_relative / ref_relative if ref_relative > 0 else float("inf")
        failures.append(
            f"closure degrades {ratio:.1f}x out of range "
            f"({ref_relative:.4%} in range, {ext_relative:.4%} out, "
            f"limit {allowed:.4%})"
        )

    ok = not failures
    return CriterionResult(
        name="regime_transfer",
        status=PASS if ok else FAIL,
        value=ext_relative,
        threshold=min(threshold, allowed),
        message=(
            f"closure holds out of range ({ref_relative:.4%} in range, "
            f"{ext_relative:.4%} out)"
            if ok
            else "; ".join(failures)
        ),
        diagnostics={
            "reference_relative": ref_relative,
            "extrapolation_relative": ext_relative,
            "degradation_allowed": allowed,
            "reference_denominator": ref_drive,
            "extrapolation_denominator": ext_drive,
            "n_blocks": len(blocks),
        },
    )
