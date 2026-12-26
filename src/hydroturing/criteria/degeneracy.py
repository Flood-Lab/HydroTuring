"""Anti-degeneracy: the model has to actually be doing hydrology.

A pure closure test has a trivial solution. Set runoff to zero, set
evapotranspiration equal to precipitation, hold storage constant, and the
water balance closes exactly on every seed forever. Such a model conserves
water perfectly and knows nothing.

Randomised forcing does not help here either, because the degenerate answer
is correct for every possible forcing. The defence has to assert that the
model produces a non-trivial partition and responds to what it is given.
"""

from __future__ import annotations

import numpy as np

from hydroturing.criteria.base import (
    FAIL,
    PASS,
    CriterionResult,
    criterion,
    depth_series,
    make_window,
    refuse_non_finite,
    segments,
)
from hydroturing.protocol import RunResult
from hydroturing.spec import ProbeSpec


@criterion("non_degenerate")
def non_degenerate(
    run: RunResult, probe: ProbeSpec, params: dict
) -> CriterionResult:
    """Partition, variability, and response to forcing must all be non-trivial."""
    ratio_lo, ratio_hi = params.get("runoff_ratio", [0.02, 0.98])
    min_cv = float(params.get("min_flux_cv", 0.1))
    # `null` turns the response check off. It assumes runoff is driven by
    # recent rainfall, which is not true of a snow-dominated catchment, where
    # runoff follows melt timing instead. A probe spanning that range has to be
    # able to say the test does not apply rather than fail honest models with
    # it.
    min_response = params.get("min_response", 0.05)
    min_response = None if min_response is None else float(min_response)
    cv_vars = params.get("cv_variables", ["mrro", "evspsbl"])

    w = make_window(run, probe)
    # Read first: a stage on the wrong datum makes the probe N/A, and a blank
    # in the same column must not turn that into a violation.
    depth = (
        depth_series(run)[run.case.spinup_steps:]
        if "stage" in cv_vars and "stage" in w.table.columns
        else None
    )
    pr = np.asarray(w.forcing["pr"], dtype=float)
    total_pr = float(pr.sum())
    # The exchange is read for the runoff ratio alone, and a record without rain
    # has no such ratio, so a gap in `gwex` there takes nothing away.
    takes_ratio = "mrro" in w.table.columns and total_pr > 0
    read = ["mrro", "gwex", *cv_vars] if takes_ratio else ["mrro", *cv_vars]
    refused = refuse_non_finite("non_degenerate", w, read)
    if refused:
        return refused
    failures = []
    diagnostics: dict[str, float] = {}

    # The runoff ratio is a climatological statistic. It says something about
    # the partition only once storage has cycled, which takes a year; over a
    # shorter scored window it measures the storage change instead. A melt
    # flood returns several times the rain that fell in that month and a
    # dry-down returns almost none, and neither is degenerate. So the bounds
    # are applied to a window of at least a year and reported, not judged,
    # on a flood-event window.
    scored_days = len(w.table) * w.dt_days
    if takes_ratio:
        # A declared exchange with the outside (`gwex`) is water the model
        # says it received; the runoff ratio is taken against everything
        # that came in, so a declared source is not mistaken for runoff
        # from nowhere.
        supply = total_pr
        if "gwex" in w.table.columns:
            supply += float(np.asarray(w.table["gwex"], dtype=float).sum())
        runoff_ratio = float(
            np.asarray(w.table["mrro"], dtype=float).sum() / max(supply, 1e-12)
        )
        diagnostics["runoff_ratio"] = runoff_ratio
        if scored_days < 365:
            diagnostics["runoff_ratio_check"] = (
                f"not applied: scored window is {scored_days:g} days, under a year"
            )
        elif not (ratio_lo <= runoff_ratio <= ratio_hi):
            failures.append(
                f"runoff ratio {runoff_ratio:.4f} outside [{ratio_lo:g}, {ratio_hi:g}]"
            )

    for var in cv_vars:
        if var not in w.table.columns:
            continue
        values = (
            depth if var == "stage"
            else np.asarray(w.table[var], dtype=float)
        )
        mean = float(values.mean())
        cv = float(values.std() / mean) if abs(mean) > 1e-12 else 0.0
        diagnostics[f"cv_{var}"] = cv
        if cv < min_cv:
            failures.append(
                f"{var} is nearly constant (cv {cv:.4f} < {min_cv:g})"
            )

    # A model that ignores its forcing entirely is degenerate even if its
    # fluxes happen to vary. Correlate runoff against precipitation smoothed
    # over a short window, so that legitimate baseflow lag is not punished.
    if min_response is not None and "mrro" in w.table.columns and len(pr) > 30:
        import pandas as pd

        smooth_pr = pd.Series(pr).rolling(7, min_periods=1).mean().to_numpy()
        runoff = np.asarray(w.table["mrro"], dtype=float)
        if runoff.std() > 1e-12 and smooth_pr.std() > 1e-12:
            response = float(np.corrcoef(smooth_pr, runoff)[0, 1])
        else:
            response = 0.0
        diagnostics["runoff_precip_correlation"] = response
        if response < min_response:
            failures.append(
                f"runoff barely responds to precipitation (r {response:.3f} < {min_response:g})"
            )

    ok = not failures
    return CriterionResult(
        name="non_degenerate",
        status=PASS if ok else FAIL,
        value=diagnostics.get("runoff_ratio"),
        message=(
            "partition and variability are non-trivial"
            if ok
            else "; ".join(failures)
        ),
        diagnostics=diagnostics,
    )


@criterion("snowpack_response")
def snowpack_response(
    run: RunResult, probe: ProbeSpec, params: dict
) -> CriterionResult:
    """Snow storage must build during cold stages and deplete during melt."""
    min_peak_fraction = float(
        params.get("min_peak_fraction", 0.5)
    )  # peak snow storage must be at least this fraction of precipitation over the accumulation + storage stretch
    max_melt_fraction = float(
        params.get("max_melt_fraction", 0.1)
    )  # final snow storage at the end of the melt stage must be no more than this fraction of the peak snow storage
    state = params.get("state", "snw")
    precipitation = params.get("precipitation", "pr")
    segment_column = params.get("segment_column", "_regime")
    accumulation_label = params.get("accumulation_label", "accumulation")
    storage_label = params.get("storage_label", "storage")
    melt_label = params.get("melt_label", "melt")

    w = make_window(run, probe)
    failures = []
    diagnostics: dict[str, float] = {}

    if state not in w.table.columns:
        raise ValueError(
            f"snowpack_response needs '{state}' in the model result"
        )
    if precipitation not in w.forcing.columns:
        raise ValueError(
            f"snowpack_response needs forcing column '{precipitation}'"
        )
    refused = refuse_non_finite("snowpack_response", w, [state])
    if refused:
        return refused

    snow = np.asarray(w.table[state], dtype=float)
    pr = w.volume(w.forcing[precipitation])

    # The response check is defined over complete snow cycles. Contiguous
    # regime blocks keep two accumulation or melt stages from being combined
    # across cycles, which would allow one cycle to compensate for another.
    blocks = segments(w, segment_column)
    if len(blocks) % 3 != 0:
        raise ValueError(
            "snowpack_response expects complete accumulation-storage-melt cycles"
        )

    for i in range(0, len(blocks), 3):
        accumulation, storage, melt = blocks[i : i + 3]
        labels = (accumulation[0], storage[0], melt[0])
        expected = (accumulation_label, storage_label, melt_label)
        if labels != expected:
            raise ValueError(
                f"snowpack_response expects regimes {expected}, got {labels}"
            )

        _, accumulation_start, _ = accumulation
        _, _, storage_end = storage
        _, _, melt_end = melt

        # Peak snow storage is judged against precipitation over the combined
        # accumulation and storage stretch. An honest snow model should retain
        # a substantial fraction of that cold-stage input instead of passing
        # all precipitation straight through with no snowpack.
        total_pr = float(pr[accumulation_start:storage_end].sum())
        if total_pr <= 0:
            raise ValueError(
                "accumulation + storage stretch contains no precipitation"
            )

        peak_snow = float(snow[accumulation_start:storage_end].max())
        final_snow = float(snow[melt_end - 1])

        peak_fraction = peak_snow / total_pr

        # Melt depletion is measured relative to the snowpack that actually
        # formed, not to precipitation. A model therefore has to both build a
        # material pack in the cold stages and remove most of it by the end of
        # the following melt stage.
        melt_fraction = final_snow / peak_snow if peak_snow > 1e-12 else 0.0

        cycle = i // 3 + 1
        diagnostics[f"cycle_{cycle}_peak_fraction"] = peak_fraction
        diagnostics[f"cycle_{cycle}_melt_fraction"] = melt_fraction

        if peak_fraction < min_peak_fraction:
            failures.append(
                f"cycle {cycle} peak snow fraction {peak_fraction:.4f} "
                f"< {min_peak_fraction:g}"
            )

        if peak_snow > 1e-12 and melt_fraction > max_melt_fraction:
            failures.append(
                f"cycle {cycle} melt-end snow fraction {melt_fraction:.4f} "
                f"> {max_melt_fraction:g}"
            )

    ok = not failures
    return CriterionResult(
        name="snowpack_response",
        status=PASS if ok else FAIL,
        message=(
            "snow accumulation and melt are non-trivial"
            if ok
            else "; ".join(failures)
        ),
        diagnostics=diagnostics,
    )
