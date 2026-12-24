"""Snow that answers the temperature: colder winters must hold the water longer.

Phase-counterfactual asks that turning snow into rain leave the integrated
volumes alone, and a model that ignores the temperature passes it trivially,
because nothing changes. Warming-response uses a snow-free catchment. So no
probe asks the snow to respond to the air at all. This one cools the winters
over the same precipitation, a degree at a time, and asks for what must
follow: more of the water held as snow and released later, so averaged over
the water years the runoff moves later and the winter runoff falls.
"""

from __future__ import annotations

import numpy as np

from hydroturing.criteria.base import (
    FAIL,
    PASS,
    CriterionIncompatibleError,
    CriterionResult,
    criterion,
    make_window,
)
from hydroturing.protocol import RunResult
from hydroturing.spec import ProbeSpec

WATER_YEAR_START_DOY = 273  # 1 October, in the `day % 365` convention
WINTER = (31, 182)  # days into the water year: November to March


def _water_years(run: RunResult, n_rows: int) -> list[slice]:
    """Complete water years inside the window, by row."""
    spinup = run.case.spinup_steps
    doy = (spinup + np.arange(n_rows)) % 365
    starts = np.flatnonzero(doy == WATER_YEAR_START_DOY)
    return [slice(s, s + 365) for s in starts if s + 365 <= n_rows]


def _declares_no_snow(run: RunResult) -> bool:
    """True when run.json says the model has no snow store.

    The contract's way is `zero_stores`; a model may also say it in its notes.
    This reads only the declaration. The criterion accepts it only when the
    reported snow is zero in every variant, because a declaration must never
    help a model.
    """
    meta = run.meta if isinstance(run.meta, dict) else {}
    zero = meta.get("zero_stores")
    if isinstance(zero, (dict, list, tuple, set)) and "snw" in zero:
        return True
    notes = meta.get("notes")
    note = str(notes.get("snw", "")).lower() if isinstance(notes, dict) else ""
    return "no snow" in note


def _centre_of_timing(q: np.ndarray) -> float:
    total = q.sum()
    return float((np.arange(len(q)) * q).sum() / total) if total > 0 else float("nan")


def _snow_season(snw: np.ndarray) -> tuple[float, int]:
    """Peak water equivalent, and the last day of the water year with snow on the ground.

    The last day with at least 1 mm rather than the first melt-out after the
    peak, because a winter can build and lose more than one pack, and colder
    air may move which of them is the largest without the snow leaving earlier.
    """
    lying = np.flatnonzero(snw >= 1.0)
    return float(snw.max()), int(lying[-1]) if len(lying) else -1


@criterion("cooling_response", paired=True)
def cooling_response(
    runs: dict[str, RunResult], probe: ProbeSpec, params: dict
) -> CriterionResult:
    """Colder winters over the same precipitation must delay the runoff.

    Along the ladder of cooler variants, the runoff centre of timing (Stewart
    et al. 2005), averaged over the water years, must not move earlier, within
    `timing_tolerance_days`. Single water years are not held to this: in a
    dry year a later melt can lose part of the spring peak to evaporation, so
    that year's centre moves earlier while the snow behaves correctly. At
    `floor_variant`, the mean shift must be at
    least `min_timing_shift_days` later and the November to March runoff
    must fall by at least `min_winter_drop` of the control's, because a
    response of nothing is what a model blind to the temperature gives.
    Where the model reports snow, each season's peak may not fall (within
    `snow_tolerance_mm`) and its melt-out may not come earlier (within
    `meltout_tolerance_days`) as the winters cool.

    A model that declares it has no snow store (`snw` under `zero_stores` in
    its run.json, or a note saying so) and reports `snw` as zero in every
    variant is N/A: without snow, cooling winters does not have to move its
    runoff. A declaration the reported snow contradicts is ignored and the
    model is scored, and snow that is merely zero is not a declaration.
    Non-finite `snw` fails. A model that reports runoff only is scored on the
    timing.
    """
    control_name = str(params.get("control", "control"))
    ladder = list(params.get("ladder", ["cool1", "cool2", "cool4"]))
    floor_variant = str(params.get("floor_variant", ladder[len(ladder) // 2]))
    min_shift = float(params.get("min_timing_shift_days", 1.0))
    min_winter_drop = float(params.get("min_winter_drop", 0.05))
    timing_tol = float(params.get("timing_tolerance_days", 0.5))
    snow_tol = float(params.get("snow_tolerance_mm", 1.0))
    meltout_tol = int(params.get("meltout_tolerance_days", 1))

    names = [control_name, *ladder]
    for name in names:
        if name not in runs:
            raise ValueError(
                f"variant '{name}' is not one of this probe's variants ({sorted(runs)})"
            )
    windows = {name: make_window(runs[name], probe) for name in names}
    control = windows[control_name]
    if control.dt_days != 1.0:
        raise ValueError("cooling_response reads water years by row and needs a daily step")
    for name in ladder:
        for column in ("pr", "pet"):
            a = np.asarray(control.forcing[column], dtype=float)
            b = np.asarray(windows[name].forcing[column], dtype=float)
            if not np.allclose(a, b, rtol=0, atol=1e-9):
                raise ValueError(f"'{column}' differs between control and '{name}'")
        if np.allclose(control.forcing["tas"], windows[name].forcing["tas"], rtol=0, atol=1e-9):
            raise ValueError(f"variant '{name}' does not change the temperature")

    # Snow is checked whenever it is reported: a pack that appears only in a
    # cooler variant must still grow and last along the rest of the ladder.
    has_snow = all("snw" in windows[name].table.columns for name in names)
    snw = {
        name: np.asarray(windows[name].table["snw"], dtype=float) for name in names
    } if has_snow else {}
    bad_snow = [name for name in names if has_snow and not np.isfinite(snw[name]).all()]
    if bad_snow:
        return CriterionResult(
            name="cooling_response",
            status=FAIL,
            value=float("nan"),
            threshold=min_shift,
            message=f"snw is not finite in {bad_snow}, so the snow checks cannot be made",
            diagnostics={"reports_snow": True, "non_finite_snw": bad_snow},
        )
    # The declaration is accepted only when the reported snow bears it out,
    # because it may only cost the model (AGENTS.md, zero_stores).
    if (
        _declares_no_snow(runs[control_name])
        and has_snow
        and all(not snw[name].any() for name in names)
    ):
        raise CriterionIncompatibleError(
            "the model declares it has no snow module and reports no snow in any "
            "variant, so colder winters do not have to move its runoff"
        )

    years = _water_years(runs[control_name], len(control.table))
    if not years:
        raise ValueError("the window holds no complete water year")

    def per_year(name: str):
        q = np.asarray(windows[name].table["mrro"], dtype=float)
        ct = [_centre_of_timing(q[y]) for y in years]
        winter = sum(float(q[y][WINTER[0]:WINTER[1]].sum()) for y in years)
        snow = None
        if has_snow:
            snow = [_snow_season(snw[name][y]) for y in years]
        return ct, winter, snow

    stats = {name: per_year(name) for name in names}
    failures: list[str] = []
    for name in names:
        undefined = [k + 1 for k, ct in enumerate(stats[name][0]) if not np.isfinite(ct)]
        if undefined:
            failures.append(
                f"{name}: water year(s) {undefined} have no runoff, so their timing is undefined"
            )
    for lower, colder in zip(names, names[1:]):
        ct_a, _, snow_a = stats[lower]
        ct_b, _, snow_b = stats[colder]
        mean_a, mean_b = float(np.mean(ct_a)), float(np.mean(ct_b))
        if mean_b < mean_a - timing_tol:
            failures.append(
                f"runoff moved {mean_a - mean_b:.1f} days earlier on average from "
                f"{lower} to {colder}, under colder winters"
            )
        if snow_a is not None:
            for k, ((pa, ma), (pb, mb)) in enumerate(zip(snow_a, snow_b)):
                if pb < pa - snow_tol:
                    failures.append(
                        f"water year {k + 1}: peak snow fell from {pa:.0f} to {pb:.0f} mm "
                        f"from {lower} to {colder}"
                    )
                if mb < ma - meltout_tol:
                    failures.append(
                        f"water year {k + 1}: the last snow left {ma - mb} days earlier "
                        f"from {lower} to {colder}"
                    )

    ct_c, winter_c, _ = stats[control_name]
    ct_f, winter_f, _ = stats[floor_variant]
    shift = float(np.mean(ct_f) - np.mean(ct_c))
    drop = (winter_c - winter_f) / winter_c if winter_c > 0 else float("nan")
    if not shift >= min_shift:
        failures.append(
            f"{floor_variant}: runoff moved {shift:+.1f} days on average; at least "
            f"{min_shift:g} day later is expected when the winters are colder"
        )
    if not drop >= min_winter_drop:
        failures.append(
            f"{floor_variant}: winter runoff fell by {drop:.1%}; at least "
            f"{min_winter_drop:.0%} is expected"
        )

    ok = not failures
    return CriterionResult(
        name="cooling_response",
        status=PASS if ok else FAIL,
        value=shift,
        threshold=min_shift,
        message=(
            f"colder winters hold the water longer: at {floor_variant} the runoff moves "
            f"{shift:+.1f} days and winter runoff falls {drop:.0%}"
            + (", and the snowpack grows and lasts along the ladder" if has_snow else "")
            if ok
            else "; ".join(failures[:6]) + (f" (and {len(failures) - 6} more)" if len(failures) > 6 else "")
        ),
        diagnostics={
            "water_years": len(years),
            "timing_shift_days": shift,
            "winter_runoff_drop": drop,
            "centre_of_timing": {name: stats[name][0] for name in names},
            "reports_snow": has_snow,
        },
    )
