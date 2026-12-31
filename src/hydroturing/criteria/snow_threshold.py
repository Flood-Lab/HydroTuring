"""Snow threshold response: raising the rain-snow threshold must hold more winter water as snow.

Paired static-parameter counterfactual on byte-identical weather, varying only
`static.snow_threshold_degC` between a lower (`threshold_low`) and higher
(`threshold_high`) partition temperature. Precipitation falling inside the
mixed-phase band `(t_low, t_high)` switches from rain to snow when the
threshold rises, so any model that declares it consumes `snow_threshold_degC`
must satisfy:

  * paired whole-record water budget closure across all reported stores;
  * winter (Nov-Mar) runoff drops by at least `min_winter_drop`;
  * mean annual peak snowpack (`snw`) rises by at least
    `min_peak_snw_share` of the mean annual mixed-band winter precipitation;
  * mean water-year runoff centre of timing shifts later by at least
    `min_timing_shift_days`;
  * spring/melt-season (Apr-Jul) runoff rises by at least
    `min_spring_release_share` of the withheld winter runoff;
  * external groundwater exchange (`gwex`) does not absorb the shift.
"""

from __future__ import annotations

import numpy as np

from hydroturing.criteria.base import (
    FAIL,
    PASS,
    CriterionResult,
    criterion,
    make_window,
    reported_states,
)
from hydroturing.criteria.interception import _capacity, _same_weather
from hydroturing.criteria.response import pick
from hydroturing.criteria.snow_response import (
    WINTER,
    _centre_of_timing,
    _water_years,
)
from hydroturing.protocol import RunResult
from hydroturing.spec import ProbeSpec

# Days into the water year (Oct 1 = 0): April 1 (day 182) through July 31 (day 303), end exclusive.
SPRING_MELT = (182, 304)


def _mean_annual_mixed_band_precip(
    forcing, years: list[slice], t_low: float, t_high: float
) -> float:
    """Mean annual winter precipitation falling strictly in (t_low, t_high)."""
    pr = np.asarray(forcing["pr"], dtype=float)
    tas = np.asarray(forcing["tas"], dtype=float)
    totals = []
    for yr in years:
        pr_w = pr[yr][WINTER[0]:WINTER[1]]
        tas_w = tas[yr][WINTER[0]:WINTER[1]]
        in_band = (tas_w > t_low) & (tas_w < t_high)
        totals.append(float(pr_w[in_band].sum()))
    return float(np.mean(totals)) if totals else 0.0


@criterion("snow_threshold_response", paired=True)
def snow_threshold_response(
    runs: dict[str, RunResult], probe: ProbeSpec, params: dict
) -> CriterionResult:
    parameter = str(params.get("parameter", "snow_threshold_degC"))
    tolerance = float(params.get("tolerance", 0.05))
    floor_mm = float(params.get("floor_mm", 1.0))
    min_winter_drop = float(params.get("min_winter_drop", 0.05))
    min_peak_snw_share = float(params.get("min_peak_snw_share", 0.20))
    min_timing_shift_days = float(params.get("min_timing_shift_days", 5.0))
    min_spring_release_share = float(params.get("min_spring_release_share", 0.30))

    low_run = pick(runs, params, "low", "threshold_low")
    high_run = pick(runs, params, "high", "threshold_high")
    low = make_window(low_run, probe)
    high = make_window(high_run, probe)
    _same_weather(low, high)

    if low_run.case.spinup_steps != high_run.case.spinup_steps:
        raise ValueError("both variants must use the same spinup")
    lo, hi = low_run.case.static, high_run.case.static
    for key in sorted((lo.keys() | hi.keys()) - {parameter}):
        if key not in lo or key not in hi or lo[key] != hi[key]:
            raise ValueError(f"static '{key}' differs; only '{parameter}' may change")

    if low.dt_days != 1.0 or high.dt_days != 1.0:
        raise ValueError(
            "snow_threshold_response reads water years by row and needs a daily step"
        )

    t_low = _capacity(low_run, parameter)
    t_high = _capacity(high_run, parameter)
    if t_high <= t_low:
        raise ValueError(
            f"the high variant's {parameter} ({t_high:g}) must exceed the "
            f"low variant's ({t_low:g})"
        )

    # Comparing different sets of terms can make a missing store look like closure.
    states = reported_states(low, probe)
    if (set(states) != set(reported_states(high, probe))
            or ("gwex" in low.table) != ("gwex" in high.table)):
        return CriterionResult(
            name="snow_threshold_response", status=FAIL, value=None, threshold=0.0,
            message="the variants report different stores or groundwater exchange",
            diagnostics={"failing_check": "unpaired_budget_terms"},
        )

    fluxes = ("evspsbl", "mrro") + (("gwex",) if "gwex" in low.table else ())
    for name, win in (("threshold_low", low), ("threshold_high", high)):
        for col in (*fluxes, *states):
            if col not in win.table:
                raise ValueError(f"snow_threshold_response needs '{col}' in the model result")
            if (not np.isfinite(win.table[col].to_numpy(dtype=float)).all()
                    or (col in states and not np.isfinite(win.state0[col]))):
                return CriterionResult(
                    name="snow_threshold_response", status=FAIL, value=None, threshold=0.0,
                    message=f"{name}: '{col}' contains non-finite values",
                    diagnostics={"failing_check": "non_finite", "variant": name, "column": col},
                )

    years = _water_years(low_run, len(low.table))
    if not years:
        raise ValueError("the scored window holds no complete water year")

    q_low = np.asarray(low.table["mrro"], dtype=float)
    q_high = np.asarray(high.table["mrro"], dtype=float)
    snw_low = np.asarray(low.table["snw"], dtype=float)
    snw_high = np.asarray(high.table["snw"], dtype=float)

    ct_low = [_centre_of_timing(q_low[yr]) for yr in years]
    ct_high = [_centre_of_timing(q_high[yr]) for yr in years]
    if not (np.all(np.isfinite(ct_low)) and np.all(np.isfinite(ct_high))):
        return CriterionResult(
            name="snow_threshold_response",
            status=FAIL,
            value=None,
            threshold=0.0,
            message="at least one water year has zero runoff, so runoff timing is undefined",
            diagnostics={"failing_check": "undefined_timing"},
        )

    timing_shift = float(np.mean(ct_high) - np.mean(ct_low))

    winter_low = sum(float(q_low[yr][WINTER[0]:WINTER[1]].sum()) for yr in years)
    winter_high = sum(float(q_high[yr][WINTER[0]:WINTER[1]].sum()) for yr in years)
    winter_drop_mm = winter_low - winter_high
    if winter_low <= 0:
        return CriterionResult(
            name="snow_threshold_response", status=FAIL, value=None, threshold=0.0,
            message="low-threshold winter runoff must be positive to measure a drop",
            diagnostics={"failing_check": "undefined_winter_drop", "winter_runoff_low_mm": winter_low},
        )
    winter_drop_share = winter_drop_mm / winter_low

    spring_low = sum(float(q_low[yr][SPRING_MELT[0]:SPRING_MELT[1]].sum()) for yr in years)
    spring_high = sum(float(q_high[yr][SPRING_MELT[0]:SPRING_MELT[1]].sum()) for yr in years)
    spring_gain_mm = spring_high - spring_low

    peak_snw_low = float(np.mean([float(snw_low[yr].max()) for yr in years]))
    peak_snw_high = float(np.mean([float(snw_high[yr].max()) for yr in years]))
    peak_snw_gain_mm = peak_snw_high - peak_snw_low

    mean_p_band = _mean_annual_mixed_band_precip(low.forcing, years, t_low, t_high)
    if mean_p_band <= 0.0:
        raise ValueError(
            "the generated winter forcing has no precipitation inside (t_low, t_high)"
        )
    peak_snw_share = peak_snw_gain_mm / mean_p_band

    # Whole-record paired water budget across all reported stores.
    d_evspsbl = float(
        high.volume(high.table["evspsbl"]).sum()
        - low.volume(low.table["evspsbl"]).sum()
    )
    d_mrro = float(
        high.volume(high.table["mrro"]).sum()
        - low.volume(low.table["mrro"]).sum()
    )
    d_gwex = 0.0
    if "gwex" in low.table.columns and "gwex" in high.table.columns:
        d_gwex = float(
            high.volume(high.table["gwex"]).sum()
            - low.volume(low.table["gwex"]).sum()
        )

    d_storage = float(
        (high.storage(states)[-1] - high.storage_initial(states))
        - (low.storage(states)[-1] - low.storage_initial(states))
    )

    residual = d_evspsbl + d_mrro - d_gwex + d_storage
    water_moved = max(
        abs(winter_drop_mm),
        abs(spring_gain_mm),
        abs(peak_snw_gain_mm) * len(years),
        abs(d_mrro),
        abs(d_evspsbl),
    )
    budget_allowance = max(tolerance * water_moved, floor_mm)
    residual_share = abs(residual) / budget_allowance
    gwex_share = abs(d_gwex) / budget_allowance

    # Spring melt release check: withheld winter water must return in spring runoff.
    spring_ref = max(winter_drop_mm, floor_mm)
    spring_release_share = spring_gain_mm / spring_ref

    ranked: list[tuple[str, float, str]] = []
    if residual_share > 1.0:
        ranked.append((
            "paired_budget",
            residual_share - 1.0,
            f"paired water budget residual {residual:+.2f} mm exceeds allowance "
            f"{budget_allowance:.2f} mm ({residual_share:.1%})",
        ))
    if gwex_share > 1.0:
        ranked.append((
            "gwex_escape",
            gwex_share - 1.0,
            f"external exchange shifted by {d_gwex:+.2f} mm against allowance "
            f"{budget_allowance:.2f} mm ({gwex_share:.1%})",
        ))
    if not (winter_drop_share >= min_winter_drop):
        shortfall = (min_winter_drop - winter_drop_share) / min_winter_drop
        ranked.append((
            "winter_runoff_drop",
            shortfall,
            f"winter runoff fell by {winter_drop_share:.1%} ({winter_drop_mm:+.1f} mm); "
            f"expected at least {min_winter_drop:.0%}",
        ))
    if peak_snw_share < min_peak_snw_share:
        ranked.append((
            "peak_snw_gain",
            (min_peak_snw_share - peak_snw_share) / min_peak_snw_share,
            f"mean annual peak snw changed by {peak_snw_gain_mm:+.1f} mm "
            f"({peak_snw_share:.1%} of mixed-band winter precip {mean_p_band:.1f} mm/yr; "
            f"floor {min_peak_snw_share:.0%})",
        ))
    if timing_shift < min_timing_shift_days:
        ranked.append((
            "timing_shift",
            (min_timing_shift_days - timing_shift) / min_timing_shift_days,
            f"runoff centre of timing shifted {timing_shift:+.1f} days; "
            f"expected at least +{min_timing_shift_days:g} days",
        ))
    if spring_release_share < min_spring_release_share:
        ranked.append((
            "spring_release",
            (min_spring_release_share - spring_release_share) / min_spring_release_share,
            f"spring runoff changed by {spring_gain_mm:+.1f} mm "
            f"({spring_release_share:.1%} of winter runoff drop {winter_drop_mm:.1f} mm; "
            f"floor {min_spring_release_share:.0%})",
        ))

    ok = not ranked
    if ok:
        failing_check = None
        value, threshold = residual_share, 1.0
        message = (
            f"threshold {t_low:+.1f} -> {t_high:+.1f} degC: winter runoff {winter_drop_share:+.1%} drop "
            f"({winter_drop_mm:+.1f} mm), peak snw {peak_snw_gain_mm:+.1f} mm/yr, "
            f"timing {timing_shift:+.1f} d, spring runoff {spring_gain_mm:+.1f} mm, "
            f"paired residual {residual:+.2f} mm"
        )
    else:
        failing_check, value, _ = max(ranked, key=lambda item: item[1])
        threshold = 0.0
        message = f"threshold {t_low:+.1f} -> {t_high:+.1f} degC: " + "; ".join(
            msg for _, _, msg in ranked
        )

    return CriterionResult(
        name="snow_threshold_response",
        status=PASS if ok else FAIL,
        value=value,
        threshold=threshold,
        message=message,
        diagnostics={
            "t_low_degC": t_low,
            "t_high_degC": t_high,
            "water_years": len(years),
            "mean_annual_mixed_band_pr_mm": mean_p_band,
            "winter_runoff_low_mm": winter_low,
            "winter_runoff_high_mm": winter_high,
            "winter_drop_mm": winter_drop_mm,
            "winter_drop_share": winter_drop_share,
            "spring_runoff_low_mm": spring_low,
            "spring_runoff_high_mm": spring_high,
            "spring_gain_mm": spring_gain_mm,
            "spring_release_share": spring_release_share,
            "peak_snw_low_mm": peak_snw_low,
            "peak_snw_high_mm": peak_snw_high,
            "peak_snw_gain_mm": peak_snw_gain_mm,
            "peak_snw_share": peak_snw_share,
            "timing_shift_days": timing_shift,
            "d_evspsbl_mm": d_evspsbl,
            "d_mrro_mm": d_mrro,
            "d_gwex_mm": d_gwex,
            "d_storage_mm": d_storage,
            "water_moved_mm": water_moved,
            "residual_mm": residual,
            "budget_allowance_mm": budget_allowance,
            "residual_share": residual_share,
            "gwex_share": gwex_share,
            "failing_check": failing_check,
        },
    )
