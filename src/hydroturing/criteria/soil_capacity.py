"""Subsurface root-zone capacity response: seasonal storm buffering and drydown carryover.

A single-run budget check (`mass/ungauged-basin-closure`) asks whether a model
conserves water and keeps `mrso <= soil_capacity_mm` at one declared capacity.
It cannot tell whether the model actually uses `soil_capacity_mm` (a fixed
80 mm internal bucket passes `state_bounds` and `closure` at both 100 mm and
320 mm), whether it allocates a deeper soil column in the physically right
direction, or whether it stores wet-season rain in the subsurface to sustain
dry-season evapotranspiration rather than shifting wet-day or dry-day fluxes
without additional stored water.

This criterion runs byte-identical multi-year water-year forcing across a
shallow and a deep declared `soil_capacity_mm`, where every water year (spinup
and scored) ends with a rainless warm late-summer drydown (`_regime ==
"drydown"`). Eight conditions must hold together:

  1. `runoff_rise`: cumulative runoff may not rise with a larger soil capacity;
  2. `evap_fall`: cumulative evapotranspiration may not fall;
  3. `paired_residual`: the whole-window differential water ledger across
     evaporation, runoff, declared external exchange and all reported stores
     must close;
  4. `evaporation_response`: cumulative evapotranspiration, net of any
     additional positive external exchange import (`max(0, gwex)`), must
     increase by at least `response_floor * Delta soil_capacity_mm`;
  5. `runoff_response`: cumulative runoff must decrease by at least
     `runoff_floor * Delta soil_capacity_mm` (default `0.25`), confirming that
     the deeper soil actually buffers storm runoff rather than supplying extra
     evaporation through an external import;
  6. `drydown_carryover`: across the rainless drydown blocks (`pr == 0`),
     evapotranspiration net of additional external exchange import must
     increase by at least `dry_evap_floor * Delta soil_capacity_mm` (default
     `0.05`);
  7. `storage_carryover`: the deeper variant must enter the rainless drydowns
     holding at least `onset_storage_floor * Delta soil_capacity_mm` (default
     `0.12`) cumulative additional storage and draw down at least
     `dry_storage_floor * Delta soil_capacity_mm` (default `0.05`) additional
     storage across those drydowns in BOTH soil moisture (`mrso`) and total
     reported storage (taking the minimum of `mrso` and total `states`), ruling
     out dry-day baseflow-to-evaporation flux repartition, parking storm water
     outside the soil in `channel`/`canopy`/`snw`/`gw`, and relabelling
     groundwater or other stores under `mrso` without adding real catchment
     storage;
  8. `drydown_block_closure`: each contiguous rainless drydown block must close
     its own differential water balance against total storage drawdown across
     all reported stores, preventing wet-season and dry-season errors from
     cancelling.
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
    segments,
    storage_at,
)
from hydroturing.criteria.response import pick
from hydroturing.protocol import RunResult
from hydroturing.spec import ProbeSpec


def _capacity(run: RunResult, parameter: str) -> float:
    static = run.case.static
    if parameter not in static:
        raise ValueError(
            f"soil_capacity_response needs '{parameter}' in the case static; "
            "the generator has to declare the capacity it varies"
        )
    try:
        value = float(static[parameter])
    except (TypeError, ValueError):
        raise ValueError(f"case static '{parameter}' must be numeric") from None
    if not np.isfinite(value) or value <= 0.0:
        raise ValueError(f"case static '{parameter}' must be positive and finite")
    return value


def _same_weather(low, high) -> None:
    """Only the declared static capacity may differ between variants."""
    if len(low.forcing) != len(high.forcing):
        raise ValueError(
            "the variants produced forcing records of different lengths "
            f"({len(low.forcing)} against {len(high.forcing)})"
        )
    if set(low.forcing.columns) != set(high.forcing.columns):
        raise ValueError(
            "the variants produced different forcing columns "
            f"({sorted(low.forcing.columns)} against {sorted(high.forcing.columns)})"
        )
    for column in low.forcing.columns:
        a = low.forcing[column].to_numpy()
        b = high.forcing[column].to_numpy()
        if a.dtype.kind in "fc" or b.dtype.kind in "fc":
            if not np.allclose(
                np.asarray(a, dtype=float),
                np.asarray(b, dtype=float),
                rtol=0.0,
                atol=1e-9,
                equal_nan=True,
            ):
                raise ValueError(
                    f"forcing column '{column}' differs between the variants; "
                    "only the declared static parameter may change"
                )
        elif not np.array_equal(a.astype(str), b.astype(str)):
            raise ValueError(
                f"forcing column '{column}' differs between the variants; "
                "only the declared static parameter may change"
            )


def _finite_series(window, column: str) -> np.ndarray:
    values = np.asarray(window.table[column], dtype=float)
    if not np.isfinite(values).all():
        n_bad = int((~np.isfinite(values)).sum())
        raise ValueError(f"column '{column}' has {n_bad} non-finite values")
    return values


@criterion("soil_capacity_response", paired=True)
def soil_capacity_response(
    runs: dict[str, RunResult], probe: ProbeSpec, params: dict
) -> CriterionResult:
    parameter = str(params.get("parameter", "soil_capacity_mm"))
    tolerance = float(params.get("tolerance", 0.05))
    response_floor = float(params.get("response_floor", 0.40))
    runoff_floor = float(params.get("runoff_floor", 0.25))
    dry_evap_floor = float(params.get("dry_evap_floor", 0.05))
    dry_storage_floor = float(params.get("dry_storage_floor", 0.05))
    onset_storage_floor = float(params.get("onset_storage_floor", 0.12))
    floor_mm = float(params.get("floor_mm", 1.0))
    segment_column = str(params.get("segment_column", "_regime"))
    drydown_label = str(params.get("drydown_label", "drydown"))
    dry_tolerance_mm = float(params.get("dry_tolerance_mm", 1e-9))

    low_run = pick(runs, params, "low", "capacity_low")
    high_run = pick(runs, params, "high", "capacity_high")
    low = make_window(low_run, probe)
    high = make_window(high_run, probe)
    _same_weather(low, high)

    cap_low = _capacity(low_run, parameter)
    cap_high = _capacity(high_run, parameter)
    dcap = cap_high - cap_low
    if not np.isfinite(dcap) or dcap <= 0.0:
        raise ValueError(
            f"the high variant's {parameter} ({cap_high:g}) must exceed the "
            f"low variant's ({cap_low:g}); the generator has to make the two "
            "variants actually differ"
        )

    for var in ("evspsbl", "mrro"):
        if var not in low.table.columns or var not in high.table.columns:
            raise ValueError(
                f"soil_capacity_response needs '{var}' in both model results"
            )
    if "pr" not in low.forcing.columns:
        raise ValueError(
            "soil_capacity_response needs forcing column 'pr' to verify "
            "rainless drydown blocks"
        )

    low_states = reported_states(low, probe)
    high_states = reported_states(high, probe)
    if set(low_states) != set(high_states):
        return CriterionResult(
            name="soil_capacity_response",
            status=FAIL,
            value=1.0,
            threshold=0.0,
            message=(
                "variants report different physical water stores "
                f"({list(low_states)} against {list(high_states)})"
            ),
            diagnostics={
                "low_states": list(low_states),
                "high_states": list(high_states),
                "failing_check": "store_mismatch",
            },
        )
    states = low_states
    soil_states: tuple[str, ...] = ("mrso",) if "mrso" in states else ()

    has_gwex_low = "gwex" in low.table.columns
    has_gwex_high = "gwex" in high.table.columns
    if has_gwex_low != has_gwex_high:
        return CriterionResult(
            name="soil_capacity_response",
            status=FAIL,
            value=1.0,
            threshold=0.0,
            message="gwex is reported in only one variant of the paired run",
            diagnostics={"failing_check": "gwex_mismatch"},
        )

    # Read before the `try`, which fails the model: a case without a spinup row
    # is the probe's error, not a violation.
    opening = {"low": low.state0, "high": high.state0} if states else {}
    try:
        evap_low = low.volume(_finite_series(low, "evspsbl"))
        evap_high = high.volume(_finite_series(high, "evspsbl"))
        mrro_low = low.volume(_finite_series(low, "mrro"))
        mrro_high = high.volume(_finite_series(high, "mrro"))
        if has_gwex_low:
            gwex_low = low.volume(_finite_series(low, "gwex"))
            gwex_high = high.volume(_finite_series(high, "gwex"))
        else:
            gwex_low = np.zeros(len(low.table), dtype=float)
            gwex_high = np.zeros(len(high.table), dtype=float)
        for state_name in states:
            _finite_series(low, state_name)
            _finite_series(high, state_name)
            for variant, state0 in opening.items():
                if not np.isfinite(float(state0[state_name])):
                    raise ValueError(f"initial '{state_name}' in {variant} variant is non-finite")
    except ValueError as exc:
        return CriterionResult(
            name="soil_capacity_response",
            status=FAIL,
            value=1.0,
            threshold=0.0,
            message=str(exc),
            diagnostics={"failing_check": "non_finite"},
        )

    blocks = [
        (start, stop)
        for label, start, stop in segments(low, segment_column)
        if label == drydown_label
    ]
    if not blocks:
        raise ValueError(
            f"soil_capacity_response found no '{drydown_label}' blocks in "
            f"forcing column '{segment_column}'"
        )

    rain_depths = low.volume(low.forcing["pr"].to_numpy(dtype=float))
    for idx, (start, stop) in enumerate(blocks):
        fell = float(rain_depths[start:stop].sum())
        if not np.isfinite(fell) or fell > dry_tolerance_mm:
            raise ValueError(
                f"drydown block {idx} [{start}:{stop}] received {fell:.4g} mm "
                "of precipitation; scored drydown blocks must be rainless"
            )

    with np.errstate(over="ignore", invalid="ignore"):
        sum_evap_low = float(evap_low.sum())
        sum_evap_high = float(evap_high.sum())
        sum_mrro_low = float(mrro_low.sum())
        sum_mrro_high = float(mrro_high.sum())
        sum_gwex_low = float(gwex_low.sum())
        sum_gwex_high = float(gwex_high.sum())
        sum_gwex_import_low = float(np.maximum(0.0, gwex_low).sum())
        sum_gwex_import_high = float(np.maximum(0.0, gwex_high).sum())

        d_evspsbl = sum_evap_high - sum_evap_low
        d_mrro = sum_mrro_high - sum_mrro_low
        d_gwex = sum_gwex_high - sum_gwex_low
        d_gwex_import = max(0.0, sum_gwex_import_high - sum_gwex_import_low)
        net_d_evspsbl = d_evspsbl - d_gwex_import

        if states:
            s_hi_end = storage_at(high, states, len(high.table))
            s_hi_0 = storage_at(high, states, 0)
            s_lo_end = storage_at(low, states, len(low.table))
            s_lo_0 = storage_at(low, states, 0)
            d_storage = (s_hi_end - s_hi_0) - (s_lo_end - s_lo_0)
            boundary_storages = [s_hi_end, s_hi_0, s_lo_end, s_lo_0]
        else:
            d_storage = 0.0
            boundary_storages = []

        residual = d_evspsbl + d_mrro - d_gwex + d_storage
        water_moved = max(abs(d_evspsbl), abs(d_mrro))
        residual_allowance = max(tolerance * water_moved, floor_mm)

        d_evspsbl_dry = 0.0
        d_storage_drawdown_dry = 0.0
        total_drawdown = 0.0
        dry_blocks_diag: list[dict[str, float | int | bool]] = []
        worst_dry_share = 0.0
        worst_dry_block: dict[str, float | int | bool] | None = None
        onset_surpluses: list[float] = []
        total_onset_surpluses: list[float] = []
        block_scalars: list[float] = []

        for idx, (start, stop) in enumerate(blocks):
            de_b = float(evap_high[start:stop].sum()) - float(evap_low[start:stop].sum())
            dq_b = float(mrro_high[start:stop].sum()) - float(mrro_low[start:stop].sum())
            dg_b = float(gwex_high[start:stop].sum()) - float(gwex_low[start:stop].sum())
            if states:
                s_hi_start = storage_at(high, states, start)
                s_lo_start = storage_at(low, states, start)
                s_hi_stop = storage_at(high, states, stop)
                s_lo_stop = storage_at(low, states, stop)
                dds_b = (s_hi_stop - s_hi_start) - (s_lo_stop - s_lo_start)
                total_onset_b = s_hi_start - s_lo_start
                total_onset_surpluses.append(total_onset_b)
                block_scalars.extend(
                    [s_hi_start, s_lo_start, s_hi_stop, s_lo_stop, total_onset_b]
                )
            else:
                dds_b = 0.0
                total_onset_b = 0.0
            if soil_states:
                m_hi_start = storage_at(high, soil_states, start)
                m_lo_start = storage_at(low, soil_states, start)
                m_hi_stop = storage_at(high, soil_states, stop)
                m_lo_stop = storage_at(low, soil_states, stop)
                dm_b = (m_hi_stop - m_hi_start) - (m_lo_stop - m_lo_start)
                onset_b = m_hi_start - m_lo_start
                onset_surpluses.append(onset_b)
                block_scalars.extend(
                    [m_hi_start, m_lo_start, m_hi_stop, m_lo_stop, dm_b, onset_b]
                )
            else:
                dm_b = 0.0
                onset_b = 0.0
            r_b = de_b + dq_b - dg_b + dds_b
            moved_b = max(abs(de_b), abs(dq_b), abs(dds_b))
            allow_b = max(tolerance * moved_b, floor_mm)
            share_b = abs(r_b) / allow_b
            d_evspsbl_dry += de_b
            d_storage_drawdown_dry += -dm_b
            total_drawdown += -dds_b
            block_scalars.extend([de_b, dq_b, dg_b, dds_b, r_b, moved_b, allow_b, share_b])
            info: dict[str, float | int | bool] = {
                "block": idx,
                "start": start,
                "stop": stop,
                "onset_storage_surplus_mm": onset_b,
                "total_onset_storage_surplus_mm": total_onset_b,
                "d_mrso_mm": dm_b,
                "d_evspsbl_mm": de_b,
                "d_mrro_mm": dq_b,
                "d_gwex_mm": dg_b,
                "d_storage_mm": dds_b,
                "residual_mm": r_b,
                "allowance_mm": allow_b,
                "residual_share": share_b,
                "passed": bool(np.isfinite(share_b) and share_b <= 1.0),
            }
            dry_blocks_diag.append(info)
            if not np.isfinite(share_b) or share_b >= worst_dry_share:
                worst_dry_share = share_b
                worst_dry_block = info

        net_d_evspsbl_dry = d_evspsbl_dry - d_gwex_import
        onset_surplus_sum = float(np.sum(onset_surpluses)) if onset_surpluses else 0.0
        mean_onset_surplus = float(np.mean(onset_surpluses)) if onset_surpluses else 0.0
        total_onset_sum = (
            float(np.sum(total_onset_surpluses)) if total_onset_surpluses else 0.0
        )
        mean_total_onset_surplus = (
            float(np.mean(total_onset_surpluses)) if total_onset_surpluses else 0.0
        )
        runoff_rise = max(0.0, d_mrro) / dcap
        evap_fall = max(0.0, -d_evspsbl) / dcap
        residual_share = abs(residual) / residual_allowance
        raw_evap_response = d_evspsbl / dcap
        raw_dry_evap_response = d_evspsbl_dry / dcap
        evap_response = net_d_evspsbl / dcap
        dry_evap_response = net_d_evspsbl_dry / dcap
        runoff_response = -d_mrro / dcap
        mrso_dry_storage_response = d_storage_drawdown_dry / dcap
        mrso_onset_storage_response = onset_surplus_sum / dcap
        total_dry_storage_response = total_drawdown / dcap
        total_onset_storage_response = total_onset_sum / dcap
        dry_storage_response = min(d_storage_drawdown_dry, total_drawdown) / dcap
        onset_storage_response = min(onset_surplus_sum, total_onset_sum) / dcap

    aggregate_scalars = [
        sum_evap_low,
        sum_evap_high,
        sum_mrro_low,
        sum_mrro_high,
        sum_gwex_low,
        sum_gwex_high,
        sum_gwex_import_low,
        sum_gwex_import_high,
        d_evspsbl,
        d_mrro,
        d_gwex,
        d_gwex_import,
        net_d_evspsbl,
        net_d_evspsbl_dry,
        d_storage,
        residual,
        water_moved,
        residual_allowance,
        d_evspsbl_dry,
        d_storage_drawdown_dry,
        total_drawdown,
        onset_surplus_sum,
        mean_onset_surplus,
        total_onset_sum,
        mean_total_onset_surplus,
        runoff_rise,
        evap_fall,
        residual_share,
        worst_dry_share,
        raw_evap_response,
        raw_dry_evap_response,
        evap_response,
        dry_evap_response,
        runoff_response,
        mrso_dry_storage_response,
        mrso_onset_storage_response,
        total_dry_storage_response,
        total_onset_storage_response,
        dry_storage_response,
        onset_storage_response,
        *boundary_storages,
        *block_scalars,
    ]
    if not np.isfinite(np.asarray(aggregate_scalars, dtype=float)).all():
        return CriterionResult(
            name="soil_capacity_response",
            status=FAIL,
            value=1.0,
            threshold=0.0,
            message=(
                f"soil capacity {cap_low:g} -> {cap_high:g} mm: "
                "non-finite aggregate encountered while scoring paired response"
            ),
            diagnostics={"failing_check": "non_finite_aggregate"},
        )

    ranked: list[tuple[str, float, str]] = []
    if runoff_rise > tolerance:
        ranked.append((
            "runoff_rise",
            runoff_rise / tolerance - 1.0,
            f"runoff rose with the deeper soil column ({d_mrro:+.2f} mm, "
            f"{runoff_rise:.1%} of capacity change, limit {tolerance:.1%})",
        ))
    if evap_fall > tolerance:
        ranked.append((
            "evap_fall",
            evap_fall / tolerance - 1.0,
            f"evapotranspiration fell with the deeper soil column "
            f"({d_evspsbl:+.2f} mm, {evap_fall:.1%} of capacity change, "
            f"limit {tolerance:.1%})",
        ))
    if residual_share > 1.0:
        ranked.append((
            "paired_residual",
            residual_share - 1.0,
            f"the paired water budget does not account for the difference "
            f"({residual:+.2f} mm against {residual_allowance:.2f} mm allowed, "
            f"{residual_share:.2f} of allowance)",
        ))
    if worst_dry_share > 1.0 and worst_dry_block is not None:
        ranked.append((
            "drydown_block_closure",
            worst_dry_share - 1.0,
            f"drydown block {worst_dry_block['block']} "
            f"[{worst_dry_block['start']}:{worst_dry_block['stop']}] fails "
            f"paired drawdown balance ({worst_dry_block['residual_mm']:+.2f} mm "
            f"against {worst_dry_block['allowance_mm']:.2f} mm allowed)",
        ))
    if evap_response < response_floor:
        evap_shortfall = (
            1.0 - evap_response / response_floor if response_floor > 0.0 else 0.0
        )
        evap_detail = (
            f"{net_d_evspsbl:+.2f} mm after netting {d_gwex_import:+.2f} mm "
            f"external gwex import from {d_evspsbl:+.2f} mm"
            if d_gwex_import > 0.0
            else f"{d_evspsbl:+.2f} mm"
        )
        ranked.append((
            "evaporation_response",
            evap_shortfall,
            f"cumulative evaporation response is too small or absent "
            f"({evap_detail}, {evap_response:.1%} of capacity change, "
            f"floor {response_floor:.0%})",
        ))
    if runoff_response < runoff_floor:
        runoff_shortfall = (
            1.0 - runoff_response / runoff_floor if runoff_floor > 0.0 else 0.0
        )
        ranked.append((
            "runoff_response",
            runoff_shortfall,
            f"cumulative runoff reduction is too small or absent "
            f"({d_mrro:+.2f} mm, {runoff_response:.1%} drop of capacity change, "
            f"floor {runoff_floor:.0%})",
        ))
    if dry_evap_response < dry_evap_floor:
        dry_shortfall = (
            1.0 - dry_evap_response / dry_evap_floor if dry_evap_floor > 0.0 else 0.0
        )
        dry_detail = (
            f"{net_d_evspsbl_dry:+.2f} mm after netting {d_gwex_import:+.2f} mm "
            f"external gwex import from {d_evspsbl_dry:+.2f} mm"
            if d_gwex_import > 0.0
            else f"{d_evspsbl_dry:+.2f} mm"
        )
        ranked.append((
            "drydown_carryover",
            dry_shortfall,
            f"rainless drydown carryover evaporation is too small or absent "
            f"({dry_detail} across {len(blocks)} drydowns, "
            f"{dry_evap_response:.1%} of capacity change, floor {dry_evap_floor:.0%})",
        ))
    if (
        not soil_states
        or dry_storage_response < dry_storage_floor
        or onset_storage_response < onset_storage_floor
    ):
        drawdown_shortfall = (
            1.0 - dry_storage_response / dry_storage_floor
            if dry_storage_floor > 0.0
            else 0.0
        )
        onset_shortfall = (
            1.0 - onset_storage_response / onset_storage_floor
            if onset_storage_floor > 0.0
            else 0.0
        )
        severity = max(1.0 if not soil_states else 0.0, drawdown_shortfall, onset_shortfall)
        ranked.append((
            "storage_carryover",
            severity,
            f"subsurface storage carryover into and across drydowns is too small "
            f"or absent (onset surplus mrso {onset_surplus_sum:+.2f} mm / total "
            f"{total_onset_sum:+.2f} mm, min {onset_storage_response:.1%} against "
            f"{onset_storage_floor:.0%} floor; drydown drawdown mrso "
            f"{d_storage_drawdown_dry:+.2f} mm / total {total_drawdown:+.2f} mm, "
            f"min {dry_storage_response:.1%} against {dry_storage_floor:.0%} floor)",
        ))

    ok = not ranked
    worst_check_share = max(residual_share, worst_dry_share)
    if ok:
        value, threshold = worst_check_share, 1.0
        failing_check = None
    else:
        failing_check, value, _ = max(ranked, key=lambda item: item[1])
        threshold = 0.0

    message = (
        f"soil capacity {cap_low:g} -> {cap_high:g} mm: "
        f"ET {d_evspsbl:+.2f} mm (drydowns {d_evspsbl_dry:+.2f} mm), "
        f"runoff {d_mrro:+.2f} mm, storage {d_storage:+.2f} mm, "
        f"paired residual {residual:+.2f} mm ({residual_allowance:.2f} mm allowed)"
        if ok
        else f"soil capacity {cap_low:g} -> {cap_high:g} mm: "
        + "; ".join(msg for _, _, msg in ranked)
    )

    return CriterionResult(
        name="soil_capacity_response",
        status=PASS if ok else FAIL,
        value=float(value),
        threshold=threshold,
        message=message,
        diagnostics={
            "cap_low_mm": cap_low,
            "cap_high_mm": cap_high,
            "delta_cap_mm": dcap,
            "d_evspsbl_mm": d_evspsbl,
            "d_evspsbl_drydown_mm": d_evspsbl_dry,
            "d_storage_drawdown_drydown_mm": d_storage_drawdown_dry,
            "d_total_storage_drawdown_drydown_mm": total_drawdown,
            "drydown_onset_storage_surplus_sum_mm": onset_surplus_sum,
            "drydown_total_onset_storage_surplus_sum_mm": total_onset_sum,
            "d_mrro_mm": d_mrro,
            "d_gwex_mm": d_gwex,
            "d_gwex_import_mm": d_gwex_import,
            "d_storage_mm": d_storage,
            "mean_drydown_onset_storage_surplus_mm": mean_onset_surplus,
            "mean_drydown_total_onset_storage_surplus_mm": mean_total_onset_surplus,
            "water_moved_mm": water_moved,
            "residual_mm": residual,
            "residual_allowance_mm": residual_allowance,
            "runoff_rise_share": runoff_rise,
            "evap_fall_share": evap_fall,
            "residual_share": residual_share,
            "worst_drydown_residual_share": worst_dry_share,
            "raw_evap_response_share": raw_evap_response,
            "raw_drydown_evap_response_share": raw_dry_evap_response,
            "evap_response_share": evap_response,
            "runoff_response_share": runoff_response,
            "drydown_evap_response_share": dry_evap_response,
            "mrso_drydown_storage_drawdown_share": mrso_dry_storage_response,
            "mrso_drydown_onset_storage_share": mrso_onset_storage_response,
            "total_drydown_storage_drawdown_share": total_dry_storage_response,
            "total_drydown_onset_storage_share": total_onset_storage_response,
            "drydown_storage_drawdown_share": dry_storage_response,
            "drydown_onset_storage_share": onset_storage_response,
            "drydown_blocks": dry_blocks_diag,
            "tolerance": tolerance,
            "response_floor": response_floor,
            "runoff_floor": runoff_floor,
            "dry_evap_floor": dry_evap_floor,
            "dry_storage_floor": dry_storage_floor,
            "onset_storage_floor": onset_storage_floor,
            "floor_mm": floor_mm,
            "failing_check": failing_check,
        },
    )
