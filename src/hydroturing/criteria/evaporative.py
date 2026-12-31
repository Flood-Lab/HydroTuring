"""Evaporative demand response: higher potential evaporation must move water.

A paired forcing counterfactual. The two runs carry identical weather except
for `pet`: the high-demand run multiplies the low-demand potential evaporation
by a fixed factor. Raising the atmospheric demand must not lower actual
evaporation or raise runoff, the paired water budget must account for the
difference, and the evaporation response must exist.

`delta X` is `X(demand_high) - X(demand_low)` over the scored window, with
fluxes integrated to depths in mm. The residual is

    R = delta evspsbl + delta mrro - delta gwex + delta(stores)

using every store the model reports. `gwex` is positive into the catchment,
so it is subtracted. The residual allowance is five percent of the water the
demand change actually moved, with a 1 mm floor, not five percent of the
prescribed potential evaporation; it is narrower than the direction rule's
5 percent of Delta pet. The direction checks are
normalised by the prescribed change in `pet`, which is fixed by the generator
and never chosen by the model.
"""

from __future__ import annotations

from typing import Iterable, Mapping

import numpy as np
import pandas as pd

from hydroturing.criteria.base import (
    FAIL,
    PASS,
    CriterionResult,
    Window,
    criterion,
    make_window,
    reported_states,
)
from hydroturing.criteria.response import pick
from hydroturing.protocol import RunResult
from hydroturing.spec import ProbeSpec


def _non_finite_terms(
    window: Window, series: Iterable[str], initial: Iterable[str] = ()
) -> list[str]:
    """Return columns read by the criterion that contain NaN, blank, or inf."""
    found: dict[str, str] = {}
    for var in dict.fromkeys(series):
        if var not in window.table.columns:
            continue
        values = pd.to_numeric(window.table[var], errors="coerce").to_numpy(dtype=float)
        bad = np.flatnonzero(~np.isfinite(values))
        if len(bad):
            first = int(bad[0])
            when = (
                window.forcing["time"].iloc[first]
                if "time" in window.forcing.columns
                else f"step {first}"
            )
            found[var] = f"'{var}' ({len(bad)}, the first on {when})"
    for var in dict.fromkeys(initial):
        if var in found or var not in window.state0.index:
            continue
        value = pd.to_numeric(pd.Series([window.state0[var]]), errors="coerce").iloc[0]
        if not np.isfinite(value):
            found[var] = f"'{var}' (at the end of the spinup)"
    return list(found.values())


def _refuse_non_finite(
    name: str,
    windows: Mapping[str, Window],
    series: Iterable[str],
    initial: Iterable[str] = (),
) -> CriterionResult | None:
    """Fail when any column read by the criterion has a blank, NaN, or infinity."""
    series_t, initial_t = tuple(series), tuple(initial)
    found = [
        f"{term} in variant '{label}'" if label else term
        for label, window in windows.items()
        for term in _non_finite_terms(window, series_t, initial_t)
    ]
    if not found:
        return None
    return CriterionResult(
        name=name,
        status=FAIL,
        message=f"the model reports non-finite values in {', '.join(found)}",
        diagnostics={"non_finite_terms": found},
    )


def _same_weather_except_pet(low, high) -> None:
    """Only the prescribed pet may differ between the paired runs."""
    if len(low.forcing) != len(high.forcing):
        raise ValueError(
            "the variants produced forcing records of different lengths "
            f"({len(low.forcing)} against {len(high.forcing)})"
        )
    for column in low.forcing.columns:
        if column not in high.forcing.columns:
            raise ValueError(f"forcing column '{column}' is missing from the high variant")
        if column == "pet":
            continue
        a = low.forcing[column].to_numpy()
        b = high.forcing[column].to_numpy()
        if a.dtype.kind in "fc" or b.dtype.kind in "fc":
            if not np.allclose(
                np.asarray(a, dtype=float), np.asarray(b, dtype=float),
                rtol=0, atol=1e-9, equal_nan=True,
            ):
                raise ValueError(
                    f"forcing column '{column}' differs between the variants; "
                    "only the prescribed potential evaporation may change"
                )
        elif not np.array_equal(a.astype(str), b.astype(str)):
            raise ValueError(
                f"forcing column '{column}' differs between the variants; "
                "only the prescribed potential evaporation may change"
            )
    for column in high.forcing.columns:
        if column not in low.forcing.columns:
            raise ValueError(f"forcing column '{column}' is missing from the low variant")


@criterion("evaporative_demand_response", paired=True)
def evaporative_demand_response(
    runs: dict[str, RunResult], probe: ProbeSpec, params: dict
) -> CriterionResult:
    tolerance = float(params.get("tolerance", 0.05))
    response_floor = float(params.get("response_floor", 0.015))
    floor_mm = float(params.get("floor_mm", 1.0))
    runoff_gain_limit = float(params.get("runoff_gain_ratio", 0.5))
    if (not np.isfinite([tolerance, response_floor, floor_mm, runoff_gain_limit]).all()
            or tolerance < 0 or floor_mm < 0 or runoff_gain_limit < 0):
        raise ValueError("evaporative_demand_response parameters must be finite and non-negative")

    low_run = pick(runs, params, "low", "demand_low")
    high_run = pick(runs, params, "high", "demand_high")
    low = make_window(low_run, probe)
    high = make_window(high_run, probe)
    _same_weather_except_pet(low, high)

    if "pet" not in low.forcing.columns or "pet" not in high.forcing.columns:
        raise ValueError("evaporative_demand_response needs 'pet' in the forcing")
    pet_low = low.forcing["pet"].to_numpy(dtype=float)
    pet_high = high.forcing["pet"].to_numpy(dtype=float)
    if not (np.isfinite(pet_low).all() and np.isfinite(pet_high).all()):
        raise ValueError("the prescribed potential evaporation must be finite")
    dpet = float(
        high.volume(high.forcing["pet"]).sum()
        - low.volume(low.forcing["pet"]).sum()
    )
    if not np.isfinite(dpet) or dpet <= 0.0:
        raise ValueError(
            f"the high variant's potential evaporation must exceed the low variant's "
            f"(delta pet={dpet:g} mm); the generator has to make the two variants differ"
        )

    for var in ("evspsbl", "mrro"):
        if var not in low.table.columns or var not in high.table.columns:
            raise ValueError(f"evaporative_demand_response needs '{var}' in the model result")

    low_states = reported_states(low, probe)
    high_states = reported_states(high, probe)
    if set(low_states) != set(high_states):
        return CriterionResult(
            name="evaporative_demand_response",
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

    has_gwex_low = "gwex" in low.table.columns
    has_gwex_high = "gwex" in high.table.columns
    if has_gwex_low != has_gwex_high:
        return CriterionResult(
            name="evaporative_demand_response",
            status=FAIL,
            value=1.0,
            threshold=0.0,
            message="gwex is reported in only one variant of the paired run",
            diagnostics={"failing_check": "gwex_mismatch"},
        )

    refused = _refuse_non_finite(
        "evaporative_demand_response",
        {
            str(params.get("low", "demand_low")): low,
            str(params.get("high", "demand_high")): high,
        },
        ["evspsbl", "mrro", "gwex", *states],
        initial=states,
    )
    if refused:
        return refused

    d_evspsbl = float(
        high.volume(high.table["evspsbl"]).sum()
        - low.volume(low.table["evspsbl"]).sum()
    )
    d_mrro = float(
        high.volume(high.table["mrro"]).sum()
        - low.volume(low.table["mrro"]).sum()
    )
    d_gwex = 0.0
    d_gwex_import = 0.0
    if has_gwex_low:
        gwex_low = low.volume(low.table["gwex"])
        gwex_high = high.volume(high.table["gwex"])
        d_gwex = float(gwex_high.sum() - gwex_low.sum())
        d_gwex_import = max(
            0.0,
            float(np.maximum(0.0, gwex_high).sum())
            - float(np.maximum(0.0, gwex_low).sum()),
        )
    net_d_evspsbl = d_evspsbl - d_gwex_import

    if states:
        d_storage = float(
            high.storage(states)[-1] - high.storage_initial(states)
        ) - float(
            low.storage(states)[-1] - low.storage_initial(states)
        )
    else:
        d_storage = 0.0

    residual = d_evspsbl + d_mrro - d_gwex + d_storage
    if not np.isfinite([d_evspsbl, d_mrro, d_gwex, d_gwex_import, d_storage, residual]).all():
        return CriterionResult(
            name="evaporative_demand_response",
            status=FAIL,
            message="the paired budget terms overflowed to a non-finite value",
            diagnostics={"non_finite_terms": ["paired budget overflow"]},
        )
    water_moved = max(abs(net_d_evspsbl), abs(d_mrro))
    residual_allowance = max(tolerance * water_moved, floor_mm)

    evap_fall = max(0.0, -d_evspsbl) / dpet
    runoff_rise = max(0.0, d_mrro) / dpet
    residual_share = abs(residual) / residual_allowance
    evap_response = net_d_evspsbl / dpet
    evap_gain = max(0.0, net_d_evspsbl)
    runoff_to_gain = (max(0.0, d_mrro) / evap_gain) if evap_gain > 0.0 else 0.0

    ranked: list[tuple[str, float, str]] = []
    if evap_fall > tolerance:
        ranked.append((
            "evap_fall", evap_fall / tolerance - 1,
            f"evaporation fell with the higher demand ({d_evspsbl:+.2f} mm, "
            f"{evap_fall:.1%} of the prescribed pet increase, limit {tolerance:.1%})",
        ))
    if runoff_rise > tolerance:
        ranked.append((
            "runoff_rise", runoff_rise / tolerance - 1,
            f"runoff rose with the higher demand ({d_mrro:+.2f} mm, "
            f"{runoff_rise:.1%} of the prescribed pet increase, limit {tolerance:.1%})",
        ))
    if evap_gain > 0.0 and runoff_to_gain > runoff_gain_limit:
        ranked.append((
            "runoff_gain_ratio", (runoff_to_gain / runoff_gain_limit - 1) if np.isfinite(runoff_to_gain) else 1e9,
            f"runoff rose too much relative to the net evaporation gain ({d_mrro:+.2f} mm against "
            f"{net_d_evspsbl:+.2f} mm net evaporation, limit {runoff_gain_limit:.2f} times the gain)",
        ))
    if residual_share > 1.0:
        ranked.append((
            "residual", residual_share - 1,
            f"the paired budget does not account for the demand response "
            f"({residual:+.2f} mm against a {residual_allowance:.2f} mm allowance, "
            f"{residual_share:.1%} of it)",
        ))
    if evap_response < response_floor:
        import_note = (
            f", after subtracting {d_gwex_import:.2f} mm of extra imported gwex"
            if d_gwex_import > 0.0
            else ""
        )
        ranked.append((
            "evaporation_response", 1 - max(0.0, evap_response) / response_floor,
            f"the evaporation response is too small or absent ({net_d_evspsbl:+.2f} mm"
            f"{import_note}, {evap_response:.1%} of the prescribed pet increase, "
            f"floor {response_floor:.1%})",
        ))

    ok = not ranked
    if ok:
        value, threshold = residual_share, 1.0
        failing_check = None
    else:
        failing_check, value, _ = max(ranked, key=lambda item: item[1])
        threshold = 0.0
    message = (
        f"pet increase {dpet:.2f} mm: evaporation {d_evspsbl:+.2f} mm, "
        f"runoff {d_mrro:+.2f} mm, storage {d_storage:+.2f} mm, "
        f"residual {residual:.2f} mm against a {residual_allowance:.2f} mm allowance"
        if ok
        else f"pet increase {dpet:.2f} mm: " + "; ".join(
            message for _, _, message in ranked
        )
    )
    return CriterionResult(
        name="evaporative_demand_response",
        status=PASS if ok else FAIL,
        value=value,
        threshold=threshold,
        message=message,
        diagnostics={
            "dpet_mm": dpet,
            "d_evspsbl_mm": d_evspsbl,
            "net_d_evspsbl_mm": net_d_evspsbl,
            "d_mrro_mm": d_mrro,
            "d_gwex_mm": d_gwex,
            "d_gwex_import_mm": d_gwex_import,
            "d_storage_mm": d_storage,
            "water_moved_mm": water_moved,
            "residual_mm": residual,
            "residual_allowance_mm": residual_allowance,
            "evap_fall_share": evap_fall,
            "runoff_rise_share": runoff_rise,
            "residual_share": residual_share,
            "evap_response_share": evap_response,
            "net_d_evspsbl_mm": net_d_evspsbl,
            "runoff_to_evap_gain": runoff_to_gain,
            "runoff_gain_limit": runoff_gain_limit,
            "tolerance": tolerance,
            "response_floor": response_floor,
            "floor_mm": floor_mm,
            "failing_check": failing_check,
        },
    )
