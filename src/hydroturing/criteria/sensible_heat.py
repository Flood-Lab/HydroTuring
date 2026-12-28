"""Check bulk sensible-heat exchange consistency across native surface diagnostics.

For a warm, dry bare-soil surface driven by hourly weather, the reported
interval-mean sensible heat flux ``hfss`` must agree with the reported
mean native bulk conductance ``sensible_heat_conductance`` and the
conductance-weighted aerodynamic surface temperature ``ts_sensible`` against
the forcing air temperature ``tas`` (in degrees Celsius):

    expected = sensible_heat_conductance * (ts_sensible - (tas + 273.15))
    |hfss - expected| <= max(rel_tol * |expected|, abs_floor)

Every scored hour must satisfy the residual bound (no cancellation across
steps), and every diurnal cycle must include at least one scored hour with
``|expected| > min_excitation`` (default 40 W m-2) so a zero-exchange or
constant air-temperature surface fails as uninformative.
"""

from __future__ import annotations

import numpy as np

from hydroturing.criteria.base import FAIL, PASS, CriterionResult, criterion, make_window
from hydroturing.protocol import RunResult
from hydroturing.spec import TIMESTEP_DAYS, ProbeSpec


@criterion("sensible_heat_identity")
def sensible_heat_identity(run: RunResult, probe: ProbeSpec, params: dict) -> CriterionResult:
    """Sensible heat flux must match reported bulk conductance times temperature difference,
    with non-trivial diurnal thermal excitation."""
    flux_col = str(params.get("flux", "hfss"))
    cond_col = str(params.get("conductance", "sensible_heat_conductance"))
    ts_col = str(params.get("surface_temperature", "ts_sensible"))
    ta_col = str(params.get("air_temperature", "tas"))
    rel_tol = float(params.get("rel_tol", 0.05))
    abs_floor = float(params.get("abs_floor", 2.0))
    min_excitation = float(params.get("min_excitation", 40.0))
    cycle_hours = float(params.get("cycle_hours", 24.0))

    if not (np.isfinite(rel_tol) and rel_tol >= 0.0):
        raise ValueError(f"sensible_heat_identity needs a finite rel_tol >= 0, not {rel_tol!r}")
    if not (np.isfinite(abs_floor) and abs_floor > 0.0):
        raise ValueError(f"sensible_heat_identity needs a finite abs_floor > 0, not {abs_floor!r}")
    if not (np.isfinite(min_excitation) and min_excitation >= 0.0):
        raise ValueError(
            f"sensible_heat_identity needs a finite min_excitation >= 0, not {min_excitation!r}"
        )
    if not (np.isfinite(cycle_hours) and cycle_hours > 0.0):
        raise ValueError(f"sensible_heat_identity needs a finite cycle_hours > 0, not {cycle_hours!r}")

    w = make_window(run, probe)
    for var in (flux_col, cond_col, ts_col):
        if var not in w.table.columns:
            raise ValueError(f"sensible_heat_identity needs '{var}' in the model result")
    if ta_col not in w.forcing.columns:
        raise ValueError(
            f"sensible_heat_identity needs forcing column '{ta_col}'; this probe's "
            "generator does not produce it"
        )

    tas = w.forcing[ta_col].to_numpy(dtype=float)
    if not np.isfinite(tas).all():
        raise ValueError(f"forcing column '{ta_col}' has non-finite values")
    ta_k = tas + 273.15

    hfss = w.table[flux_col].to_numpy(dtype=float)
    g = w.table[cond_col].to_numpy(dtype=float)
    ts = w.table[ts_col].to_numpy(dtype=float)
    finite = np.isfinite(hfss) & np.isfinite(g) & np.isfinite(ts)
    if not finite.all():
        n_bad = int((~finite).sum())
        return CriterionResult(
            name="sensible_heat_identity",
            status=FAIL,
            message=f"non-finite sensible heat, conductance or surface temperature on {n_bad} scored steps",
            diagnostics={"non_finite_steps": n_bad},
        )

    if (ts <= 0.0).any():
        n_bad = int((ts <= 0.0).sum())
        return CriterionResult(
            name="sensible_heat_identity",
            status=FAIL,
            message=(
                f"'{ts_col}' is at or below 0 K on {n_bad} scored steps; surface "
                "temperature must be reported in kelvin"
            ),
            diagnostics={"non_positive_kelvin_steps": n_bad},
        )

    if (g < 0.0).any():
        n_bad = int((g < 0.0).sum())
        return CriterionResult(
            name="sensible_heat_identity",
            status=FAIL,
            message=f"'{cond_col}' is negative on {n_bad} scored steps; bulk conductance must be non-negative",
            diagnostics={"negative_conductance_steps": n_bad},
        )

    with np.errstate(over="ignore", invalid="ignore"):
        expected = g * (ts - ta_k)
        residual = hfss - expected
        allowance = np.maximum(rel_tol * np.abs(expected), abs_floor)
        slack = np.abs(residual) / allowance

    if not np.isfinite(allowance).all():
        raise ValueError("sensible_heat_identity needs a finite allowance; rel_tol overflows")
    if not np.isfinite(slack).all():
        return CriterionResult(
            name="sensible_heat_identity",
            status=FAIL,
            message="sensible heat exchange calculation overflowed on scored steps",
            diagnostics={"non_finite_calculation_steps": int((~np.isfinite(slack)).sum())},
        )

    violating = slack > 1.0
    n_bad = int(violating.sum())
    worst = int(slack.argmax())
    times = w.forcing["time"].astype(str).to_numpy()
    max_residual = float(np.abs(residual).max())
    residual_scale = max(1.0, max_residual)

    # Check diurnal thermal excitation: at least one interval with |expected| > min_excitation
    # in every complete diurnal cycle across the scored window.
    step_hours = TIMESTEP_DAYS[run.case.timestep] * 24.0
    steps_per_cycle = max(1, int(round(cycle_hours / step_hours)))
    n_cycles = max(1, len(expected) // steps_per_cycle)
    cycle_peaks: list[float] = []
    for c_idx in range(n_cycles):
        start = c_idx * steps_per_cycle
        stop = min(len(expected), start + steps_per_cycle)
        cycle_peaks.append(float(np.abs(expected[start:stop]).max()))
    min_cycle_peak = min(cycle_peaks)
    excitation_ok = min_cycle_peak > min_excitation

    passed = (n_bad == 0) and excitation_ok
    detail = (
        f"worst step {slack[worst]:.2f} of tolerance at {times[worst]} "
        f"(residual {residual[worst]:+.3g} W m-2 against {allowance[worst]:.3g} allowed; "
        f"min diurnal peak {min_cycle_peak:.1f} W m-2 vs {min_excitation:.1f} required)"
    )
    if passed:
        message = (
            f"sensible heat agrees with bulk conductance and temperature difference on all "
            f"{len(hfss)} steps: {detail}"
        )
    elif n_bad > 0:
        first = int(violating.argmax())
        message = (
            f"sensible heat contradicts reported conductance and surface temperature on {n_bad} of "
            f"{len(hfss)} steps, first at index {first} ({times[first]}): "
            f"{hfss[first]:.3f} W m-2 reported, {expected[first]:.3f} expected from "
            f"{cond_col} {g[first]:.3f} W m-2 K-1 and {ts_col} {ts[first]:.2f} K "
            f"(air {ta_k[first]:.2f} K); {detail}"
        )
    else:
        message = (
            f"diurnal sensible-heat excitation fell below {min_excitation:.1f} W m-2 "
            f"(minimum cycle peak {min_cycle_peak:.2f} W m-2 across {n_cycles} cycle(s)); {detail}"
        )

    return CriterionResult(
        name="sensible_heat_identity",
        status=PASS if passed else FAIL,
        value=float(slack[worst]),
        threshold=1.0,
        message=message,
        diagnostics={
            "violating_steps": n_bad,
            "scored_steps": len(hfss),
            "worst_slack": float(slack[worst]),
            "worst_step": {
                "index": worst,
                "time": times[worst],
                "hfss_w_m2": float(hfss[worst]),
                "expected_w_m2": float(expected[worst]),
                "residual_w_m2": float(residual[worst]),
                "allowance_w_m2": float(allowance[worst]),
                "conductance_w_m2_k": float(g[worst]),
                "ts_sensible_k": float(ts[worst]),
                "tas_k": float(ta_k[worst]),
            },
            "max_abs_residual_w_m2": max_residual,
            "mean_abs_residual_w_m2": float((np.abs(residual) / residual_scale).mean() * residual_scale),
            "floor_steps": int((rel_tol * np.abs(expected) < abs_floor).sum()),
            "excitation_passed": excitation_ok,
            "cycle_peaks_w_m2": cycle_peaks,
            "min_cycle_peak_w_m2": min_cycle_peak,
            "min_excitation_w_m2": min_excitation,
            "rel_tol": rel_tol,
            "abs_floor_w_m2": abs_floor,
        },
    )
