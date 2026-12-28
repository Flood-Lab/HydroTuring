"""Sensible heat stored in a fixed layer must match its boundary heat input."""

from __future__ import annotations

import numpy as np

from hydroturing.criteria.base import (
    FAIL, PASS, CriterionResult, criterion, make_window, segments,
)
from hydroturing.protocol import RunResult
from hydroturing.spec import ProbeSpec


@criterion("soil_heat_storage")
def soil_heat_storage(run: RunResult, probe: ProbeSpec, params: dict) -> CriterionResult:
    """Compare interval-mean boundary fluxes with endpoint layer temperatures.

    The fixed areal heat capacity belongs to the configured control volume,
    not to a fit of the reported fluxes. This first case excludes phase change,
    heat advection and internal sources. A passing budget does not establish
    the accuracy of the temperature response or the thermal conductivity.
    """
    top = str(params.get("top", "hfg"))
    bottom = str(params.get("bottom", "hfg_bottom"))
    temperature = str(params.get("temperature", "tsoil_layer"))
    capacity_key = str(params.get("capacity", "soil_heat_capacity_areal"))
    initial_key = str(params.get("initial_temperature", "soil_temperature_initial"))
    segment_column = str(params.get("segment_column", "_phase"))
    threshold = float(params.get("threshold", 0.05))
    floor = float(params.get("floor", 1.0))
    if not np.isfinite(threshold) or threshold < 0 or not np.isfinite(floor) or floor <= 0:
        raise ValueError("soil_heat_storage needs a non-negative threshold and positive floor")
    if capacity_key not in run.case.static:
        raise ValueError(f"soil_heat_storage needs static '{capacity_key}' in J m-2 K-1")
    capacity = float(run.case.static[capacity_key])
    if not np.isfinite(capacity) or capacity <= 0:
        raise ValueError("soil_heat_storage needs a finite positive areal heat capacity")

    w = make_window(run, probe)
    for var in (top, bottom, temperature):
        if var not in w.table.columns:
            raise ValueError(f"soil_heat_storage needs '{var}' in the model result")
    phases = segments(w, segment_column)
    if run.case.spinup_steps:
        prior = float(w.state0[temperature])
    else:
        # With no spinup the first row is already an interval END. Using it
        # as its own starting value would silently discard the first change.
        if initial_key not in run.case.static:
            raise ValueError(f"soil_heat_storage needs static '{initial_key}' without spinup")
        prior = float(run.case.static[initial_key])

    temperatures = w.table[temperature].to_numpy(dtype=float)
    previous = np.r_[prior, temperatures[:-1]]
    top_flux = w.table[top].to_numpy(dtype=float)
    bottom_flux = w.table[bottom].to_numpy(dtype=float)
    finite = (
        np.isfinite(temperatures) & np.isfinite(previous)
        & np.isfinite(top_flux) & np.isfinite(bottom_flux)
    )
    if not finite.all():
        n_bad = int((~finite).sum())
        return CriterionResult(
            name="soil_heat_storage", status=FAIL,
            message=f"non-finite soil heat values on {n_bad} scored intervals",
            diagnostics={"non_finite_steps": n_bad},
        )

    # Finite output columns can still overflow in differences, products or
    # reductions. Reject the failed calculation before inf <= inf can pass.
    with np.errstate(over="ignore", invalid="ignore"):
        temperature_change = temperatures - previous
        net_input = top_flux - bottom_flux
        storage_rate = capacity * temperature_change / (w.dt_days * 86400.0)
        residual = net_input - storage_rate
    finite_derived = (
        np.isfinite(temperature_change) & np.isfinite(net_input)
        & np.isfinite(storage_rate) & np.isfinite(residual)
    )
    if not finite_derived.all():
        n_bad = int((~finite_derived).sum())
        return CriterionResult(
            name="soil_heat_storage", status=FAIL,
            message=f"non-finite derived soil heat values on {n_bad} scored intervals",
            diagnostics={"non_finite_steps": n_bad, "non_finite_stage": "derived"},
        )

    zero_boundary_fluxes = bool((top_flux == 0).all() and (bottom_flux == 0).all())
    zero_temperature_change = bool((temperature_change == 0).all())
    blocks = []
    for label, start, stop in phases:
        with np.errstate(over="ignore", invalid="ignore"):
            mean_abs = float(np.abs(residual[start:stop]).mean())
            mean_net = float(np.abs(net_input[start:stop]).mean())
            mean_storage = float(np.abs(storage_rate[start:stop]).mean())
        relative_allowance = threshold * mean_net
        allowance = max(relative_allowance, floor)
        slack = mean_abs / allowance
        metrics = {
            "mean_abs_w_m2": mean_abs,
            "mean_abs_net_input_w_m2": mean_net,
            "mean_abs_storage_rate_w_m2": mean_storage,
            "relative_allowance_w_m2": relative_allowance,
            "allowance_w_m2": allowance,
            "slack": slack,
        }
        non_finite_metrics = [key for key, value in metrics.items() if not np.isfinite(value)]
        if non_finite_metrics:
            return CriterionResult(
                name="soil_heat_storage", status=FAIL,
                message=f"non-finite soil heat phase metrics in {label} [{start}:{stop}]",
                diagnostics={
                    "non_finite_stage": "phase", "non_finite_phase": label,
                    "non_finite_metrics": non_finite_metrics,
                },
            )
        blocks.append({
            "label": label, "start": start, "stop": stop,
            "duration_hours": (stop - start) * w.dt_days * 24.0,
            "mean_abs_w_m2": mean_abs,
            "mean_abs_net_input_w_m2": mean_net,
            "mean_abs_storage_rate_w_m2": mean_storage,
            "allowance_w_m2": allowance,
            "floor_controls": floor >= relative_allowance,
            "slack": slack,
            "passed": mean_abs <= allowance,
        })
    failed = sum(not block["passed"] for block in blocks)
    worst = max(blocks, key=lambda block: block["slack"])
    return CriterionResult(
        name="soil_heat_storage", status=PASS if failed == 0 else FAIL,
        value=worst["slack"], threshold=1.0,
        message=(
            f"{failed} of {len(blocks)} soil heat phases fail; worst {worst['label']} "
            f"[{worst['start']}:{worst['stop']}] has mean absolute residual "
            f"{worst['mean_abs_w_m2']:.3g} W m-2 against "
            f"{worst['allowance_w_m2']:.3g} W m-2 allowed"
            + ("; no thermal response exercised (zero boundary fluxes and temperature change)"
               if zero_boundary_fluxes and zero_temperature_change else "")
        ),
        diagnostics={
            "blocks": blocks, "failed_blocks": failed, "worst_block": worst,
            "relative_threshold": threshold, "floor_w_m2": floor,
            "heat_capacity_j_m2_k": capacity,
            "max_abs_residual_w_m2": float(np.abs(residual).max()),
            "zero_boundary_fluxes": zero_boundary_fluxes,
            "zero_temperature_change": zero_temperature_change,
        },
    )


def _capacity_response_failure(message: str, **diagnostics) -> CriterionResult:
    return CriterionResult(
        name="soil_heat_capacity_response",
        status=FAIL,
        message=message,
        diagnostics=diagnostics,
    )


@criterion("soil_heat_capacity_response", paired=True)
def soil_heat_capacity_response(
    runs: dict[str, RunResult],
    probe: ProbeSpec,
    params: dict,
) -> CriterionResult:
    """Paired thermal-inertia and differential energy-conservation check.

    Bundles four checks on paired low- and high-heat-capacity variants sharing
    identical forcing, layer depth, and initial temperature:
    1. Heating excitation guard (closes the trivial zero-flux loophole).
    2. Paired differential energy conservation over the heating phase.
    3. Two-sided passive-conduction thermal-inertia bracket on E_high / E_low
       and dT_high / dT_low.
    4. Dark-recovery thermal memory: higher C_A retains a larger fraction of
       peak excess temperature at recovery_hours into the recovery phase.
    """
    low_name = str(params.get("low", "low_cap"))
    high_name = str(params.get("high", "high_cap"))
    for name in (low_name, high_name):
        if name not in runs:
            raise ValueError(f"soil_heat_capacity_response missing variant '{name}'")

    top = str(params.get("top", "hfg"))
    bottom = str(params.get("bottom", "hfg_bottom"))
    temperature = str(params.get("temperature", "tsoil_layer"))
    capacity_key = str(params.get("capacity", "soil_heat_capacity_areal"))
    depth_key = str(params.get("depth", "soil_layer_depth_m"))
    initial_key = str(params.get("initial_temperature", "soil_temperature_initial"))
    segment_column = str(params.get("segment_column", "_phase"))
    heating_phase = str(params.get("heating_phase", "heating"))
    recovery_phase = str(params.get("recovery_phase", "recovery"))
    recovery_hours = float(params.get("recovery_hours", 12.0))

    min_dT_low = float(params.get("min_dT_low_k", 0.5))
    min_mean_net_flux = float(params.get("min_mean_net_flux_w_m2", 2.0))
    pair_threshold = float(params.get("pair_closure_threshold", 0.05))
    pair_floor = float(params.get("pair_closure_floor_w_m2", 1.0))
    min_energy_ratio = float(params.get("min_energy_ratio", 0.95))
    max_dT_ratio = float(params.get("max_dT_ratio", 0.92))

    if (
        not all(np.isfinite(x) for x in (
            recovery_hours, min_dT_low, min_mean_net_flux,
            pair_threshold, pair_floor, min_energy_ratio, max_dT_ratio,
        ))
        or recovery_hours <= 0
        or min_dT_low <= 0
        or min_mean_net_flux <= 0
        or pair_threshold < 0
        or pair_floor <= 0
        or min_energy_ratio <= 0
        or not (0.0 < max_dT_ratio < 1.0)
    ):
        raise ValueError("soil_heat_capacity_response received invalid parameters")

    run_low = runs[low_name]
    run_high = runs[high_name]

    for label, run in ((low_name, run_low), (high_name, run_high)):
        if capacity_key not in run.case.static:
            raise ValueError(f"{label}: missing static '{capacity_key}'")
    c_low = float(run_low.case.static[capacity_key])
    c_high = float(run_high.case.static[capacity_key])
    if not (np.isfinite(c_low) and np.isfinite(c_high) and c_low > 0 and c_high > c_low):
        raise ValueError(
            "soil_heat_capacity_response requires finite positive capacities with C_high > C_low"
        )
    r_c = c_high / c_low

    # Pair-integrity checks on static depth, initial temperature and forcing.
    for key in (depth_key, initial_key):
        if key in run_low.case.static and key in run_high.case.static:
            v_low = float(run_low.case.static[key])
            v_high = float(run_high.case.static[key])
            if not np.isclose(v_low, v_high, rtol=1e-9, atol=1e-12):
                raise ValueError(
                    f"soil_heat_capacity_response requires identical '{key}' across variants"
                )

    w_low = make_window(run_low, probe)
    w_high = make_window(run_high, probe)
    if len(w_low.table) != len(w_high.table) or not np.isclose(w_low.dt_days, w_high.dt_days, rtol=1e-9):
        raise ValueError("soil_heat_capacity_response requires matching step counts and dt")
    for col in ("pr", "tas", "rsds", "rlds"):
        if col in w_low.forcing.columns and col in w_high.forcing.columns:
            if not np.allclose(
                w_low.forcing[col].to_numpy(dtype=float),
                w_high.forcing[col].to_numpy(dtype=float),
                rtol=1e-9,
                atol=1e-12,
            ):
                raise ValueError(
                    f"soil_heat_capacity_response requires identical forcing '{col}' across variants"
                )

    for label, w in ((low_name, w_low), (high_name, w_high)):
        missing = [v for v in (top, bottom, temperature) if v not in w.table.columns]
        if missing:
            return _capacity_response_failure(
                f"{label}: missing required output(s): {', '.join(missing)}",
                variant=label,
            )

    dt_s = w_low.dt_days * 86400.0
    phases = segments(w_low, segment_column)
    by_phase = {label: (start, stop) for label, start, stop in phases}
    if heating_phase not in by_phase or recovery_phase not in by_phase:
        raise ValueError(
            f"soil_heat_capacity_response requires '{heating_phase}' and '{recovery_phase}' phases"
        )
    h_start, h_stop = by_phase[heating_phase]
    r_start, r_stop = by_phase[recovery_phase]
    rec_steps = max(1, int(round(recovery_hours / (w_low.dt_days * 24.0))))
    if r_stop - r_start < rec_steps:
        raise ValueError(
            f"recovery phase needs at least {rec_steps} steps for {recovery_hours} h memory check"
        )
    rec_idx = r_start + rec_steps - 1

    def _extract(label: str, run: RunResult, w):
        temps = w.table[temperature].to_numpy(dtype=float)
        f_top = w.table[top].to_numpy(dtype=float)
        f_bot = w.table[bottom].to_numpy(dtype=float)
        if run.case.spinup_steps:
            prior = float(w.state0[temperature])
        else:
            if initial_key not in run.case.static:
                raise ValueError(f"{label}: missing static '{initial_key}' without spinup")
            prior = float(run.case.static[initial_key])
        t_start = prior if h_start == 0 else float(temps[h_start - 1])
        all_finite = (
            np.isfinite(temps).all()
            and np.isfinite(f_top).all()
            and np.isfinite(f_bot).all()
            and np.isfinite(t_start)
        )
        return temps, f_top, f_bot, t_start, all_finite

    t_low, top_low, bot_low, t0_low, fin_low = _extract(low_name, run_low, w_low)
    t_high, top_high, bot_high, t0_high, fin_high = _extract(high_name, run_high, w_high)
    if not (fin_low and fin_high):
        return _capacity_response_failure(
            "non-finite hfg, hfg_bottom or tsoil_layer values in paired soil heat runs",
            finite_low=fin_low,
            finite_high=fin_high,
        )

    tau_h = (h_stop - h_start) * dt_s
    with np.errstate(over="ignore", invalid="ignore"):
        dT_low = float(t_low[h_stop - 1] - t0_low)
        dT_high = float(t_high[h_stop - 1] - t0_high)
        E_low = c_low * dT_low
        E_high = c_high * dT_high
        Q_low = float(np.sum(top_low[h_start:h_stop] - bot_low[h_start:h_stop]) * dt_s)
        Q_high = float(np.sum(top_high[h_start:h_stop] - bot_high[h_start:h_stop]) * dt_s)
        mean_flux_low = Q_low / tau_h
        mean_flux_high = Q_high / tau_h
        R_pair = ((Q_high - Q_low) - (E_high - E_low)) / tau_h
        denom_flux = 0.5 * (abs(Q_low) + abs(Q_high)) / tau_h
        pair_allowance = max(pair_threshold * denom_flux, pair_floor)

    if not all(np.isfinite(x) for x in (dT_low, dT_high, E_low, E_high, Q_low, Q_high, R_pair, pair_allowance)):
        return _capacity_response_failure(
            "non-finite derived paired soil heat quantities",
        )

    failures: list[str] = []

    # Check 2: heating excitation guard.
    if dT_low < min_dT_low or mean_flux_low < min_mean_net_flux:
        return _capacity_response_failure(
            f"heating excitation too weak: low_cap dT={dT_low:.3f} K (min {min_dT_low} K), "
            f"mean net flux={mean_flux_low:.2f} W m-2 (min {min_mean_net_flux} W m-2)",
            dT_low_k=dT_low,
            dT_high_k=dT_high,
            mean_net_flux_low_w_m2=mean_flux_low,
            mean_net_flux_high_w_m2=mean_flux_high,
            capacity_ratio=r_c,
        )

    # Check 3: paired differential energy conservation.
    if abs(R_pair) > pair_allowance:
        failures.append(
            f"paired differential closure residual {abs(R_pair):.2f} W m-2 exceeds "
            f"{pair_allowance:.2f} W m-2 allowed"
        )

    # Check 4: two-sided thermodynamic thermal-inertia bracket.
    dT_ratio = dT_high / dT_low
    energy_ratio = E_high / E_low
    if energy_ratio < min_energy_ratio:
        failures.append(
            f"stored energy ratio E_high/E_low={energy_ratio:.3f} below "
            f"{min_energy_ratio:.2f} (dT_high/dT_low={dT_ratio:.3f} < {min_energy_ratio / r_c:.3f})"
        )
    if dT_ratio > max_dT_ratio:
        failures.append(
            f"temperature rise ratio dT_high/dT_low={dT_ratio:.3f} exceeds "
            f"{max_dT_ratio:.2f} damping bound"
        )

    # Check 5: dark-recovery thermal memory at +recovery_hours.
    if dT_high <= 0.0:
        f_low = float((t_low[rec_idx] - t0_low) / dT_low)
        f_high = float("nan")
        failures.append(f"high_cap temperature rise dT_high={dT_high:.3f} K is not positive")
    else:
        f_low = float((t_low[rec_idx] - t0_low) / dT_low)
        f_high = float((t_high[rec_idx] - t0_high) / dT_high)
        if not (np.isfinite(f_low) and np.isfinite(f_high)):
            failures.append("non-finite recovery retention fraction")
        elif not (f_high > f_low):
            failures.append(
                f"recovery retention at +{recovery_hours:.0f}h failed: "
                f"f_high={f_high:.3f} <= f_low={f_low:.3f}"
            )

    ok = not failures
    message = (
        f"dT_high/dT_low={dT_ratio:.3f} (E_high/E_low={energy_ratio:.3f}), "
        f"recovery retention +{recovery_hours:.0f}h: {f_high:.3f} vs {f_low:.3f}, "
        f"paired residual {abs(R_pair):.2f} W m-2 (limit {pair_allowance:.2f})"
        if ok
        else "; ".join(failures)
    )
    return CriterionResult(
        name="soil_heat_capacity_response",
        status=PASS if ok else FAIL,
        value=dT_ratio,
        threshold=max_dT_ratio,
        message=message,
        diagnostics={
            "capacity_low_j_m2_k": c_low,
            "capacity_high_j_m2_k": c_high,
            "capacity_ratio": r_c,
            "dT_low_k": dT_low,
            "dT_high_k": dT_high,
            "dT_ratio": dT_ratio,
            "E_low_j_m2": E_low,
            "E_high_j_m2": E_high,
            "energy_ratio": energy_ratio,
            "Q_low_j_m2": Q_low,
            "Q_high_j_m2": Q_high,
            "mean_net_flux_low_w_m2": mean_flux_low,
            "mean_net_flux_high_w_m2": mean_flux_high,
            "R_pair_w_m2": R_pair,
            "pair_allowance_w_m2": pair_allowance,
            "f_low": f_low,
            "f_high": f_high,
        },
    )
