"""Transient response of a prescribed well-mixed, confined aquifer.

The test is not a distributed groundwater-flow benchmark. In a single
spatially uniform control volume the supplied conductance and storativity
determine the time constant without any fitted model parameters.
"""
from __future__ import annotations

import numpy as np

from hydroturing.criteria.base import (
    FAIL, PASS, CriterionIncompatibleError, CriterionResult, criterion,
)
from hydroturing.criteria.equilibrium import STATIC_KEYS
from hydroturing.protocol import RunResult
from hydroturing.spec import ProbeSpec

NAME = "aquifer_conductance_response"
FACTORS = {"half": 0.5, "base": 1.0, "double": 2.0}
VARIANTS = tuple(f"{factor}_{sign}" for factor in FACTORS for sign in ("raised", "lowered"))
C_KEY = "river_conductance_m2_per_day"


def _experiment(runs: dict[str, RunResult], probe: ProbeSpec) -> dict[str, tuple[float, np.ndarray]]:
    """Guard the host-side matched intervention before computing the oracle."""
    if set(runs) != set(VARIANTS):
        raise ValueError(f"{NAME} requires the six matched variants")
    ref = runs["base_raised"].case
    static = {key: float(ref.static[key]) for key in STATIC_KEYS}
    if ref.static.get("aquifer_well_mixed") != 1:
        raise ValueError("case must explicitly prescribe a well-mixed aquifer")
    if not np.isfinite(list(static.values())).all():
        raise ValueError("aquifer static inputs must be finite")
    positive = ("area_km2", "aquifer_storage_coefficient", "aquifer_specific_yield", C_KEY, "river_bottom_offset_m")
    if any(static[key] <= 0.0 for key in positive):
        raise ValueError("area, storativity, yield, conductance and bed offset must be positive")
    h0 = static["aquifer_initial_head_m"]
    if not static["aquifer_bottom_m"] < static["aquifer_top_m"] < h0:
        raise ValueError("initial geometry is not confined")
    start = ref.spinup_steps
    n = len(ref.forcing) - start
    if start < 1 or n < 1 or ref.dt_days <= 0 or n * ref.dt_days < probe.min_window_days:
        raise ValueError("full scored relaxation window and equilibrium spinup required")
    head_change = float(ref.forcing["sw_stage_m"].iloc[start]) - h0
    if not np.isfinite(head_change) or head_change <= 0.0:
        raise ValueError("raised variant must have a positive head intervention")
    if h0 - head_change <= static["aquifer_top_m"] or static["river_bottom_offset_m"] - 2 * head_change < 1.0:
        raise ValueError("all heads must remain confined with at least one metre riverbed clearance")
    capacity = 1000.0 * static["aquifer_storage_coefficient"]
    amplitude = capacity * head_change
    if not np.isfinite(amplitude) or amplitude < 1.0 - 1e-9:
        raise ValueError("prescribed equilibrium amplitude must be at least 1 mm")
    elapsed = np.arange(1, n + 1, dtype=float) * ref.dt_days
    expected = {}
    for variant in VARIANTS:
        factor, sign = variant.split("_")
        sign = 1 if sign == "raised" else -1
        run = runs[variant]
        case = run.case
        if case.static.keys() != ref.static.keys() or any(
            case.static[k] != ref.static[k] for k in ref.static if k != C_KEY
        ):
            raise ValueError("only the conductance may differ between matched static inputs")
        C = float(case.static[C_KEY])
        if not np.isfinite(C) or not np.isclose(C, static[C_KEY] * FACTORS[factor], rtol=1e-12, atol=0):
            raise ValueError(f"{variant}: wrong matched conductance")
        if (case.spinup_steps != start or case.timestep != ref.timestep
            or len(case.forcing) != len(ref.forcing) or len(run.table) != len(ref.forcing)
            or not case.forcing["time"].equals(ref.forcing["time"])):
            raise ValueError("matched runs must align in time and spinup")
        stage = case.forcing["sw_stage_m"].to_numpy(float)
        recharge = case.forcing["gw_recharge"].to_numpy(float)
        if not np.isfinite(stage).all() or not np.all(recharge == 0.0):
            raise ValueError("finite stage and zero recharge required")
        if not np.allclose(stage[:start], h0, rtol=0, atol=1e-9):
            raise ValueError("spinup must be at the initial head")
        if not np.allclose(stage[start:], h0 + sign * head_change, rtol=0, atol=1e-9):
            raise ValueError("matched constant stage steps must have the same magnitude")
        rate = C / (static["area_km2"] * 1e6 * static["aquifer_storage_coefficient"])
        curve = -np.expm1(-rate * elapsed)
        expected[variant] = (sign * amplitude, curve)
    return expected


@criterion(NAME, paired=True)
def aquifer_conductance_response(runs: dict[str, RunResult], probe: ProbeSpec, params: dict) -> CriterionResult:
    expected = _experiment(runs, probe)
    tolerance = float(params.get("rel_tol", 0.05))
    boundary_tol = float(params.get("boundary_abs_tol_mm", 1e-6))
    if not np.isfinite((tolerance, boundary_tol)).all() or not (0 < tolerance < 1 and boundary_tol > 0):
        raise ValueError("invalid conductance or boundary tolerance")
    details = {}

    def invalid(message):
        return CriterionResult(NAME, FAIL, message, threshold=tolerance)

    worst = 0.0
    initial = None
    worst_variant = VARIANTS[0]
    for variant, (amplitude, curve) in expected.items():
        run = runs[variant]
        start = run.case.spinup_steps
        columns = ["gw", "gw_sw_exchange"]
        declared_boundary = run.model is not None and "gw_boundary" in run.model.emitted
        if declared_boundary and "gw_boundary" not in run.table:
            raise ValueError("declared gw_boundary missing")
        if "gw_boundary" in run.table:
            columns.append("gw_boundary")
        # The directional components are read only in the spinup, below. After
        # it, a bad value in one of them is for exchange_components to fail.
        components = run.table[["gw_to_sw", "sw_to_gw"]].iloc[:start]
        if not (np.isfinite(run.table[columns].to_numpy(float)).all()
                and np.isfinite(components.to_numpy(float)).all()):
            return invalid(f"{variant}: nonfinite aquifer result")
        if "gw_boundary" in columns:
            gross = float(np.abs(run.table.gw_boundary.to_numpy(float)).sum() * run.case.dt_days)
            if not np.isfinite(gross):
                return invalid(f"{variant}: boundary volume overflow")
            if gross > boundary_tol:
                raise CriterionIncompatibleError(f"{variant}: additional aquifer boundary active; isolated volume required")
        gw = run.table.gw.to_numpy(float)
        # At the prescribed equilibrium all arms share the same state. Net
        # exchange and both directional components must each be inactive;
        # independently check their absolute per-interval volumes so neither
        # inconsistent fields nor cancellation can conceal spinup exchange.
        if initial is None:
            initial = gw[0]
        spinup_delta = float(np.max(np.abs(gw[:start] - initial)))
        spinup_exchange = run.table[["gw_sw_exchange", "gw_to_sw", "sw_to_gw"]].to_numpy(float)[:start]
        spinup_flux = float(np.max(np.abs(spinup_exchange)) * run.case.dt_days)
        if not np.isfinite((spinup_delta, spinup_flux)).all() or max(spinup_delta, spinup_flux) > 0.001:
            return invalid(f"{variant}: inconsistent equilibrium spinup")
        with np.errstate(over="ignore", invalid="ignore"):
            delta = gw[start:] - gw[start - 1]
            error = np.abs(delta / amplitude - curve)
            response = float(np.max(error))
            # Independent absolute-datum-free ledger guard; the standard
            # groundwater_balance precondition also checks each interval.
            cum_exchange = np.cumsum(run.table.gw_sw_exchange.to_numpy(float)[start:]) * run.case.dt_days
            ledger = float(np.max(np.abs(delta - cum_exchange)))
        if not np.isfinite((response, ledger)).all():
            return invalid(f"{variant}: nonfinite response or ledger arithmetic")
        if ledger > max(abs(amplitude) * 0.001, 0.001):
            return invalid(f"{variant}: storage change not supported by river exchange ({ledger:g} mm)")
        details[variant] = {
            "equilibrium_amplitude_mm": amplitude,
            "max_normalized_error": response,
            "worst_day": int(np.argmax(error)) + 1,
            "max_cumulative_ledger_residual_mm": ledger,
        }
        if response > worst:
            worst, worst_variant = response, variant
    return CriterionResult(NAME, PASS if worst <= tolerance else FAIL,
        f"{worst_variant}: worst normalized transient error {worst:.6g} (limit {tolerance:g})",
        worst, tolerance, {"variants": details})
