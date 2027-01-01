"""Paired reach-mass, Courant-Peclet passivity, and Little's Law criterion.

Used by ``momentum/channel-routing-mass``. Companion to phase-segmented
``closure(denominator: sum_inflow, sinks: [dis], states: [channel])`` so that
closes-by-construction channel-storage cheats, unstable high-X Muskingum
schemes, and roughness-blind routers are cleanly separated from conservative
physical channel routers.
"""

from __future__ import annotations

import numpy as np

from hydroturing.criteria.base import (
    FAIL,
    PASS,
    CriterionResult,
    criterion,
    make_window,
    storage_at,
)
from hydroturing.criteria.closure import catchment_area_km2
from hydroturing.protocol import RunResult
from hydroturing.spec import ProbeSpec

SECONDS_PER_DAY = 86400.0


def _rectangular_normal_depth(q: float, width: float, slope: float, manning_n: float) -> float:
    """Rectangular Manning normal depth (m) by bisection."""
    if q <= 0.0:
        return 0.0
    root_s_over_n = (slope ** 0.5) / manning_n

    def discharge(h: float) -> float:
        area = width * h
        hyd_r = area / (width + 2.0 * h)
        return area * (hyd_r ** (2.0 / 3.0)) * root_s_over_n

    lo, hi = 0.0, 1.0
    while discharge(hi) < q:
        hi *= 2.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if discharge(mid) < q:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def _manning_wave_celerity(q: float, width: float, slope: float, manning_n: float) -> float:
    """Rectangular kinematic wave celerity dQ/dA (m/s) at discharge q."""
    h = _rectangular_normal_depth(q, width, slope, manning_n)
    area = width * h
    perimeter = width + 2.0 * h
    return q * (5.0 / (3.0 * area) - 4.0 / (3.0 * width * perimeter))


def _evaluate_variant(
    run: RunResult,
    probe: ProbeSpec,
    pre_phase: str,
    fill_phase: str,
    drain_phase: str,
    max_dip_ratio: float,
    max_growth_ratio: float,
    max_storage_dip_ratio: float,
    max_little_residual: float,
    celerity_low_factor: float,
    celerity_high_factor: float,
) -> tuple[dict | None, str | None]:
    w = make_window(run, probe)
    for col in ("dis", "channel"):
        if col not in w.table.columns:
            return None, f"missing required output column '{col}'"
    if "q_in" not in w.forcing.columns:
        return None, "missing forcing column 'q_in'"
    if "_phase" not in w.forcing.columns:
        return None, "missing forcing phase annotation '_phase'"

    area_km2 = catchment_area_km2(run, "channel_routing_mass")
    dt_s = w.dt_days * SECONDS_PER_DAY
    mm_to_m3 = area_km2 * 1.0e3

    q_in = np.asarray(w.forcing["q_in"], dtype=float)
    dis = np.asarray(w.table["dis"], dtype=float)
    ch_mm = np.asarray(w.table["channel"], dtype=float)
    ch0_mm = float(storage_at(w, ("channel",), 0))

    if (
        not np.isfinite(q_in).all()
        or not np.isfinite(dis).all()
        or not np.isfinite(ch_mm).all()
        or not np.isfinite(ch0_mm)
    ):
        return None, "non-finite values in q_in, dis, or channel storage"

    if float(np.min(ch_mm)) < -1e-9 or ch0_mm < -1e-9:
        return None, f"negative channel storage ({min(float(np.min(ch_mm)), ch0_mm):.4g} mm)"

    phase = w.forcing["_phase"].astype(str).to_numpy()
    pre_mask = phase == pre_phase
    fill_mask = phase == fill_phase
    drain_mask = phase == drain_phase
    if not pre_mask.any() or not fill_mask.any() or not drain_mask.any():
        return None, "required pre_flood, fill, and drain phases are not all present"

    q0 = float(q_in[pre_mask].mean())
    q_peak_in = float(q_in.max())
    dq_peak = q_peak_in - q0
    if q0 <= 0.0 or dq_peak <= 0.0:
        return None, "degenerate inflow hydrograph (base flow or flood amplitude <= 0)"

    q_out0 = float(dis[pre_mask].mean())
    s_m3 = ch_mm * mm_to_m3
    fill_idx = int(np.flatnonzero(fill_mask)[0])
    drain_end = int(np.flatnonzero(drain_mask)[-1]) + 1
    if fill_idx <= 0 or drain_end <= fill_idx:
        return None, "invalid phase ordering for fill and drain windows"

    s_init = float(storage_at(w, ("channel",), fill_idx)) * mm_to_m3
    v_flood = float(np.sum(np.maximum(q_in[fill_idx:drain_end] - q0, 0.0)) * dt_s)
    if v_flood <= 0.0:
        return None, "zero flood volume above base flow"

    # Passive Courant-Peclet checks on outflow and storage.
    dip_ratio = float(np.min(dis[fill_idx:drain_end] - q_out0) / dq_peak)
    if dip_ratio < -max_dip_ratio:
        return None, (
            f"outflow dipped {dip_ratio:.3f} of flood amplitude below base flow "
            f"(limit -{max_dip_ratio:.2f})"
        )

    peak_excess_out = float(np.max(dis[fill_idx:drain_end] - q_out0))
    growth_ratio = (peak_excess_out - dq_peak) / dq_peak
    if growth_ratio > max_growth_ratio:
        return None, (
            f"outlet peak exceeded inlet peak by {growth_ratio:.3f} of amplitude "
            f"(limit +{max_growth_ratio:.2f})"
        )

    ds_series = s_m3[fill_idx:drain_end] - s_init
    s_dip_ratio = float(np.min(ds_series) / v_flood)
    if s_dip_ratio < -max_storage_dip_ratio:
        return None, (
            f"channel storage dipped {s_dip_ratio:.3f} of flood volume below pre-flood "
            f"storage (limit -{max_storage_dip_ratio:.2f})"
        )

    ds_max = float(np.max(ds_series))
    if ds_max <= 0.0 or ds_max > 1.05 * v_flood:
        return None, (
            f"peak excess channel storage {ds_max / v_flood:.3f} of flood volume "
            "lies outside (0, 1.05]"
        )

    # Manning wave-celerity travel-time bounds for rectangular geometry.
    static = run.case.static
    width_m = float(static["width_m"])
    slope = float(static["slope"])
    manning_n = float(static["manning_n"])
    length_m = float(static["reach_length_m"])
    c_base = _manning_wave_celerity(q0, width_m, slope, manning_n)
    c_peak = _manning_wave_celerity(q_peak_in, width_m, slope, manning_n)
    tau_fast_h = (length_m / c_peak) / 3600.0
    tau_slow_h = (length_m / c_base) / 3600.0

    # Exact discrete summation-by-parts Little's Law check:
    #   sum_{k=0}^{K-1} (S_k - S_init) dt == sum_{k=0}^{K-1} (K - k) (Q_in,k - Q_out,k) dt^2
    # Holds identically for any conservative router even with slight end-of-record drift.
    k_len = drain_end - fill_idx
    weights = np.arange(k_len, 0, -1, dtype=float)
    q_net = q_in[fill_idx:drain_end] - dis[fill_idx:drain_end]
    lhs = float(np.sum(ds_series) * dt_s)
    rhs = float(np.sum(weights * q_net) * (dt_s ** 2))
    tau_scale_s = max(0.5 * (tau_fast_h + tau_slow_h) * 3600.0, 3600.0)
    little_res = abs(lhs - rhs) / (v_flood * tau_scale_s)
    if little_res > max_little_residual:
        return None, (
            f"channel storage contradicts hydrograph moments (Little's Law residual "
            f"{little_res:.3f} > {max_little_residual:.2f})"
        )

    # Positive excess storage residence time must lie within the Manning celerity bracket.
    tau_s_pos_h = float(np.sum(np.maximum(ds_series, 0.0)) * dt_s / v_flood) / 3600.0
    low_h = celerity_low_factor * tau_fast_h
    high_h = celerity_high_factor * tau_slow_h
    if not (low_h <= tau_s_pos_h <= high_h):
        return None, (
            f"storage residence time {tau_s_pos_h:.2f} h outside Manning wave-celerity "
            f"bracket [{low_h:.2f}, {high_h:.2f}] h"
        )

    return {
        "q_in": q_in,
        "q0": q0,
        "dq_peak": dq_peak,
        "v_flood": v_flood,
        "manning_n": manning_n,
        "dip_ratio": dip_ratio,
        "growth_ratio": growth_ratio,
        "s_dip_ratio": s_dip_ratio,
        "ds_max": ds_max,
        "peak_excess_out": peak_excess_out,
        "little_res": little_res,
        "tau_s_pos_h": tau_s_pos_h,
        "tau_fast_h": tau_fast_h,
        "tau_slow_h": tau_slow_h,
    }, None


@criterion("channel_routing_mass", paired=True)
def channel_routing_mass(
    runs: dict[str, RunResult], probe: ProbeSpec, params: dict
) -> CriterionResult:
    """Verify reach storage passivity, Little's Law celerity, and roughness scaling."""
    ref_name = params.get("reference", "reference")
    rough_name = params.get("rough", "rough")
    pre_phase = params.get("pre_phase", "pre_flood")
    fill_phase = params.get("fill_phase", "fill")
    drain_phase = params.get("drain_phase", "drain")
    max_dip_ratio = float(params.get("max_dip_ratio", 0.07))
    max_growth_ratio = float(params.get("max_growth_ratio", 0.05))
    max_storage_dip_ratio = float(params.get("max_storage_dip_ratio", 0.07))
    max_little_residual = float(params.get("max_little_residual", 0.15))
    celerity_low_factor = float(params.get("celerity_low_factor", 0.65))
    celerity_high_factor = float(params.get("celerity_high_factor", 1.35))
    min_roughness_lag_ratio = float(params.get("min_roughness_lag_ratio", 1.15))
    max_rough_peak_excess = float(params.get("max_rough_peak_excess", 0.03))

    if ref_name not in runs or rough_name not in runs:
        return CriterionResult(
            name="channel_routing_mass",
            status=FAIL,
            message=f"expected variants '{ref_name}' and '{rough_name}'",
        )

    metrics = {}
    for label, vname in (("reference", ref_name), ("rough", rough_name)):
        res, err = _evaluate_variant(
            runs[vname],
            probe,
            pre_phase=pre_phase,
            fill_phase=fill_phase,
            drain_phase=drain_phase,
            max_dip_ratio=max_dip_ratio,
            max_growth_ratio=max_growth_ratio,
            max_storage_dip_ratio=max_storage_dip_ratio,
            max_little_residual=max_little_residual,
            celerity_low_factor=celerity_low_factor,
            celerity_high_factor=celerity_high_factor,
        )
        if err is not None:
            return CriterionResult(
                name="channel_routing_mass",
                status=FAIL,
                threshold=min_roughness_lag_ratio,
                message=f"{vname}: {err}",
            )
        metrics[label] = res

    m_ref = metrics["reference"]
    m_rough = metrics["rough"]

    if not np.allclose(m_ref["q_in"], m_rough["q_in"], rtol=1e-6, atol=1e-6):
        return CriterionResult(
            name="channel_routing_mass",
            status=FAIL,
            message="inflow q_in differs between reference and rough variants",
        )
    if m_rough["manning_n"] / m_ref["manning_n"] < 1.5:
        return CriterionResult(
            name="channel_routing_mass",
            status=FAIL,
            message="rough variant does not carry at least 1.5x higher Manning roughness",
        )

    lag_ratio = m_rough["tau_s_pos_h"] / m_ref["tau_s_pos_h"]
    storage_ratio = m_rough["ds_max"] / m_ref["ds_max"]
    peak_diff_ratio = (
        m_rough["peak_excess_out"] - m_ref["peak_excess_out"]
    ) / m_ref["dq_peak"]

    diag = {
        "tau_ref_h": m_ref["tau_s_pos_h"],
        "tau_rough_h": m_rough["tau_s_pos_h"],
        "lag_ratio": lag_ratio,
        "storage_ratio": storage_ratio,
        "peak_diff_ratio": peak_diff_ratio,
        "little_res_ref": m_ref["little_res"],
        "little_res_rough": m_rough["little_res"],
        "dip_ref": m_ref["dip_ratio"],
        "dip_rough": m_rough["dip_ratio"],
    }

    if lag_ratio < min_roughness_lag_ratio:
        return CriterionResult(
            name="channel_routing_mass",
            status=FAIL,
            value=lag_ratio,
            threshold=min_roughness_lag_ratio,
            message=(
                f"rougher bed increased storage residence time by only {lag_ratio:.3f}x "
                f"(limit >={min_roughness_lag_ratio:.2f}x; ref={m_ref['tau_s_pos_h']:.2f} h, "
                f"rough={m_rough['tau_s_pos_h']:.2f} h)"
            ),
            diagnostics=diag,
        )

    if storage_ratio <= 1.0:
        return CriterionResult(
            name="channel_routing_mass",
            status=FAIL,
            value=lag_ratio,
            threshold=min_roughness_lag_ratio,
            message=(
                f"rougher bed did not hold more peak flood storage "
                f"(ratio={storage_ratio:.3f}, must exceed 1.0)"
            ),
            diagnostics=diag,
        )

    if peak_diff_ratio > max_rough_peak_excess:
        return CriterionResult(
            name="channel_routing_mass",
            status=FAIL,
            value=lag_ratio,
            threshold=min_roughness_lag_ratio,
            message=(
                f"rougher bed amplified outlet peak by +{peak_diff_ratio:.3f} of amplitude "
                f"(limit +{max_rough_peak_excess:.2f})"
            ),
            diagnostics=diag,
        )

    return CriterionResult(
        name="channel_routing_mass",
        status=PASS,
        value=lag_ratio,
        threshold=min_roughness_lag_ratio,
        message=(
            f"storage lag {m_ref['tau_s_pos_h']:.2f}->{m_rough['tau_s_pos_h']:.2f} h "
            f"({lag_ratio:.2f}x >= {min_roughness_lag_ratio:.2f}x), "
            f"peak storage {storage_ratio:.2f}x, Little residual "
            f"{max(m_ref['little_res'], m_rough['little_res']):.4f}"
        ),
        diagnostics=diag,
    )
