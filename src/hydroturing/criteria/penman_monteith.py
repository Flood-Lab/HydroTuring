"""Paired Penman-Monteith VPD, wind, and Clausius-Clapeyron energy-balance criterion.

Used by ``energy/vpd-evaporative-response``. Verifies Clausius-Clapeyron
sub-saturation positivity, albedo-free differential First-Law energy closure
across `dry_air - humid` and `windy_dry - dry_air`, VPD evaporative cooling
bounded by open-water Penman scaling, and wind-driven aerodynamic evaporation
enhancement.
"""

from __future__ import annotations

import numpy as np

from hydroturing.criteria.base import (
    FAIL,
    PASS,
    CriterionResult,
    criterion,
    make_window,
)
from hydroturing.protocol import RunResult
from hydroturing.spec import ProbeSpec

EPSILON_WATER = 0.62198
R_DRY = 287.05
CP_AIR = 1004.67
SIGMA_SB = 5.670374419e-8


def _saturation_vapor_pressure_pa(tas_c: np.ndarray) -> np.ndarray:
    """Clausius-Clapeyron / Alduchov-Eskridge saturation vapor pressure (Pa)."""
    return 610.94 * np.exp((17.625 * tas_c) / (tas_c + 243.04))


def _vapor_pressure_pa(huss: np.ndarray, ps_pa: np.ndarray) -> np.ndarray:
    """Actual vapor pressure (Pa) from specific humidity (kg/kg) and pressure (Pa)."""
    return (huss * ps_pa) / (EPSILON_WATER + (1.0 - EPSILON_WATER) * huss)


def _open_water_vpd_aerodynamic_ceiling(
    tas_c: np.ndarray,
    ps_pa: np.ndarray,
    wind_ms: np.ndarray,
    vpd_dry_pa: np.ndarray,
    vpd_hum_pa: np.ndarray,
) -> float:
    """Generous open-water Penman aerodynamic increment (W m-2) for VPD jump.

    Uses a rough-surface bulk transfer coefficient C_H = 0.010 (upper physical
    bound over bare/short canopy) and zero surface resistance r_s = 0 to define
    the Clausius-Clapeyron thermodynamic scale of dLE_vpd.
    """
    t_k = tas_c + 273.15
    rho_a = ps_pa / (R_DRY * t_k)
    es = _saturation_vapor_pressure_pa(tas_c)
    delta = es * 17.625 * 243.04 / ((tas_c + 243.04) ** 2)
    lam = 2.501e6 - 2361.0 * tas_c
    gamma = (CP_AIR * ps_pa) / (EPSILON_WATER * lam)
    ra_min = 1.0 / (0.010 * np.maximum(wind_ms, 0.2))
    # Linearized Penman aerodynamic term: [gamma / (delta + gamma)] * (rho*cp/gamma) * dVPD / ra
    # = (rho * cp / (delta + gamma)) * dVPD / ra
    dle_open = (rho_a * CP_AIR / (delta + gamma)) * (vpd_dry_pa - vpd_hum_pa) / ra_min
    return float(np.mean(dle_open))


def _extract_variant(run: RunResult, probe: ProbeSpec) -> tuple[dict | None, str | None]:
    w = make_window(run, probe)
    req_forcing = ("pr", "tas", "rsds", "rlds", "huss", "sfcWind", "ps")
    req_out = ("evspsbl", "hfls", "hfss", "hfg", "rlus", "ts")
    for col in req_forcing:
        if col not in w.forcing.columns:
            return None, f"missing forcing column '{col}'"
    for col in req_out:
        if col not in w.table.columns:
            return None, f"missing output column '{col}'"

    data = {f"f_{c}": np.asarray(w.forcing[c], dtype=float) for c in req_forcing}
    if "pet" in w.forcing.columns:
        data["f_pet"] = np.asarray(w.forcing["pet"], dtype=float)
    for c in req_out:
        data[c] = np.asarray(w.table[c], dtype=float)

    for key, arr in data.items():
        if not np.isfinite(arr).all():
            return None, f"non-finite values in '{key}'"

    es = _saturation_vapor_pressure_pa(data["f_tas"])
    ea = _vapor_pressure_pa(data["f_huss"], data["f_ps"])
    vpd = es - ea
    if (ea <= 0.0).any() or (vpd <= 0.0).any():
        return None, (
            f"Clausius-Clapeyron sub-saturation violated "
            f"(min ea={float(ea.min()):.2f} Pa, min VPD={float(vpd.min()):.2f} Pa)"
        )
    if (data["f_sfcWind"] <= 0.0).any():
        return None, "non-positive wind speed in forcing"

    data["es"] = es
    data["ea"] = ea
    data["vpd"] = vpd
    return data, None


@criterion("penman_monteith_vpd_response", paired=True)
def penman_monteith_vpd_response(
    runs: dict[str, RunResult], probe: ProbeSpec, params: dict
) -> CriterionResult:
    """Verify Penman-Monteith VPD/wind evaporation response and First-Law closure."""
    hum_name = str(params.get("humid", "humid"))
    dry_name = str(params.get("dry_air", "dry_air"))
    win_name = str(params.get("windy_dry", "windy_dry"))

    min_vpd_ratio = float(params.get("min_vpd_ratio", 2.5))
    min_wind_ratio = float(params.get("min_wind_ratio", 2.0))
    max_e_share = float(params.get("max_energy_residual_share", 0.15))
    e_floor = float(params.get("energy_residual_floor", 5.0))
    min_vpd_le = float(params.get("min_vpd_le_gain", 10.0))
    max_vpd_h = float(params.get("max_vpd_h_change", -3.0))
    max_vpd_ts = float(params.get("max_vpd_ts_change", -0.25))
    min_wind_le = float(params.get("min_wind_le_gain", 8.0))
    max_open_factor = float(params.get("max_open_water_factor", 2.5))

    for vname in (hum_name, dry_name, win_name):
        if vname not in runs:
            return CriterionResult(
                name="penman_monteith_vpd_response",
                status=FAIL,
                message=f"missing required variant '{vname}'",
            )

    extracted = {}
    for label, vname in (("humid", hum_name), ("dry_air", dry_name), ("windy_dry", win_name)):
        res, err = _extract_variant(runs[vname], probe)
        if err is not None:
            return CriterionResult(
                name="penman_monteith_vpd_response",
                status=FAIL,
                threshold=min_vpd_le,
                message=f"{vname}: {err}",
            )
        extracted[label] = res

    hum = extracted["humid"]
    dry = extracted["dry_air"]
    win = extracted["windy_dry"]

    # Verify byte-identical shared background forcing across all three variants.
    for col in ("f_pr", "f_tas", "f_rsds", "f_rlds", "f_ps"):
        if not (
            np.allclose(hum[col], dry[col], rtol=1e-6, atol=1e-6)
            and np.allclose(dry[col], win[col], rtol=1e-6, atol=1e-6)
        ):
            return CriterionResult(
                name="penman_monteith_vpd_response",
                status=FAIL,
                message=f"shared forcing '{col[2:]}' differs across variants",
            )
    if (
        "f_pet" in hum
        and "f_pet" in dry
        and "f_pet" in win
        and not (
            np.allclose(hum["f_pet"], dry["f_pet"], rtol=1e-6, atol=1e-6)
            and np.allclose(dry["f_pet"], win["f_pet"], rtol=1e-6, atol=1e-6)
        )
    ):
        return CriterionResult(
            name="penman_monteith_vpd_response",
            status=FAIL,
            message="shared forcing 'pet' differs across variants",
        )

    # Verify VPD and wind perturbation magnitudes and orthogonality.
    vpd_ratio = float(dry["vpd"].mean() / hum["vpd"].mean())
    wind_ratio = float(win["f_sfcWind"].mean() / dry["f_sfcWind"].mean())
    if vpd_ratio < min_vpd_ratio:
        return CriterionResult(
            name="penman_monteith_vpd_response",
            status=FAIL,
            message=f"dry_air/humid VPD ratio {vpd_ratio:.2f} below {min_vpd_ratio:.2f}",
        )
    if wind_ratio < min_wind_ratio:
        return CriterionResult(
            name="penman_monteith_vpd_response",
            status=FAIL,
            message=f"windy_dry/dry_air wind ratio {wind_ratio:.2f} below {min_wind_ratio:.2f}",
        )

    # Perturbation means: VPD step (dry_air - humid) and wind step (windy_dry - dry_air).
    dle_vpd = float(np.mean(dry["hfls"] - hum["hfls"]))
    de_vpd = float(np.mean(dry["evspsbl"] - hum["evspsbl"]))
    dh_vpd = float(np.mean(dry["hfss"] - hum["hfss"]))
    dg_vpd = float(np.mean(dry["hfg"] - hum["hfg"]))
    drlu_vpd = float(np.mean(dry["rlus"] - hum["rlus"]))
    dts_vpd = float(np.mean(dry["ts"] - hum["ts"]))
    eres_vpd = dle_vpd + dh_vpd + dg_vpd + drlu_vpd

    dle_wind = float(np.mean(win["hfls"] - dry["hfls"]))
    de_wind = float(np.mean(win["evspsbl"] - dry["evspsbl"]))
    dh_wind = float(np.mean(win["hfss"] - dry["hfss"]))
    dg_wind = float(np.mean(win["hfg"] - dry["hfg"]))
    drlu_wind = float(np.mean(win["rlus"] - dry["rlus"]))
    dnon_le_wind = dh_wind + dg_wind + drlu_wind
    eres_wind = dle_wind + dnon_le_wind

    open_ceil = _open_water_vpd_aerodynamic_ceiling(
        dry["f_tas"], dry["f_ps"], dry["f_sfcWind"], dry["vpd"], hum["vpd"]
    )
    le_upper = max_open_factor * open_ceil

    diag = {
        "vpd_ratio": vpd_ratio,
        "wind_ratio": wind_ratio,
        "dle_vpd_wm2": dle_vpd,
        "de_vpd_mm_d": de_vpd,
        "dh_vpd_wm2": dh_vpd,
        "dg_vpd_wm2": dg_vpd,
        "drlu_vpd_wm2": drlu_vpd,
        "dts_vpd_k": dts_vpd,
        "energy_res_vpd_wm2": eres_vpd,
        "dle_wind_wm2": dle_wind,
        "de_wind_mm_d": de_wind,
        "dnon_le_wind_wm2": dnon_le_wind,
        "energy_res_wind_wm2": eres_wind,
        "open_water_ceiling_wm2": le_upper,
    }

    # 1. Albedo-free differential First-Law energy balance on both perturbations.
    lim_vpd = max(max_e_share * abs(dle_vpd), e_floor)
    if abs(eres_vpd) > lim_vpd:
        return CriterionResult(
            name="penman_monteith_vpd_response",
            status=FAIL,
            value=dle_vpd,
            threshold=min_vpd_le,
            message=(
                f"VPD differential First-Law energy residual {eres_vpd:+.2f} W m-2 "
                f"exceeds limit +/-{lim_vpd:.2f} W m-2 (dLE={dle_vpd:+.1f}, "
                f"dH={dh_vpd:+.1f}, dG={dg_vpd:+.1f}, dRlu={drlu_vpd:+.1f})"
            ),
            diagnostics=diag,
        )

    lim_wind = max(max_e_share * abs(dle_wind), e_floor)
    if abs(eres_wind) > lim_wind:
        return CriterionResult(
            name="penman_monteith_vpd_response",
            status=FAIL,
            value=dle_wind,
            threshold=min_wind_le,
            message=(
                f"wind differential First-Law energy residual {eres_wind:+.2f} W m-2 "
                f"exceeds limit +/-{lim_wind:.2f} W m-2 (dLE={dle_wind:+.1f}, "
                f"d(H+G+Rlu)={dnon_le_wind:+.1f})"
            ),
            diagnostics=diag,
        )

    # 2. VPD evaporative response, evaporative cooling, and open-water upper bound.
    if dle_vpd < min_vpd_le or de_vpd <= 0.0:
        return CriterionResult(
            name="penman_monteith_vpd_response",
            status=FAIL,
            value=dle_vpd,
            threshold=min_vpd_le,
            message=(
                f"higher VPD raised latent heat by only {dle_vpd:+.2f} W m-2 "
                f"(limit >={min_vpd_le:.1f} W m-2; dE={de_vpd:+.3f} mm/day)"
            ),
            diagnostics=diag,
        )

    if dle_vpd > le_upper:
        return CriterionResult(
            name="penman_monteith_vpd_response",
            status=FAIL,
            value=dle_vpd,
            threshold=le_upper,
            message=(
                f"VPD latent-heat jump {dle_vpd:+.1f} W m-2 exceeds Clausius-Clapeyron "
                f"open-water aerodynamic bound {le_upper:.1f} W m-2"
            ),
            diagnostics=diag,
        )

    if dh_vpd > max_vpd_h:
        return CriterionResult(
            name="penman_monteith_vpd_response",
            status=FAIL,
            value=dh_vpd,
            threshold=max_vpd_h,
            message=(
                f"higher VPD failed to reduce sensible heat flux "
                f"(dH={dh_vpd:+.2f} W m-2, limit <={max_vpd_h:.1f} W m-2)"
            ),
            diagnostics=diag,
        )

    if dts_vpd > max_vpd_ts:
        return CriterionResult(
            name="penman_monteith_vpd_response",
            status=FAIL,
            value=dts_vpd,
            threshold=max_vpd_ts,
            message=(
                f"higher VPD failed to cool skin temperature "
                f"(dTs={dts_vpd:+.3f} K, limit <={max_vpd_ts:.2f} K)"
            ),
            diagnostics=diag,
        )

    # 3. Wind aerodynamic conductance response at fixed dry VPD.
    if dle_wind < min_wind_le or de_wind <= 0.0:
        return CriterionResult(
            name="penman_monteith_vpd_response",
            status=FAIL,
            value=dle_wind,
            threshold=min_wind_le,
            message=(
                f"higher wind at dry VPD raised latent heat by only {dle_wind:+.2f} W m-2 "
                f"(limit >={min_wind_le:.1f} W m-2; dE={de_wind:+.3f} mm/day)"
            ),
            diagnostics=diag,
        )

    if dnon_le_wind >= 0.0:
        return CriterionResult(
            name="penman_monteith_vpd_response",
            status=FAIL,
            value=dnon_le_wind,
            threshold=0.0,
            message=(
                f"non-latent energy sinks (H+G+Rlu) did not fall under wind-driven "
                f"evaporation gain ({dnon_le_wind:+.2f} W m-2)"
            ),
            diagnostics=diag,
        )

    return CriterionResult(
        name="penman_monteith_vpd_response",
        status=PASS,
        value=dle_vpd,
        threshold=min_vpd_le,
        message=(
            f"VPD dLE={dle_vpd:+.1f} W m-2, dH={dh_vpd:+.1f} W m-2, dTs={dts_vpd:+.2f} K; "
            f"wind dLE={dle_wind:+.1f} W m-2; First-Law res "
            f"{max(abs(eres_vpd), abs(eres_wind)):.2f} W m-2"
        ),
        diagnostics=diag,
    )
