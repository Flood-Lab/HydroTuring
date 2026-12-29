#!/usr/bin/env python3
"""Coupled nonlinear Penman-Monteith surface energy and water balance model."""

from __future__ import annotations

import argparse
import csv
import json
import math
import time
from pathlib import Path

MODEL = {"name": "reference_penman_monteith", "version": "1.0.0"}

EPSILON_WATER = 0.62198
R_DRY = 287.05
CP_AIR = 1004.67
SIGMA_SB = 5.670374419e-8
SECONDS_PER_HOUR = 3600.0
SECONDS_PER_DAY = 86400.0


def es_pa(t_k: float) -> float:
    t_c = t_k - 273.15
    return 610.94 * math.exp((17.625 * t_c) / (t_c + 243.04))


def des_dt(t_k: float) -> float:
    t_c = t_k - 273.15
    es = es_pa(t_k)
    return es * 17.625 * 243.04 / ((t_c + 243.04) ** 2)


def ea_from_huss(huss: float, ps_pa: float) -> float:
    return (huss * ps_pa) / (EPSILON_WATER + (1.0 - EPSILON_WATER) * huss)


def lambda_v(tas_c: float) -> float:
    return 2.501e6 - 2361.0 * tas_c


def solve_column(
    forcing_rows: list[dict[str, str]],
    static: dict,
    *,
    mode: str = "exact",
    rs_s_m: float = 30.0,
    ch_coeff: float = 0.0045,
) -> list[dict[str, str]]:
    """Advance coupled hourly Penman-Monteith energy and bucket water balance.

    Modes:
    - ``exact``: full coupled Clausius-Clapeyron + wind + First-Law balance.
    - ``vpd_blind``: Priestley-Taylor equilibrium LE ignoring ``huss`` and ``sfcWind``.
    - ``wind_blind``: exact VPD response with hardcoded wind ``u = 2.0 m/s``.
    - ``vpd_inverted``: replaces RH with ``1 - RH`` so humid air evaporates more.
    - ``energy_unbalanced``: exact LE/ET response while H, G, Rlu, Ts stay fixed
      at a reference atmosphere (RH = 0.60, u = 2.0 m/s).
    """
    eps = float(static["eps"])
    soil_cap = float(static.get("soil_capacity_mm", 300.0))
    albedo = 0.22
    c_soil = 2.0e5  # J m-2 K-1
    k_soil = 10.0  # W m-2 K-1
    dt_s = SECONDS_PER_HOUR
    dt_days = dt_s / SECONDS_PER_DAY
    g_eff = (c_soil * k_soil) / (c_soil + dt_s * k_soil)

    mrso = 0.85 * soil_cap
    t_soil = float(static.get("soil_temperature_initial", 295.15))
    t_soil_ref = t_soil

    def _solve_step(
        rsds: float,
        rlds: float,
        tas_c: float,
        ps_pa: float,
        ea_in: float,
        wind_in: float,
        t_g_prev: float,
        *,
        pt_only: bool = False,
    ) -> tuple[float, float, float, float, float, float]:
        ta_k = tas_c + 273.15
        rho_a = ps_pa / (R_DRY * ta_k)
        lam = lambda_v(tas_c)
        gamma = (CP_AIR * ps_pa) / (EPSILON_WATER * lam)
        ra = 1.0 / (ch_coeff * max(wind_in, 0.2))
        r_sw_abs = (1.0 - albedo) * rsds

        if pt_only:
            delta_a = des_dt(ta_k)
            pt_frac = 1.15 * delta_a / (delta_a + gamma)
            # Couple PT latent heat with radiative, sensible, and ground balance.
            ts = ta_k
            for _ in range(30):
                rlu = eps * SIGMA_SB * (ts ** 4) + (1.0 - eps) * rlds
                drlu = 4.0 * eps * SIGMA_SB * (ts ** 3)
                g_flux = g_eff * (ts - t_g_prev)
                rn = r_sw_abs + rlds - rlu
                le = max(0.0, pt_frac * max(rn - g_flux, 0.0))
                dle_dts = -pt_frac * (drlu + g_eff) if (rn - g_flux) > 0.0 else 0.0
                h_flux = rho_a * CP_AIR * (ts - ta_k) / ra
                dh_dts = rho_a * CP_AIR / ra
                res = r_sw_abs + rlds - rlu - h_flux - le - g_flux
                dres = -(drlu + dh_dts + dle_dts + g_eff)
                step = res / dres
                ts -= step
                if abs(step) < 1e-10:
                    break
            rlu = eps * SIGMA_SB * (ts ** 4) + (1.0 - eps) * rlds
            g_flux = g_eff * (ts - t_g_prev)
            rn = r_sw_abs + rlds - rlu
            le = max(0.0, pt_frac * max(rn - g_flux, 0.0))
            h_flux = rho_a * CP_AIR * (ts - ta_k) / ra
            t_g_new = (c_soil * t_g_prev + dt_s * k_soil * ts) / (c_soil + dt_s * k_soil)
            return ts, rlu, h_flux, le, g_flux, t_g_new

        ts = ta_k
        g_le = (rho_a * CP_AIR) / (gamma * (ra + rs_s_m))
        g_h = (rho_a * CP_AIR) / ra
        for _ in range(30):
            rlu = eps * SIGMA_SB * (ts ** 4) + (1.0 - eps) * rlds
            drlu = 4.0 * eps * SIGMA_SB * (ts ** 3)
            h_flux = g_h * (ts - ta_k)
            le = g_le * (es_pa(ts) - ea_in)
            dle = g_le * des_dt(ts)
            g_flux = g_eff * (ts - t_g_prev)
            res = r_sw_abs + rlds - rlu - h_flux - le - g_flux
            dres = -(drlu + g_h + dle + g_eff)
            step = res / dres
            ts -= step
            if abs(step) < 1e-10:
                break
        rlu = eps * SIGMA_SB * (ts ** 4) + (1.0 - eps) * rlds
        h_flux = g_h * (ts - ta_k)
        le = g_le * (es_pa(ts) - ea_in)
        g_flux = g_eff * (ts - t_g_prev)
        t_g_new = (c_soil * t_g_prev + dt_s * k_soil * ts) / (c_soil + dt_s * k_soil)
        return ts, rlu, h_flux, le, g_flux, t_g_new

    out_rows: list[dict[str, str]] = []
    for row in forcing_rows:
        pr = float(row["pr"])
        tas_c = float(row["tas"])
        rsds = float(row["rsds"])
        rlds = float(row["rlds"])
        huss = float(row["huss"])
        wind = float(row["sfcWind"])
        ps_pa = float(row["ps"])
        ea = ea_from_huss(huss, ps_pa)
        lam = lambda_v(tas_c)

        if mode == "exact":
            ts, rlu, h_flux, le, g_flux, t_soil = _solve_step(
                rsds, rlds, tas_c, ps_pa, ea, wind, t_soil
            )
        elif mode == "vpd_blind":
            ts, rlu, h_flux, le, g_flux, t_soil = _solve_step(
                rsds, rlds, tas_c, ps_pa, ea, 2.0, t_soil, pt_only=True
            )
        elif mode == "wind_blind":
            ts, rlu, h_flux, le, g_flux, t_soil = _solve_step(
                rsds, rlds, tas_c, ps_pa, ea, 2.0, t_soil
            )
        elif mode == "vpd_inverted":
            es_air = es_pa(tas_c + 273.15)
            rh = max(0.05, min(0.95, ea / es_air))
            ea_inv = (1.0 - rh) * es_air
            ts, rlu, h_flux, le, g_flux, t_soil = _solve_step(
                rsds, rlds, tas_c, ps_pa, ea_inv, wind, t_soil
            )
        elif mode == "energy_unbalanced":
            _, _, _, le, _, t_soil = _solve_step(
                rsds, rlds, tas_c, ps_pa, ea, wind, t_soil
            )
            ea_ref = 0.60 * es_pa(tas_c + 273.15)
            ts, rlu, h_flux, _, g_flux, t_soil_ref = _solve_step(
                rsds, rlds, tas_c, ps_pa, ea_ref, 2.0, t_soil_ref
            )
        else:
            raise ValueError(f"unknown mode: {mode}")

        # Water balance strictly consistent with latent heat flux hfls = lam * E.
        evspsbl = le * SECONDS_PER_DAY / lam
        avail_rate = mrso / dt_days + pr
        if evspsbl > avail_rate:
            evspsbl = avail_rate
            le = evspsbl * lam / SECONDS_PER_DAY

        mrso_new = mrso + (pr - evspsbl) * dt_days
        if mrso_new > soil_cap:
            mrro = (mrso_new - soil_cap) / dt_days
            mrso = soil_cap
        else:
            mrro = 0.0
            mrso = max(0.0, mrso_new)

        out_rows.append(
            {
                "time": row["time"],
                "pr": row["pr"],
                "evspsbl": f"{evspsbl:.10f}",
                "mrro": f"{mrro:.10f}",
                "hfls": f"{le:.10f}",
                "hfss": f"{h_flux:.10f}",
                "hfg": f"{g_flux:.10f}",
                "rlus": f"{rlu:.10f}",
                "mrso": f"{mrso:.10f}",
                "snw": "0.0",
                "canopy": "0.0",
                "ts": f"{ts:.10f}",
            }
        )
    return out_rows


def run_adapter(request_path: Path, model_meta: dict, mode: str = "exact") -> None:
    t0 = time.monotonic()
    req_path = request_path.resolve()
    io_dir = req_path.parent
    req = json.loads(req_path.read_text(encoding="utf-8"))
    static = json.loads((io_dir / req["input"]["static"]).read_text(encoding="utf-8"))
    with open(io_dir / req["input"]["forcing"], newline="", encoding="utf-8") as fh:
        forcing_rows = list(csv.DictReader(fh))

    out_rows = solve_column(forcing_rows, static, mode=mode)

    out_path = io_dir / req["output"]["table"]
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "time",
        "pr",
        "evspsbl",
        "mrro",
        "hfls",
        "hfss",
        "hfg",
        "rlus",
        "mrso",
        "snw",
        "canopy",
        "ts",
    ]
    with open(out_path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        writer.writerows(out_rows)

    meta = {
        "model": model_meta,
        "case_id": req["case_id"],
        "status": "ok",
        "n_steps": len(out_rows),
        "wall_seconds": round(time.monotonic() - t0, 4),
    }
    (io_dir / req["output"]["run"]).write_text(json.dumps(meta, indent=2), encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--request", required=True)
    args = parser.parse_args()
    run_adapter(Path(args.request), MODEL, mode="exact")


if __name__ == "__main__":
    main()
