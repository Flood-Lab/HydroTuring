"""Second-order precipitation convexity / evaporation concavity criterion.

Tests the Budyko water-to-energy transition across three symmetrically scaled
precipitation runs (`high`, `mid`, `low`) sharing identical warm air temperature,
potential evaporation and spinup:

    d2X = X_high - 2 * X_mid + X_low

Because d2P == 0 identically while dP = P_high - P_mid = P_mid - P_low > 0:

1. Second-order differential mass closure across all reported water stores and
   optional external exchange (`gwex`) must hold within `max(closure_threshold * dP, closure_floor_mm)`.
2. Marginal runoff ratio must rise from the dry side to the wet side
   (runoff convexity, net of any positive second-order `gwex` import):
   `kappa_Q = (d2Q - max(d2G, 0)) / dP >= min_runoff_convexity`.
3. Marginal evaporation ratio must fall from the dry side to the wet side
   (evaporation concavity):
   `kappa_E = d2E / dP <= -min_evap_concavity`.
"""

from __future__ import annotations

import math

import numpy as np
import pandas as pd

from hydroturing.criteria.base import (
    FAIL,
    PASS,
    CriterionResult,
    criterion,
    make_window,
    reported_states,
)
from hydroturing.criteria.closure import term_depth
from hydroturing.criteria.response import lookup
from hydroturing.protocol import RunResult
from hydroturing.spec import ProbeSpec


def _finite_numeric(series: pd.Series, label: str) -> np.ndarray | str:
    """Return a finite float array or a descriptive error message."""
    values = pd.to_numeric(series, errors="coerce").to_numpy(dtype=float)
    bad = int((~np.isfinite(values)).sum())
    if bad:
        return f"{label} has {bad} non-finite value(s)"
    return values


def _check_states_finite(window, states: tuple[str, ...], variant: str) -> tuple[float, str | None]:
    """Return total storage change over the window, rejecting holes or overflow."""
    if not states:
        return 0.0, None
    start_total = 0.0
    end_total = 0.0
    for state in states:
        vals = _finite_numeric(window.table[state], f"{variant}.{state}")
        if isinstance(vals, str):
            return 0.0, vals
        if state not in window.state0.index:
            return 0.0, f"{variant}.{state} missing from initial state row"
        raw_init = pd.to_numeric(pd.Series([window.state0[state]]), errors="coerce").iloc[0]
        init_val = float(raw_init)
        if not math.isfinite(init_val):
            return 0.0, f"{variant}.{state} has non-finite initial state"
        end_val = float(vals[-1])
        start_total += init_val
        end_total += end_val
    delta_s = end_total - start_total
    if not math.isfinite(delta_s):
        return 0.0, f"{variant} storage change overflowed"
    return delta_s, None


def _budget_terms(
    run: RunResult, probe: ProbeSpec, variant: str
) -> dict[str, float | np.ndarray] | str:
    """Extract integrated depths and forcing arrays for one variant."""
    w = make_window(run, probe)
    for col in ("pr", "pet", "tas"):
        if col not in w.forcing.columns:
            raise ValueError(f"runoff_convexity_response requires forcing column '{col}'")
    for col in ("evspsbl", "mrro"):
        if col not in w.table.columns:
            raise ValueError(f"runoff_convexity_response requires output column '{col}'")

    pr_f = _finite_numeric(w.forcing["pr"], f"{variant}.forcing.pr")
    if isinstance(pr_f, str):
        return pr_f
    pet_f = _finite_numeric(w.forcing["pet"], f"{variant}.forcing.pet")
    if isinstance(pet_f, str):
        return pet_f
    tas_f = _finite_numeric(w.forcing["tas"], f"{variant}.forcing.tas")
    if isinstance(tas_f, str):
        return tas_f

    evap_raw = _finite_numeric(w.table["evspsbl"], f"{variant}.evspsbl")
    if isinstance(evap_raw, str):
        return evap_raw
    runoff_raw = _finite_numeric(w.table["mrro"], f"{variant}.mrro")
    if isinstance(runoff_raw, str):
        return runoff_raw

    pr_depth = float(term_depth(run, w, "pr", w.forcing["pr"], f"{variant} pr").sum())
    evap_depth = float(term_depth(run, w, "evspsbl", w.table["evspsbl"], f"{variant} evspsbl").sum())
    runoff_depth = float(term_depth(run, w, "mrro", w.table["mrro"], f"{variant} mrro").sum())

    if "gwex" in w.table.columns:
        gwex_raw = _finite_numeric(w.table["gwex"], f"{variant}.gwex")
        if isinstance(gwex_raw, str):
            return gwex_raw
        gwex_depth = float(term_depth(run, w, "gwex", w.table["gwex"], f"{variant} gwex").sum())
    else:
        gwex_depth = 0.0

    states = reported_states(w, probe)
    delta_s, err = _check_states_finite(w, states, variant)
    if err is not None:
        return err

    for label, val in (
        ("pr", pr_depth),
        ("evspsbl", evap_depth),
        ("mrro", runoff_depth),
        ("gwex", gwex_depth),
        ("delta_s", delta_s),
    ):
        if not math.isfinite(val):
            return f"{variant}.{label} integrated sum overflowed"

    return {
        "n": float(len(w.table)),
        "pet_arr": pet_f,
        "tas_arr": tas_f,
        "P": pr_depth,
        "E": evap_depth,
        "Q": runoff_depth,
        "G": gwex_depth,
        "dS": delta_s,
    }


@criterion("runoff_convexity_response", paired=True)
def runoff_convexity_response(
    runs: dict[str, RunResult], probe: ProbeSpec, params: dict
) -> CriterionResult:
    """Verify second-order water-budget closure, runoff convexity, and ET concavity."""
    high_name = str(params.get("high", "high"))
    mid_name = str(params.get("mid", "mid"))
    low_name = str(params.get("low", "low"))
    min_runoff_convexity = float(params.get("min_runoff_convexity", 0.05))
    min_evap_concavity = float(params.get("min_evap_concavity", 0.05))
    closure_threshold = float(params.get("closure_threshold", 0.05))
    closure_floor_mm = float(params.get("closure_floor_mm", 1.0))
    forcing_rtol = float(params.get("forcing_rtol", 1.0e-6))

    high_run = lookup(runs, high_name, "high")
    mid_run = lookup(runs, mid_name, "mid")
    low_run = lookup(runs, low_name, "low")

    extracted = {}
    for key, name, run in (("high", high_name, high_run), ("mid", mid_name, mid_run), ("low", low_name, low_run)):
        res = _budget_terms(run, probe, name)
        if isinstance(res, str):
            return CriterionResult(
                "runoff_convexity_response",
                FAIL,
                res,
                threshold=min_runoff_convexity,
            )
        extracted[key] = res

    h, m, lo = extracted["high"], extracted["mid"], extracted["low"]

    # Triplet integrity guards: identical window length, identical pet and tas,
    # and strictly symmetric precipitation steps (d2P == 0).
    if not (h["n"] == m["n"] == lo["n"]):
        raise ValueError(
            f"variants '{high_name}', '{mid_name}', '{low_name}' produced different window lengths"
        )
    for col in ("pet_arr", "tas_arr"):
        ref = m[col]
        scale = max(float(np.abs(ref).max()), 1.0)
        for name, item in ((high_name, h), (low_name, lo)):
            diff = float(np.abs(item[col] - ref).max())
            if diff > forcing_rtol * scale:
                raise ValueError(
                    f"variant '{name}' differs from '{mid_name}' in {col[:-4]} by {diff:.4g}"
                )

    dp_hi = float(h["P"]) - float(m["P"])
    dp_lo = float(m["P"]) - float(lo["P"])
    if dp_hi <= 0.0 or dp_lo <= 0.0:
        raise ValueError(
            f"precipitation must rise strictly from '{low_name}' to '{mid_name}' to '{high_name}' "
            f"(got dP_lo={dp_lo:.4g} mm, dP_hi={dp_hi:.4g} mm)"
        )
    dp = 0.5 * (dp_hi + dp_lo)
    d2_p = float(h["P"]) - 2.0 * float(m["P"]) + float(lo["P"])
    if abs(d2_p) > forcing_rtol * dp:
        raise ValueError(
            f"precipitation scaling is not symmetric: d2P={d2_p:.4g} mm against step dP={dp:.4g} mm"
        )

    # Discrete second differences d2X = X_high - 2 * X_mid + X_low.
    d2_q = float(h["Q"]) - 2.0 * float(m["Q"]) + float(lo["Q"])
    d2_e = float(h["E"]) - 2.0 * float(m["E"]) + float(lo["E"])
    d2_g = float(h["G"]) - 2.0 * float(m["G"]) + float(lo["G"])
    d2_ds = float(h["dS"]) - 2.0 * float(m["dS"]) + float(lo["dS"])

    r_curv = d2_p + d2_g - d2_e - d2_q - d2_ds
    closure_allowance = max(closure_threshold * dp, closure_floor_mm)
    closure_ratio = abs(r_curv) / closure_allowance

    gwex_import_curv = max(d2_g, 0.0)
    kappa_q = (d2_q - gwex_import_curv) / dp
    kappa_e = d2_e / dp

    dq_dry = (float(m["Q"]) - float(lo["Q"])) / dp
    dq_wet = (float(h["Q"]) - float(m["Q"])) / dp
    de_dry = (float(m["E"]) - float(lo["E"])) / dp
    de_wet = (float(h["E"]) - float(m["E"])) / dp

    failures: list[str] = []
    if abs(r_curv) > closure_allowance:
        failures.append(
            f"second-order water budget residual {r_curv:+.2f} mm exceeds allowance "
            f"{closure_allowance:.2f} mm ({100.0 * abs(r_curv) / dp:.2f}% of dP)"
        )
    if kappa_q < min_runoff_convexity:
        failures.append(
            f"runoff convexity kappa_Q={kappa_q:+.4f} is below required "
            f"+{min_runoff_convexity:.4f} (dry slope {dq_dry:.3f}, wet slope {dq_wet:.3f})"
        )
    if kappa_e > -min_evap_concavity:
        failures.append(
            f"evaporation concavity kappa_E={kappa_e:+.4f} exceeds required "
            f"-{min_evap_concavity:.4f} (dry slope {de_dry:.3f}, wet slope {de_wet:.3f})"
        )

    summary = (
        f"kappa_Q={kappa_q:+.4f} (dry {dq_dry:.3f} -> wet {dq_wet:.3f}), "
        f"kappa_E={kappa_e:+.4f} (dry {de_dry:.3f} -> wet {de_wet:.3f}), "
        f"|R_curv|={abs(r_curv):.2f} mm ({100.0 * abs(r_curv) / dp:.2f}% of dP)"
    )

    return CriterionResult(
        "runoff_convexity_response",
        FAIL if failures else PASS,
        "; ".join(failures) if failures else summary,
        value=kappa_q,
        threshold=min_runoff_convexity,
        diagnostics={
            "dp_mm": dp,
            "d2_p_mm": d2_p,
            "d2_q_mm": d2_q,
            "d2_e_mm": d2_e,
            "d2_g_mm": d2_g,
            "d2_ds_mm": d2_ds,
            "r_curv_mm": r_curv,
            "closure_allowance_mm": closure_allowance,
            "closure_ratio": closure_ratio,
            "kappa_q": kappa_q,
            "kappa_e": kappa_e,
            "dq_dry": dq_dry,
            "dq_wet": dq_wet,
            "de_dry": de_dry,
            "de_wet": de_wet,
        },
    )
