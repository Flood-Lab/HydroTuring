"""Paired rainfall intermittency (storm concentration) water-partitioning check.

Under constant daily evaporative demand and identical total precipitation inside
every repeating block, concentrating rain from dispersed gentle showers into
intense storm spells saturates canopy interception, upper-soil storage, and
daily PET caps, shifting water from evaporation to runoff while conserving
differential mass across all reported stores.
"""

from __future__ import annotations

import numpy as np

from hydroturing.criteria.base import (
    FAIL,
    PASS,
    CriterionIncompatibleError,
    CriterionResult,
    criterion,
    make_window,
    refuse_non_finite,
    reported_states,
)
from hydroturing.protocol import RunResult
from hydroturing.spec import ProbeSpec

CRITERION_NAME = "rainfall_intermittency_response"


def _failure(message: str, **diagnostics) -> CriterionResult:
    return CriterionResult(
        name=CRITERION_NAME,
        status=FAIL,
        message=message,
        diagnostics=diagnostics,
    )


def _budget_terms(run: RunResult, probe: ProbeSpec):
    w = make_window(run, probe)
    for col in ("pr", "evspsbl", "mrro"):
        if col not in w.table.columns:
            return None, f"missing required output '{col}'"
    states = reported_states(w, probe)

    pr_f = w.forcing["pr"].to_numpy(dtype=float)
    pet_f = w.forcing["pet"].to_numpy(dtype=float)
    tas_f = w.forcing["tas"].to_numpy(dtype=float)
    evs = w.table["evspsbl"].to_numpy(dtype=float)
    mrro = w.table["mrro"].to_numpy(dtype=float)
    has_gwex = "gwex" in w.table.columns
    gwex = w.table["gwex"].to_numpy(dtype=float) if has_gwex else np.zeros(len(w.table))

    if not all(np.isfinite(x).all() for x in (pr_f, pet_f, tas_f)):
        return None, "non-finite forcing values in scored window"

    present_states = [s for s in states if s in w.table.columns]
    P = float(w.volume(pr_f).sum())
    E = float(w.volume(evs).sum())
    Q = float(w.volume(mrro).sum())
    G = float(w.volume(gwex).sum()) if has_gwex else 0.0
    s_init = w.storage_initial(tuple(present_states))
    s_end = float(w.storage(tuple(present_states))[-1]) if present_states else 0.0
    dS = s_end - s_init

    if not all(np.isfinite(x) for x in (P, E, Q, G, dS)):
        return None, "non-finite integrated water budget term"

    return {
        "window": w,
        "P": P,
        "E": E,
        "Q": Q,
        "G": G,
        "dS": dS,
        "off_demand": float(np.abs(w.volume(evs) - w.volume(pet_f)).sum()),
        "lowest_store": float(w.table[present_states].to_numpy().min()) if present_states else 0.0,
        "states": tuple(present_states),
    }, None


@criterion(CRITERION_NAME, paired=True)
def rainfall_intermittency_response(
    runs: dict[str, RunResult],
    probe: ProbeSpec,
    params: dict,
) -> CriterionResult:
    """Require storm concentration under constant PET to raise runoff and lower ET."""
    ctrl_name = str(params.get("control", "dispersed"))
    pert_name = str(params.get("perturbed", "concentrated"))
    for name in (ctrl_name, pert_name):
        if name not in runs:
            raise ValueError(f"{CRITERION_NAME} missing variant '{name}'")

    pair_threshold = float(params.get("pair_closure_threshold", 0.05))
    pair_floor = float(params.get("pair_closure_floor_mm", 1.0))
    min_runoff_share = float(params.get("min_runoff_share", 0.03))
    max_runoff_share = float(params.get("max_runoff_share", 1.0))
    max_evap_share = float(params.get("max_evap_share", -0.02))
    forcing_rtol = float(params.get("forcing_rtol", 1.0e-6))
    demand_share = float(params.get("at_demand_share", 0.05))

    if (
        not all(np.isfinite(x) for x in (
            pair_threshold, pair_floor, min_runoff_share,
            max_runoff_share, max_evap_share, forcing_rtol, demand_share,
        ))
        or pair_threshold < 0.0
        or pair_floor <= 0.0
        or min_runoff_share <= 0.0
        or max_runoff_share <= min_runoff_share
        or max_evap_share >= 0.0
        or forcing_rtol <= 0.0
        or demand_share < 0.0
    ):
        raise ValueError(f"{CRITERION_NAME} received invalid parameters")

    windows = {name: make_window(runs[name], probe) for name in (ctrl_name, pert_name)}
    stores = reported_states(windows[ctrl_name], probe)
    refused = refuse_non_finite(
        CRITERION_NAME, windows, ("evspsbl", "mrro", "gwex", *stores), initial=stores
    )
    if refused is not None:
        return refused

    ctrl, err_c = _budget_terms(runs[ctrl_name], probe)
    if err_c is not None:
        return _failure(f"{ctrl_name}: {err_c}", variant=ctrl_name)
    pert, err_p = _budget_terms(runs[pert_name], probe)
    if err_p is not None:
        return _failure(f"{pert_name}: {err_p}", variant=pert_name)

    w_c = ctrl["window"]
    w_p = pert["window"]
    if len(w_c.table) != len(w_p.table):
        raise ValueError(f"{CRITERION_NAME}: variant record lengths differ")

    # Check 4: pair-integrity guard on forcing (identical pet & tas day by day,
    # and identical total scored precipitation within forcing_rtol).
    for col in ("pet", "tas"):
        if not np.allclose(
            w_c.forcing[col].to_numpy(dtype=float),
            w_p.forcing[col].to_numpy(dtype=float),
            rtol=forcing_rtol,
            atol=1e-9,
        ):
            raise ValueError(
                f"{CRITERION_NAME}: '{col}' forcing differs between {ctrl_name!r} and {pert_name!r}"
            )

    P_disp = ctrl["P"]
    P_conc = pert["P"]
    if P_disp <= 0.0 or P_conc <= 0.0:
        return _failure("total scored precipitation must be positive", P_disp_mm=P_disp, P_conc_mm=P_conc)
    if abs(P_conc - P_disp) > forcing_rtol * max(P_disp, P_conc):
        raise ValueError(
            f"{CRITERION_NAME}: total scored precipitation differs between variants "
            f"({P_disp:.4f} mm vs {P_conc:.4f} mm)"
        )
    P = 0.5 * (P_disp + P_conc)

    dG = pert["G"] - ctrl["G"]
    dE = pert["E"] - ctrl["E"]
    dQ = pert["Q"] - ctrl["Q"]
    ddS = pert["dS"] - ctrl["dS"]
    R_pair = dG - dE - dQ - ddS
    pair_allowance = max(pair_threshold * P, pair_floor)

    extra_import = max(dG, 0.0)
    dQ_net = dQ - extra_import
    dQ_share = dQ_net / P
    dE_share = dE / P

    failures: list[str] = []

    # Check 1: paired differential mass closure.
    if abs(R_pair) > pair_allowance:
        failures.append(
            f"paired differential mass residual {abs(R_pair):.1f} mm "
            f"({abs(R_pair) / P:.2%} of P) exceeds {pair_allowance:.1f} mm allowed"
        )

    # Check 2: storm-concentration runoff increase (net of extra gwex import).
    if dQ_share < min_runoff_share:
        import_note = f" (after netting {extra_import:.1f} mm extra gwex import)" if extra_import > 0.0 else ""
        failures.append(
            f"concentrating rain changed net runoff by {dQ_share:+.2%} of P "
            f"({dQ_net:+.1f} mm){import_note}, below the +{min_runoff_share:.0%} floor"
        )
    elif dQ_share > max_runoff_share:
        failures.append(
            f"concentrating rain raised net runoff by {dQ_share:+.2%} of P, "
            f"above the +{max_runoff_share:.0%} upper bound"
        )

    # Check 3: storm-concentration evaporation decrease.
    if dE_share > max_evap_share:
        failures.append(
            f"concentrating rain changed evaporation by {dE_share:+.2%} of P "
            f"({dE:+.1f} mm), failing the <= {max_evap_share:+.0%} decrease bound"
        )

    # With evaporation at the demand in both runs, water hardly limits it and the timing
    # of the rain has almost nothing to act on. A response below the floors is then no
    # violation, and the seed cannot be judged. This excuses a small response only,
    # because the harness drops every result of a seed that is not judged. A shift the
    # wrong way, one fed by an extra import or paid from storage, an open budget and a
    # store below zero still fail.
    off_demand = max(ctrl["off_demand"], pert["off_demand"]) / P
    open_budget = max(abs(t["P"] + t["G"] - t["E"] - t["Q"] - t["dS"]) for t in (ctrl, pert))
    only_too_small = (
        dQ_share > -min_runoff_share
        and dE_share < -max_evap_share
        and extra_import < min_runoff_share * P
        and max(abs(R_pair), open_budget, abs(ddS)) <= pair_allowance
        and min(ctrl["lowest_store"], pert["lowest_store"]) >= -pair_floor
    )
    if failures and only_too_small and off_demand < demand_share:
        raise CriterionIncompatibleError(
            f"evaporation differs from the demand by at most {off_demand:.1%} of P in both "
            f"runs, so water hardly limits it and the timing of the rain has almost nothing "
            f"to act on (runoff changed by {dQ_share:+.2%} of P, evaporation by {dE_share:+.2%})"
        )

    ok = not failures
    message = (
        f"concentrating rain shifts runoff {dQ_share:+.1%} of P ({dQ_net:+.0f} mm) "
        f"and evaporation {dE_share:+.1%} of P ({dE:+.0f} mm); "
        f"paired residual {abs(R_pair):.1f} mm ({abs(R_pair) / P:.2%} of P)"
        if ok
        else "; ".join(failures)
    )
    return CriterionResult(
        name=CRITERION_NAME,
        status=PASS if ok else FAIL,
        value=dQ_share,
        threshold=min_runoff_share,
        message=message,
        diagnostics={
            "P_mm": P,
            "Q_dispersed_mm": ctrl["Q"],
            "Q_concentrated_mm": pert["Q"],
            "E_dispersed_mm": ctrl["E"],
            "E_concentrated_mm": pert["E"],
            "G_dispersed_mm": ctrl["G"],
            "G_concentrated_mm": pert["G"],
            "dS_dispersed_mm": ctrl["dS"],
            "dS_concentrated_mm": pert["dS"],
            "dQ_mm": dQ,
            "dQ_net_mm": dQ_net,
            "dQ_net_share": dQ_share,
            "dE_mm": dE,
            "dE_share": dE_share,
            "extra_gwex_import_mm": extra_import,
            "R_pair_mm": R_pair,
            "pair_allowance_mm": pair_allowance,
        },
    )
