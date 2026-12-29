"""Infiltration ponding transition and wetting-front flux conservation criterion.

Tests whether a catchment transitions nonlinearly from pre-ponding infiltration
to accelerating post-ponding runoff under an isolated steady storm, yields a
higher event runoff ratio above ponding than below it, and maintains monotone
cumulative infiltration without losing wetting-front mass.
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
    storage_at,
)
from hydroturing.protocol import RunResult
from hydroturing.spec import ProbeSpec


def _phase_slice(labels: np.ndarray, phase: str) -> tuple[int, int]:
    idx = np.flatnonzero(labels == phase)
    if len(idx) == 0:
        raise ValueError(f"infiltration_ponding: missing '_phase' label '{phase}'")
    expected = np.arange(idx[0], idx[0] + len(idx))
    if not np.array_equal(idx, expected):
        raise ValueError(f"infiltration_ponding: '_phase' label '{phase}' is not contiguous")
    return int(idx[0]), int(idx[-1] + 1)


def _check_finite(table, columns: tuple[str, ...], variant: str) -> str | None:
    for col in columns:
        if col not in table.columns:
            return f"variant '{variant}' is missing column '{col}'"
        arr = np.asarray(table[col], dtype=float)
        if not np.isfinite(arr).all():
            return f"variant '{variant}' has non-finite values in '{col}'"
    return None


@criterion("infiltration_ponding", paired=True)
def infiltration_ponding(
    runs: dict[str, RunResult], probe: ProbeSpec, params: dict
) -> CriterionResult:
    """Verify wetting-front ponding acceleration, intensity threshold jump, and
    monotone cumulative infiltration across paired steady-storm variants."""
    pond_name = str(params.get("ponding", "ponding"))
    sub_name = str(params.get("sub_ponding", "sub_ponding"))
    early_label = str(params.get("early_phase", "early_storm"))
    late_label = str(params.get("late_phase", "late_storm"))
    recess_label = str(params.get("recession_phase", "recession"))
    tail_days = int(params.get("tail_days", 5))

    min_early_inf = float(params.get("min_early_infiltration_share", 0.15))
    min_accel = float(params.get("min_within_storm_accel", 0.08))
    min_jump = float(params.get("min_ponding_jump", 0.10))
    max_inf_drop = float(params.get("max_infiltration_drop_tol", 0.05))
    ratio_floor = float(params.get("intensity_ratio_floor", 2.5))

    for name in (pond_name, sub_name):
        if name not in runs:
            raise ValueError(f"infiltration_ponding: missing variant '{name}'")

    w_pond = make_window(runs[pond_name], probe)
    w_sub = make_window(runs[sub_name], probe)

    if len(w_pond.forcing) != len(w_sub.forcing):
        raise ValueError("infiltration_ponding: variant forcing lengths differ")
    if "_phase" not in w_pond.forcing.columns or "_phase" not in w_sub.forcing.columns:
        raise ValueError("infiltration_ponding: generator must provide '_phase'")

    # Verify identical background forcing and phase labels across variants.
    labels_p = w_pond.forcing["_phase"].astype(str).to_numpy()
    labels_s = w_sub.forcing["_phase"].astype(str).to_numpy()
    if not np.array_equal(labels_p, labels_s):
        raise ValueError("infiltration_ponding: variant '_phase' labels disagree")
    for col in ("tas", "pet"):
        if col in w_pond.forcing.columns and col in w_sub.forcing.columns:
            a = np.asarray(w_pond.forcing[col], dtype=float)
            b = np.asarray(w_sub.forcing[col], dtype=float)
            if not np.allclose(a, b, rtol=1e-9, atol=1e-9):
                raise ValueError(
                    f"infiltration_ponding: forcing '{col}' differs across variants"
                )

    e0, e1 = _phase_slice(labels_p, early_label)
    l0, l1 = _phase_slice(labels_p, late_label)
    r0, r1 = _phase_slice(labels_p, recess_label)
    if l0 != e1 or r0 != l1:
        raise ValueError(
            "infiltration_ponding: early_storm, late_storm, and recession must be adjacent"
        )

    pr_p = w_pond.volume(w_pond.forcing["pr"])
    pr_s = w_sub.volume(w_sub.forcing["pr"])
    if not (np.isfinite(pr_p).all() and np.isfinite(pr_s).all()):
        raise ValueError("infiltration_ponding: non-finite precipitation forcing")

    # Storm must be steady within early_storm + late_storm and dry outside.
    for vname, pr_arr in ((pond_name, pr_p), (sub_name, pr_s)):
        storm_rates = pr_arr[e0:l1]
        if np.any(storm_rates <= 0.0):
            raise ValueError(f"infiltration_ponding: non-positive storm rain in '{vname}'")
        if not np.allclose(storm_rates, storm_rates[0], rtol=1e-5, atol=1e-6):
            raise ValueError(f"infiltration_ponding: storm rain is not constant in '{vname}'")
        outside = np.concatenate([pr_arr[:e0], pr_arr[l1:]])
        if np.any(outside > 1e-9):
            raise ValueError(f"infiltration_ponding: non-zero rain outside storm in '{vname}'")

    p_early = float(pr_p[e0:e1].sum())
    p_late = float(pr_p[l0:l1].sum())
    p_pond = float(pr_p[e0:l1].sum())
    p_sub = float(pr_s[e0:l1].sum())
    intensity_ratio = float(pr_p[e0] / pr_s[e0])
    if intensity_ratio < ratio_floor:
        raise ValueError(
            f"infiltration_ponding: intensity ratio {intensity_ratio:.2f} below {ratio_floor:.2f}"
        )

    states_p = reported_states(w_pond, probe)
    states_s = reported_states(w_sub, probe)
    req_cols_p = tuple(dict.fromkeys(("pr", "evspsbl", "mrro") + states_p))
    req_cols_s = tuple(dict.fromkeys(("pr", "evspsbl", "mrro") + states_s))
    for vname, win, cols in (
        (pond_name, w_pond, req_cols_p),
        (sub_name, w_sub, req_cols_s),
    ):
        err = _check_finite(win.table, cols, vname)
        if err is not None:
            return CriterionResult(name="infiltration_ponding", status=FAIL, message=err)
        if not np.isfinite(win.storage_initial(states_p if vname == pond_name else states_s)):
            return CriterionResult(
                name="infiltration_ponding",
                status=FAIL,
                message=f"variant '{vname}' has non-finite initial storage",
            )

    q_p = w_pond.volume(w_pond.table["mrro"])
    e_p = w_pond.volume(w_pond.table["evspsbl"])
    s_p = w_pond.storage(states_p)

    q_s = w_sub.volume(w_sub.table["mrro"])

    # 1. Early-storm wetting-front infiltration and cumulative infiltration monotonicity.
    s_before_storm = storage_at(w_pond, states_p, e0)
    s_after_early = float(s_p[e1 - 1])
    s_after_late = float(s_p[l1 - 1])

    f_early = (s_after_early - s_before_storm) + float(e_p[e0:e1].sum())
    f_late = (s_after_late - s_after_early) + float(e_p[l0:l1].sum())
    f_storm = f_early + f_late

    early_inf_share = f_early / p_early
    late_inf_share = f_late / p_late
    inf_share_drop = early_inf_share - late_inf_share
    cum_inf_drop = (f_early - f_storm) / p_early  # positive only if cumulative F decreased

    # 2. Within-storm wetting-front runoff acceleration (ponding variant).
    c_early = float(q_p[e0:e1].sum()) / p_early
    c_late = float(q_p[l0:l1].sum()) / p_late
    within_accel = c_late - c_early

    # 3. Sub-ponding to ponding threshold jump over storm + routing tail window.
    tail_end = min(r0 + max(tail_days, 0), r1)
    c_pond_win = float(q_p[e0:tail_end].sum()) / p_pond
    c_sub_win = float(q_s[e0:tail_end].sum()) / p_sub
    ponding_jump = c_pond_win - c_sub_win

    failures: list[str] = []
    if early_inf_share < min_early_inf:
        failures.append(
            f"early infiltration share {early_inf_share:.3f} < {min_early_inf:.3f}"
        )
    if cum_inf_drop > max_inf_drop:
        failures.append(
            f"cumulative storm infiltration dropped by {cum_inf_drop:.3f} of early rain "
            f"(limit {max_inf_drop:.3f})"
        )
    if inf_share_drop <= 0.0:
        failures.append(
            f"infiltration share did not decline across constant-rate storm "
            f"(early={early_inf_share:.3f}, late={late_inf_share:.3f})"
        )
    if within_accel < min_accel:
        failures.append(
            f"within-storm runoff acceleration {within_accel:+.3f} < {min_accel:.3f} "
            f"(C_early={c_early:.3f}, C_late={c_late:.3f})"
        )
    if ponding_jump < min_jump:
        failures.append(
            f"ponding-threshold runoff-ratio jump {ponding_jump:+.3f} < {min_jump:.3f} "
            f"(C_pond={c_pond_win:.3f}, C_sub={c_sub_win:.3f})"
        )

    ok = len(failures) == 0
    # Normalized worst margin against the two core physical thresholds (> 0 means pass,
    # reported value = min(within_accel, ponding_jump) against min(min_accel, min_jump)).
    value = min(within_accel, ponding_jump)
    threshold = min(min_accel, min_jump)
    message = (
        f"accel={within_accel:+.3f} (>={min_accel:.2f}), "
        f"jump={ponding_jump:+.3f} (>={min_jump:.2f}), "
        f"early_infilt={early_inf_share:.3f} (>={min_early_inf:.2f})"
        if ok
        else "; ".join(failures)
    )
    return CriterionResult(
        name="infiltration_ponding",
        status=PASS if ok else FAIL,
        value=value,
        threshold=threshold,
        message=message,
        diagnostics={
            "c_early": c_early,
            "c_late": c_late,
            "within_storm_accel": within_accel,
            "c_pond_win": c_pond_win,
            "c_sub_win": c_sub_win,
            "ponding_jump": ponding_jump,
            "early_infiltration_share": early_inf_share,
            "late_infiltration_share": late_inf_share,
            "infiltration_share_drop": inf_share_drop,
            "cumulative_infiltration_drop": cum_inf_drop,
            "intensity_ratio": intensity_ratio,
        },
    )
