"""Counterfactual response: the budget has to move when the forcing moves.

This is the structural answer to closure by construction. A model that solves
for one budget term as the residual closes perfectly and stays inside its
storage bounds if it is careful, and no single-run criterion can distinguish
it from physics with certainty. Run the same seed twice, once with more rain,
and the question changes from "does the budget close" to "where did the extra
water go" — which a model has to actually partition to answer.

The three failure modes this separates:

  nothing responds        the model ignores the perturbation
  one term absorbs it     evaporation swallows every extra millimetre, which
                          is the degenerate partition dressed up
  the shares do not sum   the model invents or destroys water in the
                          difference between the two runs, even though each
                          run closes on its own

A probe may pair several perturbed variants with one control, and a variant
may remove water as well as add it; each pair is scored on its own.
"""

from __future__ import annotations

import numpy as np

from hydroturing.criteria.base import (
    FAIL,
    PASS,
    CriterionResult,
    criterion,
    make_window,
    refuse_non_finite,
    reported_states,
)
from hydroturing.criteria.closure import term_depth
from hydroturing.protocol import RunResult
from hydroturing.spec import ProbeSpec


def lookup(runs: dict[str, RunResult], name: str, key: str) -> RunResult:
    """The run the model produced for a variant named under `key` in the probe."""
    if name not in runs:
        raise ValueError(
            f"variant '{name}' is not one of this probe's variants "
            f"({sorted(runs)}); check `case.variants` and the criterion's "
            f"'{key}' parameter"
        )
    return runs[name]


def pick(runs: dict[str, RunResult], params: dict, key: str, default: str) -> RunResult:
    """Resolve a variant named in the probe to the run the model produced for it."""
    return lookup(runs, str(params.get(key, default)), key)


@criterion("counterfactual_response", paired=True)
def counterfactual_response(
    runs: dict[str, RunResult], probe: ProbeSpec, params: dict
) -> CriterionResult:
    """Added or removed water must be partitioned, and no single term may take it all.

    `perturbed` names one variant or a list of them. Each is scored against
    the control on its own, with the same three checks, and any failing pair
    fails the criterion; the value reported is the pair whose accounted sum
    sits farthest from one. A variant that removes water divides by a
    negative change in the driver, so the shares keep their meaning: the
    fraction of the removed water each term gave up. The minimum is signed,
    so a term that moves against the change fails it; the largest share is
    compared in magnitude.
    """
    driver = str(params.get("driver", "pr"))
    terms = list(params.get("terms", ["evspsbl", "mrro"]))
    min_share = float(params.get("min_share", 0.05))
    max_share = float(params.get("max_share", 0.90))
    sum_tolerance = float(params.get("sum_tolerance", 0.10))
    names = params.get("perturbed", "perturbed")
    if isinstance(names, str):
        names = [names]
    if not names:
        raise ValueError("counterfactual_response needs at least one variant under 'perturbed'")
    several = len(names) > 1

    control_run = pick(runs, params, "control", "control")
    control = make_window(control_run, probe)
    if driver not in control.forcing.columns:
        raise ValueError(f"counterfactual_response needs '{driver}' in the forcing")
    for var in terms:
        if var not in control.table.columns:
            raise ValueError(f"counterfactual_response needs '{var}' in the model result")
    states = reported_states(control, probe)

    def storage_change(w):
        return float(w.storage(states)[-1]) - w.storage_initial(states)

    def sign_word(mm):
        return "added" if mm > 0 else "removed"

    def total(run, w, var, role):
        # Depth over the window, a discharge spread over the catchment as in `closure`.
        frame = w.forcing if role == "driver" else w.table
        return float(term_depth(
            run, w, var, frame[var], f"counterfactual_response {role} '{var}'"
        ).sum())

    # The control side of every difference, summed once.
    control_driver = total(control_run, control, driver, "driver")
    control_terms = {var: total(control_run, control, var, "term") for var in terms}
    control_storage = storage_change(control) if states else 0.0
    # A declared exchange is a source, as it is in `closure`, so what it gives up when
    # the driver changes is part of the budget. A term no model reports costs nothing.
    sources = [v for v in params.get("sources", ["gwex"]) if v in control.table.columns]
    control_sources = {var: total(control_run, control, var, "source") for var in sources}

    per_variant: dict[str, dict] = {}
    failures: list[str] = []
    for name in names:
        perturbed_run = lookup(runs, name, "perturbed")
        perturbed = make_window(perturbed_run, probe)
        if len(perturbed.table) != len(control.table):
            raise ValueError(
                f"variant '{name}' produced a window of a different length "
                f"({len(perturbed.table)} against {len(control.table)}); a "
                "perturbation must preserve the number of steps"
            )
        added = total(perturbed_run, perturbed, driver, "driver") - control_driver
        if abs(added) < 1e-9:
            raise ValueError(
                f"variant '{name}' does not change {driver} ({added:.4g} mm); the "
                "generator has to make the variants actually differ"
            )
        word = sign_word(added)

        shares = {
            var: (total(perturbed_run, perturbed, var, "term") - control_terms[var]) / added
            for var in terms
        }
        if states:
            shares["storage"] = (storage_change(perturbed) - control_storage) / added

        prefix = f"{name}: " if several else ""
        for var, share in shares.items():
            if var != "storage" and share < min_share:
                # A hair below zero is a term ignoring the change, not one
                # moving against it; only a real share of the wrong sign is.
                verdict = "moves the wrong way" if share <= -min_share else "barely responds"
                failures.append(
                    f"{prefix}{var} {verdict} ({share:+.3f} of the {word} {driver}, "
                    f"minimum {min_share:g})"
                )
        hog, hog_share = max(shares.items(), key=lambda kv: abs(kv[1]))
        if abs(hog_share) > max_share:
            failures.append(
                f"{prefix}{hog} absorbs {abs(hog_share):.3f} of the {word} {driver} "
                f"(limit {max_share:g})"
            )
        source_shares = {
            var: (total(perturbed_run, perturbed, var, "source") - control_sources[var]) / added
            for var in sources
        }
        accounted = float(sum(shares.values()) - sum(source_shares.values()))
        if not np.isfinite(accounted):
            # Infinity in both runs differences to NaN, which no comparison above catches.
            failures.append(
                f"{prefix}a budget term is non-finite, so the responses cannot account "
                f"for the {word} {driver}"
            )
        elif abs(accounted - 1.0) > sum_tolerance:
            failures.append(
                f"{prefix}the responses account for {accounted:.3f} of the {word} {driver}, "
                f"not 1.000 (tolerance {sum_tolerance:g})"
            )
        per_variant[name] = {
            "added_mm": added,
            "shares": shares,
            "source_shares": source_shares,
            "largest_share": hog,
            "accounted": accounted,
        }

    worst = max(
        per_variant.values(),
        key=lambda v: abs(v["accounted"] - 1.0) if np.isfinite(v["accounted"]) else np.inf,
    )

    def describe(v):
        return ", ".join(f"{k} {s:+.3f}" for k, s in v["shares"].items())

    if several:
        headline = f"changes in {driver} are partitioned"
        detail = "; ".join(
            f"{name} ({v['added_mm']:+.0f} mm): {describe(v)}" for name, v in per_variant.items()
        )
    else:
        headline = f"{sign_word(worst['added_mm'])} {driver} is partitioned"
        detail = describe(worst)
    diagnostics = {**worst, "variants": per_variant} if several else worst
    return CriterionResult(
        name="counterfactual_response",
        status=FAIL if failures else PASS,
        value=worst["accounted"] if np.isfinite(worst["accounted"]) else None,
        threshold=1.0 + sum_tolerance,
        message=f"{headline} ({detail})" if not failures else "; ".join(failures),
        diagnostics=diagnostics,
    )


@criterion("response_sign", paired=True)
def response_sign(
    runs: dict[str, RunResult], probe: ProbeSpec, params: dict
) -> CriterionResult:
    """Perturb one driver, hold the rest, and require the response to point
    the way the physics says, in every direction the driver is pushed.

    Warm the air over the same rain and more water evaporates, so less runs
    off; cool it and the reverse must happen. The expectation is written as
    a derivative, the change in each variable per unit change in the
    driver's integrated demand: `decrease` means that derivative is
    negative, `increase` that it is positive, whichever way the driver
    moved. Each perturbed variant is scored against the control on its own,
    because a model can get one direction right and the other wrong: a
    learned rule that only fires when it is hotter, a response that
    saturates, an output clipped at zero.

    Each expected variable must move by at least `min_share` of the change
    in demand, and by no more than `max_share` of it: a model that loses
    more runoff than the warming asked for has invented a loss. The value
    reported is the weakest response found, the one closest to failing.

    Only the driver may differ between the variants. The precipitation is
    checked to be identical, so that the response cannot be to a change in
    the rain that slipped in with the temperature.
    """
    driver = str(params.get("driver", "pet"))
    fixed = list(params.get("fixed", ["pr"]))
    expect = dict(params.get("expect", {"mrro": "decrease"}))
    min_share = float(params.get("min_share", 0.1))
    max_share = float(params.get("max_share", 1.1))
    perturbed_names = params.get("perturbed", "perturbed")
    if isinstance(perturbed_names, str):
        perturbed_names = [perturbed_names]
    for direction in expect.values():
        if direction not in ("decrease", "increase"):
            raise ValueError(
                f"response_sign expects 'increase' or 'decrease', not {direction!r}"
            )

    control = make_window(pick(runs, params, "control", "control"), probe)
    for column in (driver, *fixed):
        if column not in control.forcing.columns:
            raise ValueError(f"response_sign needs '{column}' in the forcing")

    windows, driver_change = {}, {}
    for name in perturbed_names:
        if name not in runs:
            raise ValueError(
                f"variant '{name}' is not one of this probe's variants ({sorted(runs)}); "
                "check `case.variants` and the criterion's 'perturbed' parameter"
            )
        perturbed = make_window(runs[name], probe)
        if len(control.table) != len(perturbed.table):
            raise ValueError(
                f"variant '{name}' produced a window of a different length "
                f"({len(perturbed.table)} against {len(control.table)}); a driver "
                "perturbation must preserve the number of steps"
            )
        for column in fixed:
            a = np.asarray(control.forcing[column], dtype=float)
            b = np.asarray(perturbed.forcing[column], dtype=float)
            if not np.allclose(a, b, rtol=0, atol=1e-9):
                raise ValueError(
                    f"'{column}' differs between control and '{name}'; only '{driver}' "
                    "may change, or the response cannot be attributed"
                )

        delta_driver = float(
            perturbed.volume(perturbed.forcing[driver]).sum()
            - control.volume(control.forcing[driver]).sum()
        )
        if abs(delta_driver) < 1e-9:
            raise ValueError(
                f"variant '{name}' does not change {driver}; the generator has to "
                "move the driver for the response to be attributable"
            )
        windows[name], driver_change[name] = perturbed, delta_driver

    refused = refuse_non_finite(
        "response_sign", {str(params.get("control", "control")): control, **windows}, expect
    )
    if refused:
        return refused

    per_variant: dict[str, dict] = {}
    failures: list[str] = []
    weakest: tuple[float, float] | None = None  # (signed margin, share) of the lead variable
    lead = next(iter(expect))

    for name, perturbed in windows.items():
        delta_driver = driver_change[name]
        pushed = "more" if delta_driver > 0 else "less"

        shares: dict[str, float] = {}
        for var, direction in expect.items():
            if var not in control.table.columns or var not in perturbed.table.columns:
                continue
            change = float(
                perturbed.volume(perturbed.table[var]).sum()
                - control.volume(control.table[var]).sum()
            )
            share = change / delta_driver
            shares[var] = share
            signed = -share if direction == "decrease" else share
            moved = "fell" if change < 0 else ("rose" if change > 0 else "did not move")
            if signed < min_share:
                failures.append(
                    f"{name} ({pushed} {driver}): {var} {moved} by {abs(change):.1f} mm, "
                    f"{share:+.3f} per unit of demand; a {direction} of at least "
                    f"{min_share:g} per unit is expected"
                )
            elif signed > max_share:
                failures.append(
                    f"{name} ({pushed} {driver}): {var} moved {abs(share):.3f} per unit "
                    f"of demand, more than the {max_share:g} the perturbation can "
                    "account for"
                )
            if var == lead and (weakest is None or signed < weakest[0]):
                weakest = (signed, share)
        if not shares:
            raise ValueError(
                f"response_sign found none of {list(expect)} in the model result"
            )
        per_variant[name] = {"driver_change_mm": delta_driver, "shares": shares}

    ok = not failures
    detail = "; ".join(
        f"{name} ({'+' if v['driver_change_mm'] > 0 else ''}{v['driver_change_mm']:.0f} mm "
        f"of {driver}): "
        + ", ".join(f"{var} {share:+.3f}" for var, share in v["shares"].items())
        for name, v in per_variant.items()
    )
    both_ways = " in both directions" if len(per_variant) > 1 else ""
    return CriterionResult(
        name="response_sign",
        status=PASS if ok else FAIL,
        value=None if weakest is None else weakest[1],
        threshold=min_share,
        message=(
            f"the response to {driver} points the right way{both_ways} "
            f"(per unit of demand: {detail})"
            if ok
            else "; ".join(failures)
        ),
        diagnostics={
            "driver": driver,
            "variants": per_variant,
        },
    )


@criterion("rain_timing_response", paired=True)
def rain_timing_response(
    runs: dict[str, RunResult], probe: ProbeSpec, params: dict
) -> CriterionResult:
    """The same rain, out of step with demand, has to run off more.

    Two runs carry the same rain and the same demand, and differ only in when
    the rain falls: in step with the season of high evaporative demand, or
    shifted into the season of low demand. Rain that arrives when the
    atmosphere can take little of it back fills the soil and leaves as runoff
    (Milly 1994). Over the scored record the shifted run's runoff must exceed
    the control's by at least `min_share` of the rain, and by no more than
    `max_share` of it; where the model reports evaporation, that must not
    rise, because the extra runoff has to come out of it.

    This is not the amount of demand, which warming-response moves; both
    runs here have the same demand and the same rain in total. A model that
    relates evaporation to annual totals of rain and demand, or that reads
    the climate from static attributes rather than from the sequence, sees
    two identical climates and responds by nothing.

    The forcing is checked: demand and temperature identical step by step,
    the rain the same multiset of daily values (so the same total), and the
    rain actually moved.
    """
    expect_more = str(params.get("variable", "mrro"))
    min_share = float(params.get("min_share", 0.02))
    max_share = float(params.get("max_share", 0.5))
    evaporation_tolerance = float(params.get("evaporation_tolerance", 0.005))

    control = make_window(pick(runs, params, "control", "in_phase"), probe)
    shifted = make_window(pick(runs, params, "perturbed", "anti_phase"), probe)
    if len(control.table) != len(shifted.table):
        raise ValueError(
            "rain_timing_response needs both variants to cover the same window"
        )
    for column in ("pet", "tas"):
        if column in control.forcing.columns:
            a = np.asarray(control.forcing[column], dtype=float)
            b = np.asarray(shifted.forcing[column], dtype=float)
            if not np.allclose(a, b, rtol=0, atol=1e-9):
                raise ValueError(
                    f"'{column}' differs between the variants; only the timing of "
                    "the rain may change"
                )
    pr_a = np.asarray(control.forcing["pr"], dtype=float)
    pr_b = np.asarray(shifted.forcing["pr"], dtype=float)
    if not np.allclose(np.sort(pr_a), np.sort(pr_b), rtol=0, atol=1e-9):
        raise ValueError(
            "the variants do not carry the same daily rain values; the timing test "
            "needs the same rain, rearranged"
        )
    if np.allclose(pr_a, pr_b, rtol=0, atol=1e-9):
        raise ValueError("the rain is identical in both variants; nothing was shifted")
    if expect_more not in control.table.columns or expect_more not in shifted.table.columns:
        raise ValueError(f"rain_timing_response needs '{expect_more}' in the model result")

    rain = float(control.volume(pr_a).sum())
    checked = [expect_more] + [
        v
        for v in ("evspsbl", "gwex")
        if v in control.table.columns and v in shifted.table.columns
    ]
    for name, window in (("control", control), ("shifted", shifted)):
        for var in checked:
            values = np.asarray(window.table[var], dtype=float)
            if not np.isfinite(values).all():
                return CriterionResult(
                    name="rain_timing_response",
                    status=FAIL,
                    value=None,
                    threshold=min_share,
                    message=f"{var} in the {name} run is not finite, so its total cannot be compared",
                    diagnostics={"nonfinite": f"{name}:{var}"},
                )
    change = float(
        shifted.volume(shifted.table[expect_more]).sum()
        - control.volume(control.table[expect_more]).sum()
    )
    # Water a model declares as imported (`gwex`) is a legitimate source in
    # the budget probes, but here it is not a response to the timing of the
    # rain: a model blind to the timing could otherwise pass by importing more
    # in the season the shifted rain now falls in. Extra import comes out of
    # the response; less import is not credited.
    imported = 0.0
    if "gwex" in control.table.columns and "gwex" in shifted.table.columns:
        imported = max(
            0.0,
            float(
                shifted.volume(shifted.table["gwex"]).sum()
                - control.volume(control.table["gwex"]).sum()
            ),
        )
    share = (change - imported) / rain
    failures: list[str] = []
    import_text = (
        f", with {imported:.1f} mm more imported groundwater" if imported > 0 else ""
    )
    if share < min_share:
        moved = "fell" if change < 0 else ("rose" if change > 0 else "did not move")
        failures.append(
            f"{expect_more} {moved} by {abs(change):.1f} mm{import_text} ({share:+.2%} "
            f"of the {rain:.0f} mm of rain net of imports) when the same rain fell out "
            f"of step with demand; at least {min_share:.0%} more is expected"
        )
    elif share > max_share:
        failures.append(
            f"{expect_more} rose by {share:.1%} of the rain when it fell out of step "
            f"with demand, more than the {max_share:.0%} the shift can account for"
        )

    evaporation_change = None
    if "evspsbl" in control.table.columns and "evspsbl" in shifted.table.columns:
        evaporation_change = float(
            shifted.volume(shifted.table["evspsbl"]).sum()
            - control.volume(control.table["evspsbl"]).sum()
        )
        if evaporation_change > evaporation_tolerance * rain:
            failures.append(
                f"evaporation rose by {evaporation_change:.1f} mm when the rain moved "
                "into the season of low demand; it can only fall"
            )

    ok = not failures
    evap_text = (
        f", evaporation {evaporation_change:+.0f} mm"
        if evaporation_change is not None
        else ""
    )
    return CriterionResult(
        name="rain_timing_response",
        status=PASS if ok else FAIL,
        value=share,
        threshold=min_share,
        message=(
            f"the same rain out of step with demand runs off {share:+.1%} of the "
            f"rain more ({change:+.0f} mm{import_text}{evap_text})"
            if ok
            else "; ".join(failures)
        ),
        diagnostics={
            "rain_mm": rain,
            "runoff_change_mm": change,
            "imported_change_mm": imported,
            "share": share,
            "evaporation_change_mm": evaporation_change,
        },
    )
