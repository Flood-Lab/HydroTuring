"""Water that falls in hard frost waits, and leaves when the frost does.

A model that reports runoff alone has no snowpack to audit, so the pack's own
budget cannot be asked of it. What can be asked is what happens to a known
extra depth of precipitation. Add it under sustained freezing and the river may
not notice; once the frost is over the river must; add the same depth to the
same days in mild air and the river must notice before the spell is out. All
three are shares of the prescribed added depth, so no denominator can approach
zero.
"""

from __future__ import annotations

import re

import numpy as np

from hydroturing.criteria.base import (
    FAIL,
    PASS,
    CriterionIncompatibleError,
    CriterionResult,
    criterion,
    make_window,
)
from hydroturing.protocol import RunResult
from hydroturing.spec import ProbeSpec

_ATOL = 1e-9
_NO_SNOW_NOTE = re.compile(r"\bno snow (module|store)\b", re.IGNORECASE)


def _declares_no_snow(run: RunResult) -> bool:
    """True when run.json says the model has no snow store.

    The contract's way is `snw` under `zero_stores`; `flex_lumped` and
    `flex_topo` say it in a note instead ("no snow module"). Snow that is
    merely zero, or not reported, is not a declaration.
    """
    meta = run.meta if isinstance(run.meta, dict) else {}
    zero = meta.get("zero_stores")
    if isinstance(zero, (dict, list, tuple, set)) and "snw" in zero:
        return True
    notes = meta.get("notes")
    return isinstance(notes, dict) and bool(_NO_SNOW_NOTE.search(str(notes.get("snw", ""))))


def _same(a, b) -> bool:
    return np.allclose(np.asarray(a, float), np.asarray(b, float), rtol=0, atol=_ATOL)


@criterion("frozen_pulse", paired=True)
def frozen_pulse(
    runs: dict[str, RunResult], probe: ProbeSpec, params: dict
) -> CriterionResult:
    """Precipitation added in hard frost is held, then released.

    `cold` and `mild` each name a [base, added] pair of variants. The stretches
    are read off the forcing: the added water is the precipitation difference
    within a pair, the spell is where the two bases' air differs, and the frost
    stretch runs from the first added day to the last day of the spell.

    - held: the summed absolute runoff difference of the cold pair, from the
      start of the scored record to the end of the spell, is at most `max_leak`
      of the added water. Absolute, so an early gain cannot be cancelled by a
      later loss; from the start, so water cannot leave before it has fallen.
    - released: the cold pair's runoff difference after the spell, to the end
      of the record, is at least `min_release` of it.
    - warm-state responsiveness: the mild pair's runoff difference over the
      frost stretch is at least `min_mild_response` of it. Without this a pure
      lag, or a pack that never reads the air, passes as holding.

    The end of the spell is not yet the thaw: the air may stay below freezing
    for weeks more. Nothing is asked of those weeks except that the water is
    out by the end of the record, because near freezing a basin with height or
    a day's range can honestly melt a little.

    There is no ceiling on the release: added water can push out water that was
    already stored. A model that declares it has no snow store is N/A, as long as
    its record bears that out: a declaration may never help a model.
    """
    names = {}
    for key in ("cold", "mild"):
        pair = params.get(key)
        if not isinstance(pair, (list, tuple)) or len(pair) != 2:
            raise ValueError(f"'{key}' must name a [base, added] pair of variants")
        for name in pair:
            if name not in runs:
                raise ValueError(
                    f"variant '{name}' is not one of this probe's variants ({sorted(runs)})"
                )
        names[key] = [str(n) for n in pair]
    max_leak = float(params["max_leak"])
    min_release = float(params["min_release"])
    min_mild = float(params["min_mild_response"])
    freezing = float(params.get("freezing_degC", 0.0))

    windows = {n: make_window(runs[n], probe) for pair in names.values() for n in pair}
    f = {n: w.forcing for n, w in windows.items()}
    (cold, cold_added), (mild, mild_added) = names["cold"], names["mild"]

    for n in (cold_added, mild, mild_added):
        if not _same(f[cold]["pet"], f[n]["pet"]):
            raise ValueError(f"'pet' differs between '{cold}' and '{n}'")
    for base, more in names.values():
        if not _same(f[base]["tas"], f[more]["tas"]):
            raise ValueError(f"'tas' differs between '{base}' and '{more}'")
    if not (_same(f[cold]["pr"], f[mild]["pr"]) and _same(f[cold_added]["pr"], f[mild_added]["pr"])):
        raise ValueError("the cold and the mild pair must carry the same precipitation")

    dt = windows[cold].dt_days
    extra = (f[cold_added]["pr"] - f[cold]["pr"]).to_numpy(dtype=float) * dt
    added = float(extra.sum())
    rows = np.flatnonzero(np.abs(extra) > _ATOL)
    cold_air = f[cold]["tas"].to_numpy(dtype=float)
    mild_air = f[mild]["tas"].to_numpy(dtype=float)
    spell = np.flatnonzero(np.abs(cold_air - mild_air) > _ATOL)
    if not len(rows) or extra.min() < -_ATOL or not len(spell):
        raise ValueError("the case must add precipitation, and must cool one stretch of it")
    first, stop = int(rows[0]), int(spell[-1]) + 1
    if not (spell[0] <= first and rows[-1] < stop < len(extra)):
        raise ValueError("the added precipitation must fall inside the spell, and the record must go on after it")
    if cold_air[spell[0]:stop].max() >= freezing or mild_air[spell[0]:stop].min() <= freezing:
        raise ValueError("the cold spell must stay below freezing and the mild one above it")

    def difference(base: str, more: str) -> np.ndarray:
        a, b = (windows[n].volume(windows[n].table["mrro"]) for n in (base, more))
        return (b - a) / added

    d_cold = difference(cold, cold_added)
    d_mild = difference(mild, mild_added)
    leak = float(np.abs(d_cold[:stop]).sum())
    release = float(d_cold[stop:].sum())
    response = float(d_mild[first:stop].sum())

    # A declaration may never help a model, so it counts only where the record
    # bears it out: no snow reported, and a runoff that answers the water in the
    # frost about as it does in mild air. A store that holds it back is a snow store.
    snow = [np.asarray(w.table["snw"], dtype=float) for w in windows.values() if "snw" in w.table]
    if (
        all(_declares_no_snow(runs[n]) for n in windows)
        and not any(s.any() for s in snow)
        and np.isfinite(d_cold).all()
        and np.isfinite(d_mild).all()
        and response >= min_mild
        and float(d_cold[first:stop].sum()) >= 0.9 * response
    ):
        raise CriterionIncompatibleError(
            "the model declares in run.json that it has no snow store, so it "
            "has nothing to hold frozen water in"
        )

    # Written as `not (x <= limit)` so that a non-finite value fails.
    failures = []
    if not leak <= max_leak:
        failures.append(
            f"{leak:.1%} of the {added:.0f} mm added in hard frost moved the runoff "
            f"before the spell ended (limit {max_leak:.0%})"
        )
    if not release >= min_release:
        failures.append(
            f"only {release:.1%} of it reached the runoff after the spell "
            f"(at least {min_release:.0%} expected)"
        )
    if not response >= min_mild:
        failures.append(
            f"in mild air only {response:.1%} of the same water reached the runoff over "
            f"the same days (at least {min_mild:.0%} expected), so its wait in the frost "
            "cannot be put down to the frost"
        )
    if not (np.isfinite(d_cold).all() and np.isfinite(d_mild).all()):
        failures.append("the runoff holds non-finite values")

    return CriterionResult(
        name="frozen_pulse",
        status=FAIL if failures else PASS,
        value=leak,
        threshold=max_leak,
        message=(
            "; ".join(failures)
            if failures
            else f"of {added:.0f} mm added in hard frost {leak:.1%} moved the runoff before "
            f"the spell ended and {release:.0%} ran off after it; in mild air {response:.0%} ran "
            "off over the same days"
        ),
        diagnostics={
            "added_mm": added,
            "frost_days": stop - first,
            "leak": leak,
            "release": release,
            "mild_response": response,
        },
    )
