"""Criterion registry and the shared evaluation window.

Every criterion is binary. A probe passes only when all of its criteria pass,
and a model passes HydroTuring only when all probes pass. Criteria still
report the quantity they measured, because a bare bit cannot show that one
model leaks six percent and another forty.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Callable, Iterable, Mapping

import numpy as np
import pandas as pd

from hydroturing.protocol import RunResult
from hydroturing.spec import STATE_VARS, ProbeSpec

PASS = "pass"
FAIL = "fail"


class CriterionIncompatibleError(ValueError):
    """A result reveals a contract convention mismatch, so the probe is N/A."""


@dataclass
class CriterionResult:
    name: str
    status: str
    message: str
    value: float | None = None
    threshold: float | None = None
    diagnostics: dict[str, Any] = field(default_factory=dict)

    @property
    def passed(self) -> bool:
        return self.status == PASS


CriterionFn = Callable[[RunResult, ProbeSpec, dict], CriterionResult]
# A paired criterion is handed every variant of one seed instead of one run,
# because what it asserts is a relationship between them: that doubling the
# rain moves the budget, or that renaming the units does not.
PairedFn = Callable[[dict[str, RunResult], ProbeSpec, dict], CriterionResult]

CRITERIA: dict[str, CriterionFn | PairedFn] = {}
PAIRED: set[str] = set()


def criterion(name: str, paired: bool = False) -> Callable[[CriterionFn], CriterionFn]:
    def decorate(fn):
        CRITERIA[name] = fn
        if paired:
            PAIRED.add(name)
        return fn

    return decorate


def get(name: str):
    if name not in CRITERIA:
        raise KeyError(
            f"unknown criterion '{name}'. Known: {sorted(CRITERIA)}"
        )
    return CRITERIA[name]


def is_paired(name: str) -> bool:
    """Whether this criterion is scored across variants rather than one run.

    Unknown names answer False rather than raising, so that a probe naming a
    criterion that does not exist fails where that is actually diagnosed
    instead of here, in a consistency check about something else.
    """
    return name in PAIRED


NO_PRIOR_STATE = (
    "no state before the first scored interval: the case has no spinup row, and "
    "the first reported state is already the end of that interval; the probe "
    "needs spinup_days >= 1"
)


@dataclass
class Window:
    """The post-spinup evaluation window.

    Storage change is the difference between the state at the end of the
    window and the state at the last spinup step, so `state0` sits one row
    before the window starts. Getting this off by one is the classic way to
    manufacture a spurious residual, which is why it lives in one place.

    A case with no spinup has no such row: its first row is already the end
    of the first scored interval. The state before it is unknown, so reading
    `state0` raises instead of handing back that end state, which would drop
    the first interval's storage change from every budget built on it.
    """

    forcing: pd.DataFrame
    table: pd.DataFrame
    prior: pd.Series | None
    dt_days: float

    @property
    def state0(self) -> pd.Series:
        if self.prior is None:
            raise ValueError(NO_PRIOR_STATE)
        return self.prior

    def storage(self, variables: tuple[str, ...]) -> np.ndarray:
        present = [v for v in variables if v in self.table.columns]
        if not present:
            return np.zeros(len(self.table))
        return self.table[present].to_numpy().sum(axis=1)

    def storage_initial(self, variables: tuple[str, ...]) -> float:
        # The same stores `storage` sums, so a budget with none needs no state.
        present = [v for v in variables if v in self.table.columns]
        if not present:
            return 0.0
        return float(sum(float(self.state0[v]) for v in present))

    def volume(self, series: np.ndarray | pd.Series) -> np.ndarray:
        """Convert a rate (per day) to a per-step depth."""
        return np.asarray(series, dtype=float) * self.dt_days


def reported_states(window: Window, probe: ProbeSpec) -> tuple[str, ...]:
    """Every storage the model reported, the probe's required ones first.

    A probe names the stores it must see, and a model that omits one of them
    is INCOMPLETE before any criterion runs. A model may also carry stores
    the probe did not ask for, a groundwater zone or water in transit in the
    channel, and those have to be counted too: a budget that is closed
    inside the model would otherwise open in the criterion by exactly the
    water those stores hold.
    """
    required = tuple(probe.requires_states)
    extra = tuple(
        v for v in STATE_VARS if v in window.table.columns and v not in required
    )
    return required + extra


def make_window(run: RunResult, probe: ProbeSpec, phase: str | None = None) -> Window:
    """The scored stretch of one run, at that run's own step.

    The step comes from the case rather than the probe, because a paired
    probe may run its variants at different steps and each run's per-step
    depths have to be integrated with its own dt.
    """
    case = run.case
    if phase is not None:
        if "_phase" not in case.forcing.columns:
            raise ValueError("phase-scoped window needs a '_phase' forcing column")
        labels = case.forcing["_phase"].astype(str).to_numpy()
        indices = np.flatnonzero(labels == phase)
        if not len(indices):
            raise ValueError(f"phase-scoped window has no '{phase}' rows")
        expected = np.arange(indices[0], indices[0] + len(indices))
        if not np.array_equal(indices, expected):
            raise ValueError(f"phase-scoped window '{phase}' is not contiguous")
        prior = indices[0] - 1
        if prior < 0:
            raise ValueError(
                f"phase-scoped window '{phase}' has no preceding state row"
            )
        return Window(
            forcing=case.forcing.iloc[indices].reset_index(drop=True),
            table=run.table.iloc[indices].reset_index(drop=True),
            prior=run.table.iloc[prior],
            dt_days=case.dt_days,
        )
    start = case.spinup_steps
    if start >= len(run.table):
        raise ValueError("spinup consumes the entire record; nothing left to score")

    return Window(
        forcing=case.forcing.iloc[start:].reset_index(drop=True),
        table=run.table.iloc[start:].reset_index(drop=True),
        prior=run.table.iloc[start - 1] if start > 0 else None,
        dt_days=case.dt_days,
    )


def non_finite_terms(
    window: Window, series: Iterable[str], initial: Iterable[str] = ()
) -> list[str]:
    """The columns a criterion reads that carry a blank or an infinity.

    `series` names what is read over the scored window, `initial` the stores
    whose opening value, the row before it, is read as well. Each entry gives
    the column, how many values are bad and the date of the first. A column
    the model did not report is skipped, because leaving an optional term out
    costs nothing, and so is a bad value anywhere else before the window.
    """
    found: dict[str, str] = {}
    for var in dict.fromkeys(series):
        if var not in window.table.columns:
            continue
        values = pd.to_numeric(window.table[var], errors="coerce").to_numpy(dtype=float)
        bad = np.flatnonzero(~np.isfinite(values))
        if len(bad):
            first = int(bad[0])
            when = (
                window.forcing["time"].iloc[first]
                if "time" in window.forcing.columns
                else f"step {first}"
            )
            found[var] = f"'{var}' ({len(bad)}, the first on {when})"
    for var in dict.fromkeys(initial):
        # The window's columns, so that a model without these needs no prior state.
        if var in found or var not in window.table.columns:
            continue
        value = pd.to_numeric(pd.Series([window.state0[var]]), errors="coerce").iloc[0]
        if not np.isfinite(value):
            found[var] = f"'{var}' (at the end of the spinup)"
    return list(found.values())


def refuse_non_finite(
    name: str,
    windows: Window | Mapping[str, Window],
    series: Iterable[str],
    initial: Iterable[str] = (),
) -> CriterionResult | None:
    """Fail `name` when a column it reads has a blank or an infinity in it.

    Call it before the first comparison, with every result column the
    criterion reads and once the case itself has been checked; a paired
    criterion passes its windows keyed by variant.
    It returns None when there is nothing to refuse.

    A NaN compares false against every limit, and an infinity on both sides
    of a difference becomes one, so without this a single bad value switches
    a check off and the check reads as passed. `read_result` cannot stop it.
    It looks for blanks only in the columns the probe requires, not in a
    `gwex` or a store the model reports besides, and it leaves an infinity in
    a catchment column to the criteria on purpose, so that it scores as a
    violation with the other criteria still reported rather than as an adapter
    error.
    """
    if isinstance(windows, Window):
        windows = {"": windows}
    series, initial = tuple(series), tuple(initial)
    found = [
        f"{term} in variant '{label}'" if label else term
        for label, window in windows.items()
        for term in non_finite_terms(window, series, initial)
    ]
    if not found:
        return None
    return CriterionResult(
        name=name,
        status=FAIL,
        message=f"the model reports non-finite values in {', '.join(found)}",
        diagnostics={"non_finite_terms": found},
    )


def depth_series(run: RunResult) -> np.ndarray:
    """Return flow depth from stage on the case's declared fixed datum.

    A stage-consuming criterion that needs a depth, ratio, or power must call
    this helper rather than infer a datum.  The probe must require the rigid
    bed elevation.  A series far below that bed normally means the model
    reported depth above bed in the ``stage`` column; that is a convention
    mismatch, not a physical violation.  The magnitude check uses finite
    entries so one missing row cannot turn a record-wide convention mismatch
    into a public violation.
    """
    if "stage" not in run.table.columns:
        raise ValueError("depth_series needs 'stage' in the model result")
    if "bed_elevation_m" not in run.case.static:
        raise ValueError(
            "depth_series needs case static 'bed_elevation_m'; a criterion "
            "that forms depth from stage must require the datum"
        )
    try:
        bed = float(run.case.static["bed_elevation_m"])
    except (TypeError, ValueError):
        raise ValueError("bed_elevation_m must be numeric") from None
    if not np.isfinite(bed):
        raise ValueError("bed_elevation_m must be finite")

    depth = np.asarray(run.table["stage"], dtype=float) - bed
    finite = depth[np.isfinite(depth)]
    if (
        abs(bed) > 0.0
        and len(finite)
        and float(np.median(finite)) < -0.5 * abs(bed)
    ):
        raise CriterionIncompatibleError(
            "reported stage is far below bed_elevation_m on most finite steps; "
            "stage must "
            "be water-surface elevation on the case's fixed vertical datum, "
            "not depth above the bed"
        )
    return depth


def segments(window: Window, column: str = "_regime") -> list[tuple[str, int, int]]:
    """Contiguous blocks of the scored window that share a forcing label.

    Returns (label, start, stop) with stop exclusive, in the order they occur.
    A regime that appears twice yields two blocks rather than one merged one,
    because storage carries across the record and a budget can only be closed
    over an interval that is actually continuous in time.
    """
    if column not in window.forcing.columns:
        raise ValueError(
            f"expected a '{column}' column in the forcing; the generator for a "
            "regime-aware probe has to label which steps are in range and "
            "which are the extrapolation"
        )

    labels = window.forcing[column].astype(str).to_numpy()
    if len(labels) == 0:
        return []

    blocks: list[tuple[str, int, int]] = []
    start = 0
    for i in range(1, len(labels)):
        if labels[i] != labels[start]:
            blocks.append((str(labels[start]), start, i))
            start = i
    blocks.append((str(labels[start]), start, len(labels)))
    return blocks


def storage_at(window: Window, states: tuple[str, ...], index: int) -> float:
    """Total reported storage one step before `index`, as closure measures it.

    Index 0 means the state carried in from spinup, which lives outside the
    window. Anywhere else it is the previous row. Same off-by-one that Window
    exists to centralise, applied to a block boundary instead of the start.
    """
    if index <= 0:
        return window.storage_initial(states)
    present = [v for v in states if v in window.table.columns]
    if not present:
        return 0.0
    return float(window.table.iloc[index - 1][present].sum())
