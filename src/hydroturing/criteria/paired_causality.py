"""Compare the scored history shared by two prescribed weather records."""

from __future__ import annotations

from collections.abc import Callable
from typing import NamedTuple

import numpy as np

from hydroturing.criteria.base import Window
from hydroturing.protocol import RunResult


def first_change(control: RunResult, other: RunResult, driver: str) -> int:
    """First changed scored row, measured on the input before any model filtering."""
    a, b = control.case.forcing, other.case.forcing
    spin = control.case.spinup_steps
    if spin != other.case.spinup_steps or not a.iloc[:spin].equals(b.iloc[:spin]):
        raise ValueError("the two runs need identical spinup")
    if not a.drop(columns=driver).equals(b.drop(columns=driver)):
        raise ValueError(f"the time axis and all forcing except {driver} must be identical")
    delta = b[driver].to_numpy(float)[spin:] - a[driver].to_numpy(float)[spin:]
    changed = np.flatnonzero(delta)
    if not np.isfinite(delta).all() or not len(changed) or changed[0] == 0:
        raise ValueError(f"{driver} must first change inside the scored window")
    return int(changed[0])


def paired_columns(
    a: Window, b: Window, *, required: tuple[str, ...], optional: tuple[str, ...]
) -> tuple[str, ...]:
    """Check the pair's output schema before judging any reported values."""
    columns = required + tuple(n for n in optional if n in a.table or n in b.table)
    for name in columns:
        if name not in a.table or name not in b.table:
            raise ValueError(f"both runs must report {name}")
    return columns


class PrefixError(NamedTuple):
    peak: float
    tolerance: float

    @property
    def ratio(self) -> float:
        return self.peak / self.tolerance


def prefix_errors(
    a: Window,
    b: Window,
    split: int,
    *,
    columns: tuple[str, ...],
    tolerance: Callable[[np.ndarray], float],
) -> dict[str, PrefixError]:
    """Give each output its own scale using only control values before the change."""
    errors = {}
    for name in columns:
        reference = a.table[name].to_numpy(float)[:split]
        difference = b.table[name].to_numpy(float)[:split] - reference
        errors[name] = PrefixError(float(np.max(np.abs(difference))), tolerance(reference))
    return errors
