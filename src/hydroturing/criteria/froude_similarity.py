"""Similarity of two outlet hydrographs under Froude and Manning scaling."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from hydroturing.criteria.base import FAIL, PASS, CriterionResult, criterion, make_window


@dataclass
class _Event:
    inlet: np.ndarray       # matched inlet excess over prescribed base flow
    outlet: np.ndarray      # matched outlet excess over measured pre-event mean
    discharge: np.ndarray   # full scored series, including any padding
    base: float
    settled: float
    pre: int


def _events(runs, probe):
    """Reject malformed experiments independently of the outlet response."""
    if set(runs) != {"base", "scaled"}:
        raise ValueError("Expected base and scaled runs")
    small, large = (runs[k].case.static for k in ("base", "scaled"))
    if any(s["cross_section_shape"] != "rectangular" for s in (small, large)):
        raise ValueError("Froude similarity requires rectangular sections")
    for key, factor in (("width_m", 4), ("reach_length_m", 4), ("slope", 1),
                        ("manning_n", 4 ** (1 / 6))):
        if not (np.isfinite(small[key]) and small[key] > 0
                and np.isclose(large[key], factor * small[key], rtol=1e-10, atol=0)):
            raise ValueError(f"Invalid geometry pair: {key}")

    events = {}
    for arm, scale in (("base", 1), ("scaled", 2)):
        w = make_window(runs[arm], probe)
        x = w.forcing["q_in"].to_numpy(float)
        y = w.table["dis"].to_numpy(float)
        if x.shape != (240,) or y.shape != (240,) or not np.isclose(w.dt_days * 24, 1):
            raise ValueError("Expected two full 240-hour records")
        if (not np.isfinite(x).all() or x.min() <= 0
                or (w.forcing[["pr", "pet"]].to_numpy() != 0).any()):
            raise ValueError("Expected a wet reach without precipitation or PET")

        n, pre = 120 * scale, 12 * scale
        if not (np.all(x[:pre] == x[0]) and np.all(x[n - pre:] == x[0])):
            raise ValueError("Missing pre-event or return plateau")
        if scale == 1:
            control = x[:n]
        elif not np.allclose(x, 32 * np.repeat(control, 2), rtol=1e-11, atol=0):
            raise ValueError("Inputs do not obey Froude dilation")

        a = x[:n] - x[0]
        if a.min() < 0 or a.sum() <= 0:
            raise ValueError("A positive event above a wet base is required")
        if not np.isfinite(y).all():
            return None
        settled = float(y[:pre].mean())
        events[arm] = _Event(a, y[:n] - settled, y, float(x[0]), settled, pre)
    return events


@criterion("similarity_response", paired=True)
def similarity_response(runs, probe, params):
    """Guard against a copied, absent, leaking or truncated response."""
    pair = _events(runs, probe)
    if pair is None:
        return CriterionResult("similarity_response", FAIL, "non-finite outlet discharge")
    diagnostics, failures = {}, []
    for arm, event in pair.items():
        a, b, y = event.inlet, event.outlet, event.discharge
        d = float(a.sum())
        base = float(np.max(np.abs(y[:event.pre] - event.base)) / event.base)
        volume = abs(float(b.sum()) / d - 1)
        # Count the entire unpaired base plateau, including a late second pulse.
        tail = float(np.abs(y[len(a) - event.pre:] - event.settled).sum()) / d
        t = np.arange(len(a)) + 0.5
        lag = float(t @ b / b.sum() - t @ a / d) if b.sum() > 0 else None
        diagnostics[arm] = dict(base_error=base, volume_error=volume, tail=tail,
                                lag_hours=lag, input_excess_m3=3600 * d)
        checks = {
            "negative": y.min() < 0,
            "base": base > params["base_tolerance"],
            "volume": volume > params["volume_tolerance"],
            "tail": tail > params["tail_fraction"],
            "lag": lag is None or lag < params["min_lag_hours"],
        }
        failures.extend(f"{arm}/{key}" for key, failed in checks.items() if failed)
    return CriterionResult(
        "similarity_response", FAIL if failures else PASS,
        ", ".join(failures) or "both responses resolved and contained",
        float(len(failures)), 0., diagnostics,
    )


@criterion("froude_similarity", paired=True)
def froude_similarity(runs, probe, params):
    """Compare hourly mean discharges on the base clock using prescribed volume."""
    pair = _events(runs, probe)
    if pair is None:
        return CriterionResult("froude_similarity", FAIL, "non-finite outlet discharge")
    tol = float(params["tolerance"])
    if not 0 < tol < 1:
        raise ValueError("Invalid similarity tolerance")
    base = pair["base"]
    folded = pair["scaled"].outlet.reshape(-1, 2).mean(axis=1) / 32
    mismatch = float(np.abs(folded - base.outlet).sum()) * 3600
    denominator = float(base.inlet.sum()) * 3600
    error = mismatch / denominator
    return CriterionResult(
        "froude_similarity", PASS if error <= tol else FAIL,
        f"outlet mismatch {error:.4%} of prescribed event volume (limit {tol:g})",
        error, tol, dict(mismatch_m3=mismatch, denominator_m3=denominator),
    )
