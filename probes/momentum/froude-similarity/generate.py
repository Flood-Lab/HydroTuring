"""A Froude–Manning pair, both delivered on the existing hourly interface."""
from __future__ import annotations
import numpy as np
import pandas as pd

SPIN = 20 * 24
PERIOD = 10 * 24
HALF = PERIOD // 2


def generate(seed: int, variant: str = "base") -> tuple[pd.DataFrame, dict]:
    if variant not in ("base", "scaled"):
        raise ValueError(f"unknown variant {variant!r}")
    rng = np.random.default_rng(seed)
    r = 1 if variant == "base" else 2
    lam = r * r
    q0 = float(rng.uniform(10., 14.))
    amplitude = q0 * float(rng.uniform(0.45, 0.90))
    rise = int(rng.integers(20, 31))
    fall = int(rng.integers(36, 47))
    # Piecewise constant hourly input. Repeat each cell twice under dilation,
    # do not interpolate or sample a different continuous flood wave.
    t = np.arange(HALF) + 0.5 - 12.
    u = np.where(t < rise, t / rise, (rise + fall - t) / fall)
    wave = np.sin(0.5 * np.pi * np.clip(u, 0., 1.)) ** 2
    q = np.full(SPIN + PERIOD, q0)
    q[SPIN:SPIN+r*HALF] += amplitude * np.repeat(wave, r)
    forcing = pd.DataFrame({
        "time": pd.date_range("2001-01-01", periods=len(q), freq="h").strftime("%Y-%m-%dT%H:%M:%S"),
        "pr": 0., "tas": 15., "pet": 0., "q_in": q * lam ** 2.5,
    })
    static = {
        "area_km2": 100. * lam ** 2,  # ancillary; no land-phase forcing
        "width_m": float(rng.uniform(38., 54.)) * lam,
        "slope": float(rng.uniform(5.e-4, 8.5e-4)),
        "manning_n": float(rng.uniform(0.029, 0.036)) * lam ** (1. / 6.),
        "reach_length_m": float(rng.integers(125, 176) * 80) * lam,
        "cross_section_shape": "rectangular", "bed_elevation_m": 0.,
    }
    return forcing, static
