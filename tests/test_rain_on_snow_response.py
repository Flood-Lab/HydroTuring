"""Test rain-on-snow forcing and responses without running adapters."""

import numpy as np
import pandas as pd
import pytest

from hydroturing import registry
from hydroturing.criteria.rain_on_snow import rain_on_snow_response
from hydroturing.harness import build_case
from hydroturing.protocol import RunResult


@pytest.mark.parametrize(
    ("rain_fractions", "rain_status"),
    [
        ((0.5, 0.75, 1, 1), "pass"),
        ((1, 1, 1, 1), "pass"),
        ((1, 0.9, 1, 1), "fail"),
        ((1, None, 1, 1), "unavailable"),
        ((None, 1, 1, 1), "unavailable"),
        ((0.5, 0.4, 1, 1), "fail"),
        ((0.5, 0.5, 0.5, 0.5), "fail"),
        ((0.5, 0.75, 1, 1.1), "fail"),
        (None, "unavailable"),
    ],
)
def test_liquid_precipitation_ladder(rain_fractions, rain_status):
    probe = registry.find_probe("mass/rain-on-snow-warming")
    params = next(c.params for c in probe.criteria if c.name == "rain_on_snow_response")
    runs = {}
    for index, variant in enumerate(probe.variants):
        case = build_case(probe, 4242, variant)
        table = pd.DataFrame({
            "snw": [100 - 25 * index] * case.n_steps,
            "snm": case.forcing["pr"],
        })
        if rain_fractions is not None and rain_fractions[index] is not None:
            table["prra"] = case.forcing["pr"] * rain_fractions[index]
        runs[variant] = RunResult(case, table, {}, 0.0)

    result = rain_on_snow_response(runs, probe, params)
    assert result.diagnostics["liquid_precipitation_check"] == rain_status
    assert result.passed == (rain_status != "fail")


@pytest.mark.parametrize(
    ("swe", "expected"),
    [
        ((100, 90, 90, 25), True),
        ((100, 90, 80, 0), False),
        ((100, 0, 80, 25), False),
        ((100, 90, 0, 25), False),
        ((100, 100, 80, 25), False),
        ((100, 95, 101, 25), False),
        ((100, 95, 80, 100), False),
        ((0, 0, 0, 0), False),
    ],
)
def test_every_warmed_run_against_control(swe, expected):
    probe = registry.find_probe("mass/rain-on-snow-warming")
    runs = {}
    for variant, storage in zip(probe.variants, swe):
        case = build_case(probe, 4242, variant)
        table = pd.DataFrame({"snw": storage, "snm": case.forcing["pr"]})
        runs[variant] = RunResult(case, table, {}, 0.0)
    result = rain_on_snow_response(runs, probe, {"phase": "storm"})
    assert result.passed == expected
    assert result.value == (max(swe[1:]) / swe[0] if swe[0] else None)


def test_warming_recomputes_pet_at_fixed_precipitation():
    probe = registry.find_probe("mass/rain-on-snow-warming")
    control = build_case(probe, 4242, "control").forcing
    for variant, offset in zip(probe.variants, (0, 1, 3, 5)):
        case = build_case(probe, 4242, variant)
        assert case.static["canopy_capacity_mm"] == 0.0
        forcing = case.forcing
        pd.testing.assert_series_equal(forcing["pr"], control["pr"])
        np.testing.assert_allclose(forcing["tas"], control["tas"] + offset, atol=1e-6)
        expected = np.maximum(0, 0.13 * (forcing["tas"] + 5))
        np.testing.assert_allclose(forcing["pet"], expected, atol=1e-6, rtol=0)
        if offset:
            assert forcing["pet"].sum() > control["pet"].sum()
