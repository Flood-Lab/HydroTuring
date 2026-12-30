"""Every check, guard and skip rule of `roughness_response`, on hand-made paired runs."""
import numpy as np
import pandas as pd
import pytest

from hydroturing import registry
from hydroturing.criteria import get
from hydroturing.criteria.base import FAIL, PASS, CriterionIncompatibleError
from hydroturing.criteria.roughness import normal_depth
from hydroturing.harness import build_case
from hydroturing.protocol import Case, RunResult

PROBE = registry.find_probe("momentum/roughness-response")
PARAMS = dict(PROBE.criteria[0].params)
STATIC = {"width_m": 120.0, "cross_section_shape": "rectangular", "bed_elevation_m": 75.0, "slope": 0.0015}
LABELS, Q, ROWS = ("low", "medium", "high"), (3.0, 6.0, 12.0), 120
SCORED = {p: slice((i + 1) * ROWS - 90, (i + 1) * ROWS) for i, p in enumerate(LABELS)}


def _run(n, q_factor=1.0, d_factor=1.0, edit=None, forcing_edit=None, **static):
    q = np.repeat(Q, ROWS) * q_factor
    depth = np.repeat([normal_depth(u, 120.0, n, 0.0015) for u in Q], ROWS) * d_factor
    if edit:
        edit(q, depth)
    time = pd.date_range("2001-01-01", periods=len(q), freq="D")
    forcing = pd.DataFrame({"time": time, "pr": np.repeat(Q, ROWS), "_plateau": np.repeat(LABELS, ROWS)})
    if forcing_edit:
        forcing_edit(forcing)
    case = Case(probe_id=PROBE.id, seed=1, forcing=forcing, static={**STATIC, "manning_n": n, **static},
                spinup_steps=0, timestep="PT1D")
    return RunResult(case, pd.DataFrame({"time": time, "dis": q, "stage": 75.0 + depth}), {}, 0.0)


def _score(smooth=None, rough=None):
    runs = {"smooth": _run(0.02, **(smooth or {})), "rough": _run(0.06, **(rough or {}))}
    return get("roughness_response")(runs, None, PARAMS)


def _ripple(column, *plateaus):
    def edit(q, depth):
        for p in plateaus:
            (q if column == "dis" else depth)[SCORED[p]] *= 1 + 0.03 * np.sin(np.arange(90) * 0.7)
    return edit


def test_the_published_limits():
    assert {k: PARAMS[k] for k in ("tolerance", "max_cv", "max_relative_trend", "steady_days")} == {
        "tolerance": 0.05, "max_cv": 0.015, "max_relative_trend": 0.01, "steady_days": 90}
    assert PARAMS["plateaus"] == list(LABELS)
    assert PROBE.min_scored_fraction == 1.0 and PROBE.min_window_days == 2772


def test_only_the_roughness_differs_between_the_variants():
    smooth, rough = build_case(PROBE, 7, "smooth"), build_case(PROBE, 7, "rough")
    assert smooth.forcing.equals(rough.forcing)
    assert {k for k in smooth.static if smooth.static[k] != rough.static[k]} == {"manning_n"}
    assert (smooth.static["manning_n"], rough.static["manning_n"]) == (0.02, 0.06)


def test_an_exact_pair_passes():
    result = _score()
    assert result.status == PASS and result.value < 1e-9


@pytest.mark.parametrize(("factor", "status"), [(0.951, PASS), (1.049, PASS), (0.949, FAIL), (1.051, FAIL)])
def test_discharge_may_move_by_five_percent(factor, status):
    result = _score(rough={"q_factor": factor})
    assert result.status == status
    assert ("discharge changed" in result.message) == (status == FAIL)
    assert "depth ratio" not in result.message or status == PASS


@pytest.mark.parametrize(("factor", "status"), [(0.951, PASS), (1.049, PASS), (0.949, FAIL), (1.051, FAIL)])
def test_the_depth_ratio_may_miss_by_five_percent(factor, status):
    assert _score(rough={"d_factor": factor}).status == status


def test_the_expected_ratio_uses_the_smooth_discharge():
    ratio = _score(rough={"q_factor": 0.96}).diagnostics["plateaus"]["high"]["r_pred"]
    assert ratio == pytest.approx(normal_depth(12.0, 120.0, 0.06, 0.0015) / normal_depth(12.0, 120.0, 0.02, 0.0015), rel=1e-9)


def test_a_shallower_rough_channel_is_named():
    assert "shallower" in _score(rough={"d_factor": 0.4}).message


@pytest.mark.parametrize("variant", ["smooth", "rough"])
@pytest.mark.parametrize(("column", "value"), [("dis", np.inf), ("dis", 0.0), ("dis", -1.0), ("stage", np.nan), ("stage", 0.0), ("stage", -0.1)])
def test_one_bad_value_on_a_scored_day_fails(variant, column, value):
    def edit(q, depth):
        (q if column == "dis" else depth)[SCORED["medium"].stop - 1] = value
    result = _score(**{variant: {"edit": edit}})
    assert result.status == FAIL and "medium" in result.message


@pytest.mark.parametrize("variant", ["smooth", "rough"])
@pytest.mark.parametrize("column", ["dis", "stage"])
@pytest.mark.parametrize("plateaus", [("low",), LABELS])
def test_an_unsteady_plateau_in_either_run_costs_the_pass(variant, column, plateaus):
    with pytest.raises(CriterionIncompatibleError):
        _score(**{variant: {"edit": _ripple(column, *plateaus)}})


def test_a_trend_within_the_scored_days_costs_the_pass():
    def edit(q, depth):
        q[SCORED["low"]] *= np.linspace(0.99, 1.01, 90)
    with pytest.raises(CriterionIncompatibleError):
        _score(rough={"edit": edit})


def test_a_failure_stands_when_another_plateau_is_skipped():
    result = _score(rough={"d_factor": 0.5, "edit": _ripple("dis", "low")})
    assert result.status == FAIL and result.diagnostics["skipped_plateaus"] == ["low"]


@pytest.mark.parametrize("static", [{"width_m": 121.0}, {"slope": 0.0016}, {"bed_elevation_m": 76.0},
                                    {"cross_section_shape": "trapezoidal"}, {"manning_n": 0.02}])
def test_a_pair_that_differs_in_anything_but_roughness_is_refused(static):
    with pytest.raises(ValueError):
        _score(rough=static)


def test_a_pair_with_different_weather_is_refused():
    def edit(forcing):
        forcing.loc[5, "pr"] += 1.0
    with pytest.raises(ValueError):
        _score(rough={"forcing_edit": edit})


def test_a_missing_plateau_is_refused_and_a_missing_output_fails():
    runs = {"smooth": _run(0.02), "rough": _run(0.06)}
    with pytest.raises(ValueError, match="missing plateau"):
        get("roughness_response")(runs, None, {**PARAMS, "plateaus": ["low", "flood"]})
    runs["rough"].table.drop(columns="stage", inplace=True)
    assert get("roughness_response")(runs, None, PARAMS).status == FAIL
