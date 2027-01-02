"""Temperature may change runoff on the intervention day, never before it."""

from dataclasses import replace
from hashlib import sha256

import numpy as np
import pandas as pd
import pytest

from hydroturing import registry
from hydroturing.criteria import CriterionIncompatibleError
from hydroturing.harness import build_case, evaluate_criteria, run_probe
from hydroturing.protocol import RunResult
from hydroturing.scoring import FAIL, NOT_SCORED, PASS
from hydroturing.seeds import gate_seeds


@pytest.fixture(scope="module")
def probe():
    return registry.find_probe("mass/temperature-causality")


@pytest.mark.parametrize("variant, expected", [
    ("control", "509b5849ea9f709380f0d471ce82ada667d38a1abe5ed8e36f36683581211ee0"),
    ("cool4", "5abc30d3a58090c3737c51ba6d7442d4bf87d559ae08727ef86f74bbb5a04f72"),
])
def test_version_one_weather_matches_archived_runs(probe, variant, expected):
    # First gate seed of the archived experiment. Use the generator's six
    # decimals and fixed line endings on every platform.
    case = build_case(probe, 1945015686, variant)
    data = case.forcing.to_csv(index=False, float_format="%.6f", lineterminator="\n")
    assert sha256(data.encode()).hexdigest() == expected


def test_only_later_cold_seasons_change(probe):
    for seed in gate_seeds(probe.id, probe.n_seeds):
        a, b = [build_case(probe, seed, v) for v in probe.variants]
        assert a.static == b.static
        pd.testing.assert_frame_equal(b.forcing, build_case(probe, seed, "cool4").forcing)
        pd.testing.assert_frame_equal(a.forcing.drop(columns="tas"), b.forcing.drop(columns="tas"))
        day = np.arange(len(a.forcing))
        cold = (day >= 730) & ((day % 365 >= 305) | (day % 365 < 120))
        np.testing.assert_allclose(a.forcing.tas - b.forcing.tas, 4.0 * cold)
        assert a.spinup_steps == 365 and len(day) == 2190


@pytest.fixture
def pair(probe):
    """A runoff-only model that responds on the first permissible day."""
    runs = {}
    for variant in probe.variants:
        case = build_case(probe, 7, variant)
        table = pd.DataFrame({"time": case.forcing.time, "mrro": 0.0})
        runs[variant] = RunResult(case, table, {}, 0.0)
    runs["cool4"].table.loc[730, "mrro"] = 1.0
    return runs


def score(pair, probe):
    result, = evaluate_criteria(pair, probe)
    return result


def test_custom_variant_names_are_used_for_scoring_and_diagnostics(pair, probe):
    criterion, = probe.criteria
    params = dict(criterion.params, control="baseline", cooled="winter")
    renamed = replace(probe, variants=("baseline", "winter"),
                      criteria=(replace(criterion, params=params),))
    runs = {"baseline": pair["control"], "winter": pair["cool4"]}
    assert score(runs, renamed).passed
    runs["winter"].table.loc[[730, 731], "mrro"] = np.nan
    result = score(runs, renamed)
    assert not result.passed
    assert result.diagnostics["non_finite_terms"] == [
        "'mrro' (2, the first on 2001-12-31) in variant 'winter'"
    ]


def test_only_scored_history_sets_tolerance(pair, probe):
    cold = pair["cool4"].table
    cold.loc[364, "mrro"] = 10.0  # excluded warmup output
    cold.loc[729, "mrro"] = 1e-6
    pair["control"].table.loc[1200, "mrro"] = 1000.0  # future peak cannot dilute leakage
    result = score(pair, probe)
    assert result.passed and result.value == pytest.approx(1.0)
    assert result.diagnostics["cause_step"] == 365
    cold.loc[729, "mrro"] = 1.01e-6
    assert not score(pair, probe).passed


@pytest.mark.parametrize("name", ["snw", "snm"])
def test_optional_outputs_have_independent_scales(pair, probe, name):
    for run in pair.values():
        run.table[name] = 20.0
    pair["cool4"].table.loc[365, name] += 1e-5
    assert score(pair, probe).passed
    pair["cool4"].table.loc[365, name] += 2e-5
    result = score(pair, probe)
    assert not result.passed and name in result.message
    assert result.diagnostics["prefix_ratios"][name] == pytest.approx(1.5)


def test_response_floor_is_separate_from_anticipation(pair, probe):
    pair["cool4"].table.loc[730, "mrro"] = 0.01
    result = score(pair, probe)
    assert not result.passed and "insufficient sensitivity" in result.message
    pair["cool4"].table.loc[730, "mrro"] = 0.01001
    assert score(pair, probe).passed


def test_no_snow_cannot_excuse_an_early_change(pair, probe):
    for run in pair.values():
        run.meta["zero_stores"] = ["snw"]
        run.table["snw"] = 0.0
    assert score(pair, probe).passed  # other processes can respond
    cold = pair["cool4"].table
    cold.loc[730, "mrro"] = 0.0
    with pytest.raises(CriterionIncompatibleError, match="no snow"):
        score(pair, probe)
    cold.loc[729, "mrro"] = 0.1
    result = score(pair, probe)
    assert not result.passed and "before" in result.message
    cold.loc[729, "mrro"] = 0.0
    cold.loc[900, "snw"] = 5.0  # contradicts the declaration
    assert not score(pair, probe).passed


@pytest.mark.parametrize("var", ["mrro", "snw", "snm"])
def test_nonfinite_output_fails_even_after_the_split(pair, probe, var):
    for run in pair.values():
        run.table[var] = 0.0
    pair["cool4"].table.loc[1033, var] = np.inf
    result = score(pair, probe)
    assert not result.passed and "non-finite" in result.message
    when = pair["cool4"].case.forcing.time.iloc[1033]
    term = f"'{var}' (1, the first on {when}) in variant 'cool4'"
    assert result.diagnostics["non_finite_terms"] == [term]
    assert term in result.message


@pytest.mark.parametrize("var", ["pr", "pet", "tas"])
def test_rejects_different_spinup(pair, probe, var):
    pair["cool4"].case.forcing.loc[42, var] += 1.0
    with pytest.raises(ValueError, match="identical"):
        score(pair, probe)


def test_identical_weather_has_no_intervention(pair, probe):
    pair["cool4"].case.forcing["tas"] = pair["control"].case.forcing.tas
    with pytest.raises(ValueError, match="tas"):
        score(pair, probe)


def test_change_in_another_input_is_not_a_temperature_pair(pair, probe):
    pair["cool4"].case.forcing.loc[750, "pet"] += 0.1
    with pytest.raises(ValueError, match="identical"):
        score(pair, probe)


@pytest.mark.parametrize("value", [0.0, np.nan])
def test_one_sided_snow_output_is_a_pairing_error(pair, probe, value):
    pair["cool4"].table["snw"] = value
    with pytest.raises(ValueError, match="both runs must report snw"):
        score(pair, probe)


def test_declared_snow_free_flex(probe):
    outcome = run_probe(registry.find_model("flex_lumped"), probe, gate_seeds(probe.id, 1))
    assert outcome.verdict == NOT_SCORED and "no snow" in str(outcome.incompatible)


def test_full_record_melt_factor_passes_the_other_tests(probe):
    model = registry.find_model("reference_future_snow")
    for name in ("mass/causality", "mass/snow-cooling-response", "mass/catchment-closure"):
        other = registry.find_probe(name)
        result = run_probe(model, other, gate_seeds(name, 1))
        assert result.verdict == PASS, (name, result)
    result = run_probe(model, probe, gate_seeds(probe.id, 1))
    assert result.verdict == FAIL and result.failing == ["temperature_causality"]
    assert result.criteria[0].diagnostics["prefix_ratios"]["mrro"] > 1.0
