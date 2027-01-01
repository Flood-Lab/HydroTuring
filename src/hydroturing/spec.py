"""Specifications for probes and models, loaded from YAML and schema-validated.

Deliberately dataclass-based rather than pydantic: the harness must run with
only numpy, pandas, PyYAML and jsonschema so that CI stays fast and a
contributor can run it without building a scientific Python stack.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import jsonschema
import yaml

REPO_ROOT = Path(__file__).resolve().parents[2]
SCHEMA_DIR = REPO_ROOT / "schemas"

# The contract's vocabulary, its names, units and signs, is schemas/lexicon.yaml,
# and this is the only place that reads it. Diagnostics stay out of STATE_VARS
# because closure sums every reported store: a temperature must never be added to
# water storage, and `lwsnl` is a share of `snw`, so counting it would count the
# same kilogram twice. Routing variables live in output/routing.csv rather than
# the one-row-per-timestep result table.
LEXICON = yaml.safe_load((SCHEMA_DIR / "lexicon.yaml").read_text(encoding="utf-8"))


def _output_group(group: str) -> tuple[str, ...]:
    return tuple(name for name, entry in LEXICON["output"].items() if entry["group"] == group)


FLUX_VARS = _output_group("flux")
STATE_VARS = _output_group("state")
DIAG_VARS = _output_group("diagnostic")
ROUTING_VARS = _output_group("routing")

UNITS = {
    **{name: entry["units"] for name, entry in LEXICON["output"].items()},
    "q_in": LEXICON["forcing"]["q_in"]["units"],
}

# Supported timesteps as ISO 8601 durations, and their length in days. Fluxes
# are always rates in mm per day whatever the step, so a per-step depth is
# the rate times the step length.
TIMESTEP_DAYS = {
    "PT1D": 1.0,
    "PT1H": 1.0 / 24.0,
    "PT15M": 1.0 / 96.0,
    "PT5M": 1.0 / 288.0,
    "PT1M": 1.0 / 1440.0,
}

# How much of the scored record a submitted model is evaluated on when its
# manifest does not say. A heavy model is tested on the largest flood event
# of the generated record, spinup included, rather than the full period: a
# month of daily output or a week of hourly output is enough to see the
# event and short enough to fit the container's time budget. Reference
# models always see the full record, because the acceptance gate runs on it.
DEFAULT_WINDOW_DAYS = {"PT1D": 30, "PT1H": 7, "PT15M": 7, "PT5M": 7, "PT1M": 7}
FULL_WINDOW = "full"

# These repository-owned baselines are the only code allowed to bypass the
# container boundary. A submitted manifest cannot opt itself into host access.
TRUSTED_SUBPROCESS_MODELS = {
    "reference_confined_aquifer",
    "reference_confined_aquifer_implicit",
    "reference_amplified_river_head",
    "reference_ignored_aquifer_conductance",
    "reference_half_aquifer_conductance",
    "reference_inflated_aquifer_storage",
    "reference_spatial_capacity",
    "reference_spatial_et",
    "reference_spatial_forcing",
    "reference_spatial_frozen",
    "reference_spatial_gain",
    "reference_spatial_loss",
    "reference_spatial_negative",
    "reference_bucket",
    "reference_coupled",
    "reference_snow_energy",
    "reference_degree_day",
    "reference_warming_free",
    "reference_diurnal_bias",
    "reference_abstraction_blind",
    "reference_soil_heat",
    "reference_frozen_soil",
    "reference_half_soil",
    "reference_two_head",
    "reference_constant_lambda",
    "reference_sublimation_blind",
    "reference_ground_dodge",
    "reference_energy_leak",
    "reference_calendar",
    "reference_cheater",
    "reference_degenerate",
    "reference_in_sample",
    "reference_leaky",
    "reference_streamflow_only",
    "reference_fixed_step",
    "reference_anticipating",
    "reference_cold_leak",
    "reference_calendar_melt",
    "reference_climatology",
    "reference_saturating",
    "reference_restless",
    "reference_slow_drift",
    "reference_gw_slow_drift",
    # Physical models from chrimerss/HydrologicModels: must pass every probe.
    "flex_lumped",
    "flex_topo",
    "sacsma_snow17",
    "reference_overflowing",
    "reference_thirsty",
    "reference_demand_leak",
    "reference_stuck_router",
    "reference_leaky_router",
    "reference_shallow_rating",
    "reference_area_leak",
    "reference_overshooting",
    "reference_sublimating",
    "reference_radiative",
    "reference_air_emitter",
    "reference_no_reflection",
    # Geometry-aware positive and deliberately wrong routing-lag baselines.
    "reference_snyder_router",
    "reference_instant_router",
    "reference_inverse_router",
    # Rating probes' own baselines: the momentum gauge suite runs in-process.
    "reference_rating",
    "reference_rating_drift",
    "reference_rating_inverted",
    "reference_flat_stage",
    # mass/exchange-response: three exact boundaries that must pass, and three
    # declared-exchange cheats that must not.
    "reference_driven_exchange",
    "reference_evolving_exchange",
    "reference_recharge_exchange",
    "reference_recharge_order_exact",
    "reference_recharge_blind",
    "reference_recharge_overshoot",
    "reference_noise_sink",
    "reference_token_exchange",
    "reference_steady_sink",
    "reference_snow_bypass",
    "reference_snowless",
    "reference_exchange_sign_error",
    "reference_exchange_exact",
    "reference_datum_exact",
    "reference_datum_dependent",
    "reference_zero_exchange",
    "reference_uniform_flow",
    "reference_saint_venant",
    "reference_fixed_celerity",
    "reference_fixed_depth_celerity",
    "reference_inverted_friction",
    "reference_clamped_geometry",
    "reference_pulse_leak",
    "reference_single_step_muskingum",
    "reference_sharpening_router",
    "reference_inverse_attenuation",
    "reference_frozen_router",
    "reference_muskingum_cunge",
    "reference_reach_mass_leaky",
    "reference_cancelling_channel_bias",
    "reference_unstable_muskingum",
    "reference_storage_cheat_router",
    "reference_roughness_blind_router",
    "reference_wrong_roughness",
    "reference_wrong_slope",
    "reference_network_exact",
    "reference_network_input_rescale",
    "reference_network_compensation",
    "reference_network_junction_loss",
    "reference_network_temporal_shift",
    "reference_network_stuck_router",
    "reference_network_leaky_router",
    "reference_network_negative",
    "reference_network_pulsed_pool",
    "reference_interception_blind",
    "reference_interception_wetter",
    "reference_interception_drier",
    "reference_interception_leaky",
    "reference_interception_no_canopy",
    "reference_soil_capacity_blind",
    "reference_soil_capacity_inverted",
    "reference_soil_capacity_leaky",
    "reference_soil_unbuffered",
    "reference_soil_repartition",
    "reference_soil_channel_park",
    "reference_soil_relabel",
    "reference_soil_gwex_import",
    "reference_annual_budyko",
    "reference_slope_blind",
    "reference_linear_slope",
    "reference_fixed_geometry",
    "reference_roughness_blind",
    "reference_clamped_roughness",
}


class SpecError(ValueError):
    """A probe or model manifest is malformed."""


def _load_schema(name: str) -> dict[str, Any]:
    with open(SCHEMA_DIR / name) as fh:
        return json.load(fh)


def _validate(payload: dict[str, Any], schema_name: str, source: Path) -> None:
    try:
        jsonschema.validate(payload, _load_schema(schema_name))
    except jsonschema.ValidationError as exc:
        loc = "/".join(str(p) for p in exc.absolute_path) or "<root>"
        raise SpecError(f"{source}: at {loc}: {exc.message}") from None


@dataclass(frozen=True)
class Criterion:
    """One pass/fail check. Every criterion is binary; there is no partial credit."""

    name: str
    params: dict[str, Any] = field(default_factory=dict)


@dataclass(frozen=True)
class ProbeSpec:
    id: str
    title: str
    law: str
    track: str
    version: int
    authors: tuple[dict[str, str], ...]
    citation: str
    requires_fluxes: tuple[str, ...]
    requires_states: tuple[str, ...]
    generator: str
    n_seeds: int
    timestep: str
    period_years: float
    spinup_days: int
    max_output_mb: float
    max_runtime_s: float
    variants: tuple[str, ...]
    criteria: tuple[Criterion, ...]
    must_pass: tuple[str, ...]
    must_fail: dict[str, str]
    provenance: str
    path: Path
    # Length of the scored record in days. `period_years` is the usual way
    # to say it; a short sub-daily probe says `period_days` instead.
    period_days: float = 0.0
    # A paired probe may run its variants at different steps, which is how a
    # resolution transform is expressed. Absent variants use `timestep`.
    variant_timesteps: dict[str, str] = field(default_factory=dict)
    # Which variants a model is run on: "all" of them, or "native_and_finer",
    # the variant at the model's own step and the next finer one, so that a
    # resolution probe measures every model against the step it was built
    # at and never asks a daily model for a month of minutes.
    variant_selection: str = "all"
    # The shortest evaluation window a probe's expectation holds over. A
    # sign of response to warming means nothing inside one month of a melt
    # or a dry-down; such a probe asks for at least a year, and a submitted
    # model's window is widened to it.
    min_window_days: int = 0
    # A run-time precondition may make an individual seed unscoreable. Require
    # this share of the requested seeds to remain before a verdict can be
    # decided; probes opt into partial coverage explicitly.
    min_scored_fraction: float = 1.0
    # Missing diagnostic outputs cause INCOMPLETE, as for missing fluxes.
    requires_diagnostics: tuple[str, ...] = ()
    # Reach-indexed variables requested from output/routing.csv.
    requires_routing: tuple[str, ...] = ()
    # Case-supplied inputs the verdict rests on: forcing columns and
    # static.json keys a model must declare it consumes, or it is judged
    # against values it never read and is INCOMPATIBLE instead.
    requires_forcing: tuple[str, ...] = ()
    requires_static: tuple[str, ...] = ()

    # Controls that must trip their declared criterion and nothing else.
    # Most broken references trip a second criterion as a side effect and
    # that is harmless, but a control whose whole job is to separate one
    # failure mode from another stops doing it the moment it trips two.
    must_fail_only: tuple[str, ...] = ()

    @property
    def required_vars(self) -> tuple[str, ...]:
        return self.requires_fluxes + self.requires_states + self.requires_diagnostics

    @property
    def slug(self) -> str:
        return self.id.replace("/", "__")

    @property
    def generator_path(self) -> Path:
        return self.path / self.generator

    @property
    def dt_days(self) -> float:
        return TIMESTEP_DAYS[self.timestep]

    def timestep_for(self, variant: str | None) -> str:
        """The step a variant runs at; the probe's own step unless declared."""
        if variant is None:
            return self.timestep
        return self.variant_timesteps.get(variant, self.timestep)

    @property
    def timesteps(self) -> tuple[str, ...]:
        """Every step this probe runs a model at, control first."""
        steps = [self.timestep]
        for variant in self.variants:
            step = self.timestep_for(variant)
            if step not in steps:
                steps.append(step)
        return tuple(steps)

    def spinup_steps_for(self, variant: str | None = None) -> int:
        return int(round(self.spinup_days / TIMESTEP_DAYS[self.timestep_for(variant)]))

    def n_steps_for(self, variant: str | None = None) -> int:
        """Rows a generator must produce for a variant: spinup plus the period."""
        dt = TIMESTEP_DAYS[self.timestep_for(variant)]
        return int(round(self.period_days / dt)) + self.spinup_steps_for(variant)

    @property
    def control(self) -> str | None:
        """The variant every single-run criterion is scored against.

        None for an ordinary probe, which has one case per seed. For a paired
        probe the first declared variant is the control, and the others are
        the counterfactuals it is compared with.
        """
        return self.variants[0] if self.variants else None

    @property
    def headline(self) -> tuple[str, ...]:
        """The criteria this probe exists to score, in declaration order.

        On a paired probe these are its paired criteria: the variants are run
        for them alone, and every single-run criterion beside them is scored
        on the control as a precondition. A probe with one case per seed has
        no such mark, and its declaration order is no guide either, since a
        precondition is often listed first. Its gate stands in: the criteria
        its `must_fail` baselines are declared to trip, which are the
        failures the probe is shown to catch.
        """
        # The package, not criteria.base: importing it is what fills the registry.
        from hydroturing.criteria import is_paired  # noqa: PLC0415

        paired = tuple(c.name for c in self.criteria if is_paired(c.name))
        if paired:
            return paired
        caught = set(self.must_fail.values())
        return tuple(c.name for c in self.criteria if c.name in caught)


@dataclass(frozen=True)
class ModelManifest:
    name: str
    version: str
    entrypoint: tuple[str, ...]
    # Every step the model can be run at, native step first. A model that
    # only works at one resolution lists one, and is INCOMPATIBLE with any
    # probe that needs another: that is a finding, not a failure to run.
    timesteps: tuple[str, ...]
    emits_fluxes: tuple[str, ...]
    emits_states: tuple[str, ...]
    runner: str
    needs_forcing: tuple[str, ...]
    supports_perturbation: bool
    resources: dict[str, Any]
    authors: tuple[str, ...]
    license: str
    description: str
    path: Path
    # Days of the scored record the model is evaluated on: a positive integer,
    # FULL_WINDOW for the whole record, or None to take the default for the
    # kind of model (see DEFAULT_WINDOW_DAYS).
    window_days: int | str | None = None
    # Diagnostics the model reports in addition to its fluxes and states.
    emits_diagnostics: tuple[str, ...] = ()
    # Reach-indexed variables written to output/routing.csv.
    emits_routing: tuple[str, ...] = ()
    # Static inputs the adapter cannot run without.
    needs_static: tuple[str, ...] = ()
    # Optional inputs the adapter consumes whenever the case supplies them.
    uses_forcing: tuple[str, ...] = ()
    uses_static: tuple[str, ...] = ()
    # For a row step the solver cannot take, the shorter step it runs at inside
    # that row with the row's values held flat. Never the native step, and the
    # harness passes it only on a single-step probe, so a resolution probe always
    # sees one model step per row.
    substeps: dict[str, str] = field(default_factory=dict)

    @property
    def timestep(self) -> str:
        """The native step, which is what a single-step probe is matched on."""
        return self.timesteps[0]

    def supports_timestep(self, timestep: str) -> bool:
        return timestep in self.timesteps

    @property
    def emitted(self) -> tuple[str, ...]:
        return self.emits_fluxes + self.emits_states + self.emits_diagnostics

    def missing_for(self, probe: ProbeSpec) -> list[str]:
        """Variables the probe needs that this model never reports.

        A non-empty result means the probe is not scored, N/A with reason
        INCOMPLETE: the model cannot demonstrate conservation because it never
        says enough to be checked, and it has not violated it either.
        """
        missing = [v for v in probe.required_vars if v not in self.emitted]
        missing.extend(
            v for v in probe.requires_routing if v not in self.emits_routing
        )
        return missing


def load_probe(path: str | Path) -> ProbeSpec:
    path = Path(path)
    spec_file = path / "probe.yaml" if path.is_dir() else path
    directory = spec_file.parent
    with open(spec_file) as fh:
        raw = yaml.safe_load(fh)
    if not isinstance(raw, dict):
        raise SpecError(f"{spec_file}: probe.yaml must be a mapping")
    _validate(raw, "probe.schema.json", spec_file)

    expected_id = f"{directory.parent.name}/{directory.name}"
    if raw["id"] != expected_id:
        raise SpecError(
            f"{spec_file}: id '{raw['id']}' does not match its location "
            f"(expected '{expected_id}')"
        )

    case = raw["case"]
    if not (directory / case["generator"]).exists():
        raise SpecError(f"{spec_file}: generator '{case['generator']}' not found")

    criteria = []
    for item in raw["criteria"]:
        (name, params), = item.items()
        criteria.append(Criterion(name=name, params=params or {}))

    names = [c.name for c in criteria]
    if len(names) != len(set(names)):
        raise SpecError(f"{spec_file}: duplicate criterion names in `criteria`")

    # JSON Schema can validate the shape of a criterion declaration, but the
    # executable registry is the authority on which criterion names exist.
    from hydroturing import criteria as criteria_mod  # noqa: PLC0415

    unknown = [name for name in names if name not in criteria_mod.CRITERIA]
    if unknown:
        raise SpecError(
            f"{spec_file}: unknown criteria {unknown}; known criteria are "
            f"{sorted(criteria_mod.CRITERIA)}"
        )

    for model, criterion in raw["baselines"]["must_fail"].items():
        if criterion not in names:
            raise SpecError(
                f"{spec_file}: baselines.must_fail['{model}'] names criterion "
                f"'{criterion}', which this probe does not define"
            )

    for model in raw["baselines"].get("must_fail_only", []):
        if model not in raw["baselines"]["must_fail"]:
            raise SpecError(
                f"{spec_file}: baselines.must_fail_only names '{model}', which "
                "is not one of this probe's must_fail baselines"
            )

    variants = tuple(case.get("variants", []))
    _check_variants(spec_file, criteria, variants)

    if "period_days" in case:
        period_days = float(case["period_days"])
    else:
        period_days = float(case["period_years"]) * 365.0
    period_years = float(case.get("period_years", period_days / 365.0))

    variant_timesteps = dict(case.get("timesteps", {}))
    unknown_variants = [v for v in variant_timesteps if v not in variants]
    if unknown_variants:
        raise SpecError(
            f"{spec_file}: case.timesteps names {unknown_variants}, which are not "
            f"in case.variants {list(variants)}"
        )
    if variants and variant_timesteps.get(variants[0], case["timestep"]) != case["timestep"]:
        raise SpecError(
            f"{spec_file}: the control variant '{variants[0]}' must run at "
            f"case.timestep ({case['timestep']})"
        )
    if case.get("variant_selection", "all") == "native_and_finer":
        steps = {variant_timesteps.get(v, case["timestep"]) for v in variants}
        if len(steps) != len(variants):
            raise SpecError(
                f"{spec_file}: variant_selection native_and_finer needs every "
                "variant at a distinct step"
            )

    requires = raw.get("requires", {})
    # Refuse a required name no manifest can declare, as load_model refuses an
    # unknown emission: a typo would make every model INCOMPLETE, and a flux
    # asked for as a state would be met by the flux and never noticed.
    unknown = [
        name
        for key, known in (
            ("fluxes", FLUX_VARS),
            ("states", STATE_VARS),
            ("diagnostics", DIAG_VARS),
            ("routing", ROUTING_VARS),
        )
        for name in requires.get(key, [])
        if name not in known
    ]
    if unknown:
        raise SpecError(f"{spec_file}: unknown variables in requires: {unknown}")
    if requires.get("routing") and "routing_network" not in requires.get(
        "static", []
    ):
        raise SpecError(
            f"{spec_file}: requires.routing also needs requires.static "
            "to include routing_network"
        )
    return ProbeSpec(
        id=raw["id"],
        title=raw["title"],
        law=raw["law"],
        track=raw["track"],
        version=raw["version"],
        authors=tuple(raw["authors"]),
        citation=raw.get("citation", ""),
        requires_fluxes=tuple(requires.get("fluxes", [])),
        requires_states=tuple(requires.get("states", [])),
        requires_diagnostics=tuple(requires.get("diagnostics", [])),
        requires_routing=tuple(requires.get("routing", [])),
        requires_forcing=tuple(requires.get("forcing", [])),
        requires_static=tuple(requires.get("static", [])),
        generator=case["generator"],
        n_seeds=case["n_seeds"],
        timestep=case["timestep"],
        period_years=period_years,
        spinup_days=case["spinup_days"],
        period_days=period_days,
        variant_timesteps=variant_timesteps,
        variant_selection=case.get("variant_selection", "all"),
        min_window_days=int(case.get("min_window_days", 0)),
        min_scored_fraction=float(case.get("min_scored_fraction", 1.0)),
        max_output_mb=case.get("max_output_mb", 5.0),
        max_runtime_s=case.get("max_runtime_s", 120.0),
        variants=tuple(case.get("variants", [])),
        criteria=tuple(criteria),
        must_pass=tuple(raw["baselines"]["must_pass"]),
        must_fail=dict(raw["baselines"]["must_fail"]),
        must_fail_only=tuple(raw["baselines"].get("must_fail_only", [])),
        provenance=raw.get("provenance", ""),
        path=directory,
    )


def _check_variants(spec_file: Path, criteria: list[Criterion], variants: tuple[str, ...]) -> None:
    """Paired criteria and `case.variants` have to agree.

    A paired criterion compares the model's answer across two runs of the same
    seed. Declaring one without variants asks for a comparison with nothing to
    compare against; declaring variants without one runs the model twice and
    then ignores the second answer. Both are silent no-ops at run time, which
    is why they are errors here.

    Imported inside the function: the criteria package imports this module, so
    the registry is only populated once this one has finished loading.
    """
    from hydroturing.criteria.base import is_paired  # noqa: PLC0415

    paired = [c.name for c in criteria if is_paired(c.name)]
    if paired and not variants:
        raise SpecError(
            f"{spec_file}: criteria {paired} compare runs of the same seed, "
            "so `case.variants` must name the cases to compare"
        )
    if variants and not paired:
        raise SpecError(
            f"{spec_file}: `case.variants` runs the model {len(variants)} times "
            "per seed, but no criterion compares the results"
        )


def load_model(path: str | Path) -> ModelManifest:
    path = Path(path)
    spec_file = path / "model.yaml" if path.is_dir() else path
    directory = spec_file.parent
    with open(spec_file) as fh:
        raw = yaml.safe_load(fh)
    if not isinstance(raw, dict):
        raise SpecError(f"{spec_file}: model.yaml must be a mapping")
    _validate(raw, "model.schema.json", spec_file)

    if raw["name"] != directory.name:
        raise SpecError(
            f"{spec_file}: name '{raw['name']}' does not match directory "
            f"'{directory.name}'"
        )

    runner = raw.get("runner", "docker")
    if runner == "subprocess" and raw["name"] not in TRUSTED_SUBPROCESS_MODELS:
        raise SpecError(
            f"{spec_file}: runner 'subprocess' is reserved for trusted reference "
            "models; submitted models must use runner 'docker'"
        )

    unknown = [v for v in raw["emits"]["fluxes"] if v not in FLUX_VARS]
    unknown += [v for v in raw["emits"]["states"] if v not in STATE_VARS]
    unknown += [v for v in raw["emits"].get("diagnostics", []) if v not in DIAG_VARS]
    unknown += [v for v in raw["emits"].get("routing", []) if v not in ROUTING_VARS]
    if unknown:
        raise SpecError(f"{spec_file}: unknown variables in emits: {unknown}")

    if raw["emits"].get("routing") and "routing_network" not in {
        *raw.get("needs_static", []),
        *raw.get("uses_static", []),
    }:
        raise SpecError(
            f"{spec_file}: emits.routing also needs needs_static or "
            "uses_static to include routing_network"
        )

    declared = raw["timestep"]
    timesteps = tuple(declared) if isinstance(declared, list) else (declared,)
    if len(set(timesteps)) != len(timesteps):
        raise SpecError(f"{spec_file}: timestep lists a step twice")

    substeps = dict(raw.get("substep", {}))
    for row_step, step in substeps.items():
        if row_step not in timesteps:
            raise SpecError(f"{spec_file}: substep names {row_step}, which timestep does not list")
        if row_step == timesteps[0]:
            raise SpecError(
                f"{spec_file}: substep names the native step {row_step}; a model "
                "runs one step per row at the step it was built at"
            )
        ratio = TIMESTEP_DAYS[row_step] / TIMESTEP_DAYS[step]
        if ratio <= 1.0 or abs(ratio - round(ratio)) > 1e-9:
            raise SpecError(f"{spec_file}: substep {step} does not divide a {row_step} row evenly")

    return ModelManifest(
        name=raw["name"],
        version=str(raw["version"]),
        entrypoint=tuple(raw["entrypoint"]),
        timesteps=timesteps,
        emits_fluxes=tuple(raw["emits"]["fluxes"]),
        emits_states=tuple(raw["emits"]["states"]),
        emits_diagnostics=tuple(raw["emits"].get("diagnostics", [])),
        emits_routing=tuple(raw["emits"].get("routing", [])),
        runner=runner,
        needs_forcing=tuple(raw.get("needs_forcing", [])),
        needs_static=tuple(raw.get("needs_static", [])),
        uses_forcing=tuple(raw.get("uses_forcing", [])),
        uses_static=tuple(raw.get("uses_static", [])),
        supports_perturbation=bool(raw.get("supports", {}).get("perturbation", False)),
        resources=raw.get("resources", {}),
        authors=tuple(raw.get("authors", [])),
        license=raw.get("license", ""),
        description=raw.get("description", ""),
        path=directory,
        window_days=raw.get("window_days"),
        substeps=substeps,
    )
