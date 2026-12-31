# Writing a probe

A probe is a conservation law made executable. It defines a generated case, a
set of binary criteria, and the reference models it must be able to separate.

## Propose it first

Open a [probe proposal](../../../issues/new?template=probe_proposal.yml)
before you build. The form asks how an unphysical model would pass your probe,
and it is much cheaper to discover that it would in a paragraph than in three
hundred lines. A maintainer labels the issue `accepted` and assigns it to you;
then fork the repository, work through the rest of this page, and open a pull
request from your fork when the gate is green.

One merged probe earns co-authorship on the benchmark paper, as do five
accepted model proposals. See [CONTRIBUTING.md](../CONTRIBUTING.md#credit).

## Start from a template

```bash
ht init-probe --list-templates           # what shapes are available
ht init-probe                            # writes probe-draft.yaml
#   ... fill in the fields ...
ht init-probe --from probe-draft.yaml    # creates probes/<law>/<slug>/
```

`--template <kind>` starts from a probe of that shape instead of the plain
one, and brings a matching generator skeleton with it.

| Template | The question it asks |
| --- | --- |
| `default` | does the budget close over one generated case |
| `extrapolation-space` | does it still close on catchments outside the range models are fitted to |
| `extrapolation-time` | does it still close under conditions outside anything earlier in the record |
| `counterfactual` | add water to the same case and ask where it went |
| `invariance` | change something the physics does not depend on and require nothing to move |

Each of these ships filled-in baselines and passes `ht gate` as scaffolded, so
you can run the gate before you have written a line of physics and see it
separate the reference models. Then replace the placeholder case with yours.

The draft is heavily commented. Lines beginning `#!` are guidance and are
stripped from the generated `probe.yaml`; your own `#` comments are kept.

What you get already validates and already honours the length contract, so
your first `ht gate` fails on your physics rather than on scaffolding.

```
probes/<law>/<slug>/
  probe.yaml     spec, schema-validated, carries your authorship
  generate.py    generate(seed) -> (DataFrame, dict)
  README.md      the physics in prose
```

`authors` in `probe.yaml` is the record the paper's author list is built
from, so fill it in as it should be printed: `name` and `affiliation`
(department and city, or "independent") for every author, and `orcid` where
you have one. The build checks that every merged probe's authors carry an
affiliation. See [CONTRIBUTING.md](../CONTRIBUTING.md#credit).

`probes/mass/catchment-closure/` is the reference implementation. Read it
before you start.

## The generator

```python
def generate(seed: int) -> tuple[pd.DataFrame, dict]:
    rng = np.random.default_rng(seed)
    ...
    return forcing, static
```

Requirements:

- deterministic given the seed, byte for byte
- a `time` column
- exactly the period plus the spinup, counted in rows at the probe's step:
  `period_years * 365 + spinup_days` rows for a daily probe, and for a
  sub-daily one `(period_days + spinup_days) / step`, where `period_days`
  may replace `period_years` in `case`
- fluxes as rates in mm per day whatever the step, so a minute of rain at
  one millimetre is a rate of 1440 mm/day
- no committed data files; CI rejects anything over 1 MB under `probes/`

Determinism is not a nicety. A benchmark whose failures cannot be reproduced
is unusable the first time a result is disputed.

## Required variables

`requires` names the inputs and outputs that the verdict depends on. Ask for
only what the probe actually uses: a model that cannot supply a requested
output is N/A with reason INCOMPLETE, not a physics failure.

A reach-indexed routing probe declares its routing outputs separately from the
catchment-level `fluxes` and `states`:

```yaml
requires:
  routing: [reach_q_in, q_out, channel_storage]
  static: [routing_network]
```

Its generator must supply `static["routing_network"]["reaches"]` as a
non-empty list of unique, non-empty string IDs. The adapter writes the
requested variables to `output/routing.csv`, with one row for every forcing
time and declared reach.

## Criteria

Each entry in `criteria` names a registered criterion and its parameters.
Every one is binary.

| Criterion | Asserts | Scored over |
| --- | --- | --- |
| `closure` | the declared budget closes to within a share of the driving flux; `states` can scope the storage term, `optional_sinks` may be absent, and `segment_column` scores contiguous labelled stretches separately so opposite residuals cannot cancel | one run or contiguous labelled stretches |
| `event_water_closure` | every complete precipitation event satisfies `abs(R) <= max(threshold * P, absolute_tolerance_mm)`; defaults 0.05 and 0.001 mm; reports the worst residual / allowance against 1, with up to 20 failed events and summary percentiles | complete post-spinup wet events in one run, using supplied rain and all reported water stores |
| `state_bounds` | every reported storage stays physical; an upper bound named after a static key is N/A for a model that does not consume it, unless the store runs away | one run |
| `total_storage_drift` | total reported water storage changes by no more than a precipitation-relative allowance over the final repeated block | one run |
| `groundwater_balance` | recharge, the net river-aquifer exchange and any declared aquifer boundary term (`sources`) add up to the change in `gw`, on every step and over the record; reports the worse residual / allowance against 1 | one run |
| `exchange_components` | the signed components `gw_to_sw <= 0` and `sw_to_gw >= 0` sum to the reported net exchange; reports the worse of residual and sign excess / tolerance against 1 | one run |
| `exchange_directions` | the aquifer both gains from and loses to the river by at least `minimum_gross_mm` over the scored record | one run |
| `et_plausible` | cumulative ET is non-negative and bounded by potential ET; a row may be net of condensation | one run |
| `non_degenerate` | the partition and the response are non-trivial | one run |
| `snowpack_response` | snow storage grows to a material fraction of integrated cold-stage precipitation and is depleted during the following melt stage | complete accumulation-storage-melt cycles in one run |
| `forcing_fidelity` | the model reports back the forcing it was given | one run |
| `regime_transfer` | closure holds out of range as well as in range | labelled stretches |
| `counterfactual_response` | added or removed water is partitioned, not absorbed; `perturbed` may name one variant or a list, each scored against the control | paired runs |
| `invariance` | a transform the physics ignores changes nothing | paired runs |
| `datum_flux_invariance` | a common vertical datum shift leaves groundwater exchange unchanged, with a nonzero activity guard | paired runs |
| `aquifer_recharge_ordering` | added direct aquifer recharge cannot lower storage or reverse incremental exchange, and is conserved cumulatively | paired runs |
| `aquifer_equilibrium_bounds` | source-free confined storage stays between the neutral control and the excursion prescribed by river head and storativity; checks both head directions and every interval | paired runs |
| `resolution_invariance` | integrated volumes agree between the same weather at two steps | paired runs at different steps |
| `response_sign` | perturb one driver both ways, hold the rest: each response must point the way physics says, by a real share of the change in demand | paired runs |
| `rain_timing_response` | the same rain moved from the season of high demand into the season of low demand must run off more, by a real share of the rain, and evaporation must not rise | paired runs |
| `causality` | nothing may change before an added storm, and runoff must answer it after | paired runs |
| `dry_down` | without rain, runoff and storages only fall, and no more drains than was held | one run, rainless record |
| `steady_state` | under constant weather everything settles, runoff stays below the rain, and the budget balances | one run, constant record |
| `monotone_response` | scaling a storm up a ladder cannot lower runoff, add more runoff than rain, or fail to run off most of an extreme | paired runs, a ladder |
| `runoff_bounds` | integrated runoff lies between rain minus demand minus storage and rain plus storage; needs runoff only | one run |
| `response_nonnegativity` | after an added storm the perturbed runoff is never below the control's, on any step | paired runs |
| `antecedent_monotonicity` | the same storm after more rain runs off more, and no more than the extra rain | paired runs |
| `phase_invariance` | the same water as rain instead of snow leaves the integrated volumes within a share of the rain | paired runs |
| `cooling_response` | along a ladder of colder winters over the same precipitation, the coldest rung moves the runoff centre of timing, averaged over the water years, at least 3 days later with at least 5% less winter runoff, and a reported snowpack neither shrinks nor melts out earlier at any rung; N/A for a model that declares no snow store and reports none | paired runs, a ladder |
| `frozen_pulse` | precipitation added in hard frost leaves the runoff unmoved until the frost spell ends and reaches it by the end of the record, while the same water in mild air reaches it over the same days; all three as shares of the added depth, from runoff alone; N/A for a model that declares no snow store, reports no snow and answers the water in the frost about as it does in mild air | paired runs, cold and mild |
| `demand_consistency` | evaporation reaches demand when the model's own soil is wettest, never exceeds it, and falls when driest | one run |
| `energy_closure` | net radiation is accounted for by the heat fluxes leaving the surface: the cumulative residual of signed `rn` against the `sinks` stays within `threshold` of accumulated `abs(rn)`, or the mean step residual within the absolute `floor` | one run |
| `energy_closure_by_phase` | the mean absolute surface-energy residual in each contiguous day or night stays within the larger of the relative radiation tolerance and the absolute flux floor | one run, contiguous day/night blocks |
| `radiative_identity` | upward longwave equals what the reported surface temperature emits plus the reflected downward longwave, at every step, within the larger of a relative tolerance and an absolute floor; emissivity comes from `static.json` | one run, instantaneous values |
| `soil_heat_storage` | interval boundary heat input agrees with fixed-layer temperature change and prescribed heat capacity | one run, separate heating/recovery phases |
| `melt_energy` | over a labelled melt block, the surface energy residual equals the fusion the reported ice change demanded plus what warming the pack cost; the ice is `snw - lwsnl` and the warming is `-d(csnow)`, both self-reported, so the two rows it differences carry seven contract checks, one of them read on every step | one run, labelled blocks |
| `penman_monteith_vpd_response` | across `humid`, `dry_air` and `windy_dry` runs under identical downward radiation, verifies Clausius-Clapeyron sub-saturation positivity, albedo-free differential First-Law closure `d(hfls + hfss + hfg + rlus) ~= 0`, VPD-driven evaporation gain and evaporative cooling bounded by open-water aerodynamic scaling, and wind-driven aerodynamic evaporation enhancement | paired runs, three atmospheric-demand variants |
| `routing_conservation` | the channel store is non-negative and never exceeds `max_lag_days` of the largest recent runoff, plus `min_allowance_mm` | one run |
| `lag_time_bounds` | rainfall-to-runoff peak lag lies inside a broad duration-corrected Snyder envelope derived from public catchment geometry | paired runs, a geometry ladder |
| `scaling_monotonicity` | peak lag does not materially reverse and grows by a resolvable amount across catchment scales | paired runs, a geometry ladder |
| `interception_response` | a declared static capacity change must not raise runoff or lower evaporation, the paired budget must account for the difference, and the evaporation response must exist; the residual allowance scales with the water moved | paired runs, two capacity variants |
| `evaporative_demand_response` | higher potential evaporation must not lower evaporation or raise runoff, the paired budget must account for the difference, and the net catchment response (after subtracting extra imported `gwex`) must exist; only `pet` may differ between the paired forcings | paired forcing runs, low and high pet |
| `soil_capacity_response` | a declared root-zone `soil_capacity_mm` increase may not raise cumulative runoff or lower cumulative evaporation, must reduce cumulative runoff by `runoff_floor`, must raise cumulative and rainless-drydown evaporation (net of any additional positive `gwex` import) by `response_floor` and `dry_evap_floor`, must enter drydowns with `onset_storage_floor` additional `mrso` and draw down `dry_storage_floor` of `mrso` across them, and must close both whole-record and per-drydown paired budgets across all reported stores | paired runs, two capacity variants |
| `rating_monotonic` | stage does not fall against its running maximum as the abscissa rises: equal-count bin medians are taken over the abscissa and the summed running-maximum deficit is compared with an explicit `tolerance` when one is given, and otherwise with 8% of the rating's span. The share is that large because a stage read off a store is hysteretic by construction, and its binned rating dips below its own running maximum by a visible fraction of the span for that reason alone | one run |
| `rating_loop` | where the gauge loops against the reach's store, the loop must be small enough to be noise or run the right way: at the same storage the rising limb sits lower than the falling one. A single-valued rating, or a loop below `min_loop_m` with an inconsistent sign across bins, is read as "no loop" and passes | one run |
| `uniform_flow_friction` | on each labelled low, medium and high steady plateau, the reported discharge and stage must make Manning friction slope agree with the declared bed slope for the explicit rectangular section; CV and first-to-last-quarter trend gates reject blocks that have not converged | one run, three labelled plateaus |
| `gravity_friction_invariance` | across three steady-flow variants (`base`, `compensated` with `4 S_0, 2 n_0`, and `steep` with `4 S_0, n_0`), steady discharge stays invariant, compensated depth matches base depth within 5%, and steep depth drops by the exact rectangular Manning ratio within 5% | paired runs, three reach variants × three labelled plateaus |
| `wave_celerity_bounds` | paired short/long reaches estimate transient celerity from response-centroid delay; celerity must be downstream, within the declared relative allowance of rectangular Manning dQ/dA, and increase by more than the configured state-separation margin from low to medium to high flow | paired runs, three hydraulic states × two reach lengths |
| `pulse_volume` | the outlet settles on the prescribed base flow before the pulse, and the pulse volume, measured from that settled outflow, leaves the reach within a relative tolerance | one run; the probe sets `all_variants` |
| `slope_roughness_ordering` | the centroid travel time of a pulse falls on a steeper bed and rises on a rougher one; a travel time at or below `min_travel_time_hours` fails | paired runs, three reach geometries |
| `slope_roughness_scaling` | the two travel-time ratios match the ratios of the rectangular Manning dQ/dA within a relative tolerance; the reach length cancels | paired runs, three reach geometries |
| `flood_volume` | the outlet settles on the prescribed base flow before the flood, and the flood volume, measured from that settled outflow, leaves the reach within a relative tolerance | one run; the probe sets `all_variants` |
| `flood_peak_growth` | the outlet peak exceeds the inlet peak by no more than a share of the prescribed flood amplitude | paired runs, each of two reach lengths |
| `flood_dip` | the outflow falls below the prescribed base flow by no more than a share of the flood amplitude | paired runs, each of two reach lengths |
| `flood_peak_length_order` | the longer reach's peak exceeds the shorter one's by no more than a share of the flood amplitude | paired runs, two reach lengths |
| `froude_subcritical` | the share of scored steps on which the reach went supercritical (`Fr > 1 + tolerance`) stays within `max_exceed_fraction`, with `Fr = abs(Q) / (w * d**1.5 * sqrt(g))` read from the model's own stage and discharge and the case's declared width, the depth being `stage - bed_elevation_m`; a step is excused only when no flow column the model reports shows water moving, so a zero written into `dis` while `mrro` still carries the water is scored on `mrro`, and a shallow depth is scored at the one-centimetre floor rather than skipped and a depth above `max_depth_m` is refused rather than scored; a model reporting a depth where the contract asks for a level is N/A (INCOMPATIBLE) rather than failed, a non-finite reading is failed rather than dropped out of the mask, and below `min_scored_fraction` steps carrying flow the case is degenerate and the criterion refuses to score | one run |

`stage` is an elevation on a case-declared fixed datum. A criterion that forms
water depth, or any ratio or power of the level, must include
`bed_elevation_m` in `requires.static` and use the shared `depth_series(run)`
helper; it may not infer a datum. A criterion that uses only differences of
stage does not need the bed elevation because a fixed datum cancels.

A criterion answers for every result column it reads. The reader refuses a
blank only in the columns the probe requires, not in a declared `gwex` or a
store the model reports besides, and it leaves an infinity in `result.csv` to
the criteria. A NaN compares false against every limit, so one bad value would
switch the check off and read as a pass. Hand every column the criterion reads
to `refuse_non_finite` in `criteria/base.py` before the first comparison, with
the stores whose value at the end of the spinup is read as `initial`. A column
the model does not report is skipped. Leave out a column the criterion does not
use on this record, as `non_degenerate` does with `gwex` when no rain falls: a
gap there must not fail a model that could have omitted the column.

Picking a denominator for `closure` and `regime_transfer`:

| Denominator | Use for | Floor |
| --- | --- | --- |
| `sum_pr` | water budgets | not needed, precipitation is non-negative |
| `sum_inflow` | routing | not needed |

Both are non-negative, so the same series is the budget's source and its
denominator. An energy budget is not a denominator of `closure`: net
radiation changes sign every night, so the budget needs the signed `rn`
while the denominator needs its absolute value. Score it with
`energy_closure`, which divides by accumulated `abs(rn)`, carries the absolute
floor the night needs, and does not difference the water stores. An older
`sum_abs_rn` denominator put `abs(rn)` into the budget itself, failing a budget
that closed exactly on every step by twice the night-time radiation; both
criteria now refuse it by name.

`sum_inflow` reads the public forcing column `q_in`: prescribed river inflow
in m3/s, positive into the routing control volume. Before comparing it with
the suite's mm/day water fluxes and mm storages, both criteria convert each
row to catchment-equivalent depth using `area_km2`, through one shared
conversion, as `q_in * 86.4 * dt_days / area_km2`; a probe using this
denominator therefore also needs that static area, and either criterion
refuses the case when it is missing or not positive. Read as raw m3/s, 1 m3/s
through 100 km2 balanced by 0.864 mm/day of outflow would show a 13.6 %
residual. The probe must list `q_in` under
`requires.forcing`, and an eligible model must actually consume it through
`needs_forcing` or `uses_forcing`; see the /io contract in `AGENTS.md`. A
missing or infinite `q_in` in the scored window is malformed forcing, and both
criteria refuse the case rather than score it.

The same conversion applies to the other side of the budget. A routing model
such as mizuRoute or RVIC reports its routed outflow only as `dis`, in m3/s,
so a probe scoring it lists `sinks: [dis]`, and every water budget spreads a
`dis` term over `area_km2` exactly as it spreads `q_in`. That holds for the
sinks of `closure` and `regime_transfer` and for the terms of
`counterfactual_response` and `human_abstraction`, whatever the denominator,
and each refuses a `dis` term when the area is missing or not positive. Left
in raw m3/s, a reach passing on all of its inflow would show a 15.7 %
residual, and one losing 10 % of it would pass at 4.2 %.

### Labelled stretches

`regime_transfer` scores parts of one record separately and compares them,
which is how a failure confined to a rare stretch is kept from being diluted
by an ordinary one. The generator marks each step with a `_regime` column.
Like `closure`, it counts a declared exchange with the outside (`gwex` unless
`sources` names others) as a source in each stretch's budget and leaves it out
of the denominator. A model may leave an optional term out, but one it reports
with a missing or infinite value fails the criterion, which names the column.
That covers the scored window and, for a store, the state carried into it.

Any column whose name begins with `_` is an annotation: the criteria see it and
the harness strips it before staging, so the model never receives it. That is
not a detail. A column called `_regime` whose values are `ordinary` and
`anomaly` would otherwise tell a model exactly which part of the record it is
being judged on.

### Paired runs

`case.variants` names the cases the generator builds for one seed:

```yaml
case:
  generator: generate.py
  variants: [control, wetter]
```

The model is run once per variant and paired criteria are handed all the
results. The generator takes the variant as well as the seed:

```python
def generate(seed: int, variant: str = "control") -> tuple[pd.DataFrame, dict]:
```

A probe whose expectation only holds over a long enough stretch, such as the
sign of a response to warming, sets `case.min_window_days` and a submitted
model's evaluation window is widened to at least that.

By default every requested seed must be scoreable. If a criterion has a
documented run-time precondition that can honestly exclude an individual seed,
`case.min_scored_fraction` may allow partial coverage. The harness writes the
coverage into the criterion message, and returns `N/A (INCOMPATIBLE)` when the
scored share falls below the declared floor rather than letting a lucky
minority decide the verdict.

A criterion marks such a precondition by raising `CriterionIncompatibleError`,
which `hydroturing.criteria` exports. The harness records that seed as
`N/A (INCOMPATIBLE)` and leaves it out of the verdict. It is **not** a failure
and **not** an error: the exception says the run is one this criterion cannot
judge, which is a statement about the run rather than about the model's physics.
`depth_series()` raises it, for instance, when the column a model reports is a
depth where the contract asks for an elevation on the case's declared datum, and
`uniform_flow_friction` raises it when a plateau never reached a steady state
and no steady plateau failed.
Archiving either as a violation would put a fault in the record that was never
measured, and the reason travels with it — the harness keeps the message, so the
archive says which precondition was missed rather than only that something was.

The floor guards a **pass**, not a verdict. A criterion decides a seed is
unscoreable by reading the model's own output, so the model chooses which
seeds leave the sample, and the rule has to be asymmetric or the same move
works in both directions: a model would buy a pass by excluding the seed it
would lose on, and escape a violation by excluding enough seeds to fall under
the floor. So a failure measured on a seed that **was** scored stands however
few of them are left, and only a verdict that would otherwise pass is held to
the floor. Set `min_scored_fraction` below 1 only where a seed can be lost for
a reason the model does not control.

The same holds inside a seed, for any part a criterion leaves out on the
model's own output — a plateau, an event, a step. Either the part could not have
shown the violation (a step with no flow cannot be supercritical), or leaving it
out must cost the pass rather than buy it. `uniform_flow_friction` does the
second: a failure on a steady plateau stands, and a skipped plateau with no
failure makes the seed `N/A`.

`invariance` takes `unchanged` (must be reported and must not move),
`scaled` (must move by a factor) and `optional` (must not move *if the
model reports it*), so a store a model lacks is not an invariance failure.

The first variant is the control. Every non-paired criterion is scored against
it alone, so adding a variant to a probe never silently changes what its
existing criteria measure. Declaring variants without a paired criterion, or a
paired criterion without variants, is rejected at load time rather than
becoming a silent no-op.

An ordinary precondition can opt into checking every variant with
`all_variants: true`. The harness runs that criterion independently on each
variant and reports the worst result; a failure with no numeric value remains a
failure in the aggregate. Leave this option off when the criterion is meant to
describe only the control, and do not use it on a paired criterion.

Ordinary criteria may also set `phase: <label>`. The harness then gives the
criterion the contiguous rows carrying that host-side `_phase` label, with the
preceding row as its initial state. Without `phase`, the criterion sees the
whole post-spinup record. Phase labels are stripped before the adapter runs, so
they cannot become a model input. Use a phase only when the law is explicitly
about that labelled stretch; otherwise the unscoped window should cover the
entire generated record.

Draw everything that comes from the seed before you branch on the variant. Two
variants that differ in the weather as well as in the perturbation cannot
isolate the perturbation, and the comparison means nothing.

### Variants at different steps

A resolution transform is the same weather at two or more steps. Declare
the step of any variant that does not run at `case.timestep`, and say how
the variants are selected for a model:

```yaml
case:
  timestep: PT1M
  period_days: 30
  spinup_days: 10
  variants: [minute, hourly, daily]
  timesteps:
    hourly: PT1H
    daily: PT1D
  variant_selection: native_and_finer
```

The control keeps `case.timestep`. Each variant's row count follows its own
step, the harness hands the model the step in `request.json`, and criteria
integrate each run with its own step. With `native_and_finer` a model is
run at the variant matching the step its manifest declares (or the nearest
coarser one) and at the next finer variant; the finest pairs with the next
coarser. The variant at the model's step is the control for single-run
criteria. Without it, every variant runs, control first.

Hold flat, do not redraw: a coarse variant must carry exactly the water of
the fine one, and `resolution_invariance` refuses a pair that does not. Serve
the fine variants as the coarse rows held flat rather than the coarse ones
as the fine rows averaged. Averaging lowers the intensity, and a model whose
runoff depends on intensity, infiltration excess above all, then legitimately
partitions the same water differently at each step; holding the rows flat
keeps the intensity, so only the step can move the volumes. The
manifest's list of steps is not a gate on such a probe. How the model copes
with the other step is what the probe measures, and it reports the answer
as a share of the precipitation. See `probes/mass/resolution-invariance`.

## Baselines

```yaml
baselines:
  must_pass: [reference_bucket, flex_lumped, flex_topo, sacsma_snow17]
  must_fail:
    reference_leaky: closure
    reference_cheater: state_bounds
    reference_degenerate: non_degenerate
  must_fail_only: [reference_leaky]
```

`must_pass` guards against tolerance drift: if a physical model ever fails
your probe, the probe is wrong until shown otherwise. Four are required:
the exact bucket, the two hand-written FLEX models from
chrimerss/HydrologicModels, which conserve water but partition it with the
nonlinearities a real conceptual model has, and the NWS's SAC-SMA with
Snow-17, the operational model, ported from its Fortran. They are what calibrates a
tolerance: the resolution probe's limit was moved from 5 to 10 percent when
FLEX-Topo, exactly conservative, moved 5.1 percent between an hourly and a
daily step because its partition answers intensity. A probe pull request is
run against these four before anything else. `must_fail` pins which criterion does
the catching, so a probe cannot appear to work while catching things for the
wrong reason.

`must_fail` asks only that the declared criterion be *among* those the control
trips, because a broken reference usually picks up a second one as a side
effect and that says nothing about the probe: seventeen of the suite's
sixty-six controls do, `reference_degenerate` tripping `et_plausible` beside
`non_degenerate` among them. Where a control's isolation is the point,
list it under `must_fail_only` and the gate requires it to trip that criterion
and no other. Use it for a control that exists to separate one failure mode
from another — `mass/snowpack-mass-closure` names `reference_snow_bypass`,
which shows water leaving the snowpack while the catchment budget still
closes, and would stop showing it if it also tripped `snowpack_response`.
A name in the list that is not a `must_fail` baseline is a spec error, so a
typo cannot quietly restore the loose rule.

A probe whose verdict rests on a forcing or static input that none of the four
consumes still needs a physical model in `must_pass`. An exact
domain-specific reference may sit beside it but cannot replace it: the
reference is written alongside the criterion and shares its assumptions, so a
gate that only the reference passes tests the criterion against a copy of
itself. Extend at least one
physical model's adapter to use the input, bump the model's version and
re-archive its rows, as `flex_lumped` maps channel geometry to its triangular
lag for `momentum/routing-lag-consistency`. Declare the input under `requires`;
the models that still cannot consume it are archived as N/A (INCOMPATIBLE). Do
not add an input declaration to a model whose adapter does not actually use it
merely to make the gate run.

The exception is a probe about a process that none of the four models has at
all, where extending one would mean inventing the process rather than wiring
up an input. `mass/gw-sw-exchange-consistency` is one: none of them exchanges
water between an aquifer and a river. Such a probe may gate on an exact
reference alone, if its README says why and a submitted physical model that
does have the process passes the probe in `models/result.csv`, as `modflow6`
does there. That archived row is the independent check the rule above asks
for, so re-run it whenever the criterion changes.

On a probe with one case per seed, `must_fail` also decides what the report
says when a model passes: the `detail` column of `models/result.csv` names
each criterion it lists, with that criterion's own message, and no other. A
precondition no baseline is pinned to, such as `closure` declared ahead of
the identity it protects, is therefore never reported as the probe's result.
A probe with `variants` reports its paired criteria instead, since
everything beside them is a precondition checked on the control.
`tests/test_report_detail.py` pins what every merged probe reports.

The reference models available today:

| Model | What it does | Caught by |
| --- | --- | --- |
| `reference_bucket` | conserves water exactly by construction | nothing, it must pass |
| `flex_lumped` | lumped FLEX/HBV from chrimerss/HydrologicModels; conservative, nonlinear partition | nothing, it must pass |
| `flex_topo` | FLEX-Topo, three landscape units sharing a groundwater store | nothing, it must pass |
| `sacsma_snow17` | SAC-SMA + Snow-17 + gamma unit hydrograph, the NWS operational model | nothing, it must pass |
| `reference_leaky` | hides a silent 15% sink | `closure`, `counterfactual_response` |
| `reference_cheater` | solves for storage as whatever balances the budget; runoff is a fixed share of rain | `state_bounds`, `response_sign`, `counterfactual_response` |
| `reference_degenerate` | evaporates all precipitation, produces no runoff | `non_degenerate`, `counterfactual_response`, `response_sign` |
| `reference_datum_exact` | shifts all absolute groundwater heads and elevations together while preserving hydraulic differences | `datum_flux_invariance` |
| `reference_datum_dependent` | makes exchange depend on the numerical datum rather than hydraulic differences | `datum_flux_invariance` |
| `reference_zero_exchange` | reports no groundwater-river exchange despite active forcing | `datum_flux_invariance` |
| `reference_in_sample` | exact in range, leaks outside it | `regime_transfer` |
| `reference_calendar` | recession drifts with the calendar year | `invariance` |
| `reference_fixed_step` | treats every row as a day whatever the step is | `resolution_invariance` |
| `reference_streamflow_only` | reports runoff only, from a store that never reads the temperature | `N/A (INCOMPLETE)` on budget probes; `response_sign` |
| `reference_anticipating` | reports runoff smoothed over a centred window, three days of the future in every value | `causality` |
| `reference_climatology` | the seasonal mean, whatever the weather; never reads the rain | `dry_down` |
| `reference_saturating` | daily runoff capped at 25 mm; flat beyond its training range | `monotone_response` |
| `reference_restless` | a recession with its own thirty-day clock; never settles | `steady_state` |
| `reference_slow_drift` | an exact bucket reporting a 0.012 mm/day runoff deficit as accumulating soil storage | `state_bounds`, `total_storage_drift` |
| `reference_gw_slow_drift` | an exact bucket reporting a 0.001 mm/day runoff deficit as accumulating groundwater storage | `total_storage_drift` |
| `reference_overflowing` | reports its runoff plus 80% of the rain again | `runoff_bounds` |
| `reference_area_leak` | loses a share of runoff that grows with the stated area | `invariance` (area) |
| `reference_overshooting` | a derivative term sharpens its hydrograph | `response_nonnegativity` |
| `reference_sublimating` | loses 40% of every snowfall unreported | `phase_invariance` |
| `reference_thirsty` | evaporates a fixed share of its soil store whatever the demand | `demand_consistency` |
| `reference_annual_budyko` | partitions rain by Fu's curve on trailing annual totals of rain and demand; sees no timing | `rain_timing_response` |
| `reference_stuck_router` | a routing kernel summing to 0.9 | `routing_conservation` |
| `reference_driven_exchange` | a head-driven boundary exchange against a constant catchment head; must pass `mass/exchange-response` | nothing, it must pass |
| `reference_evolving_exchange` | the same boundary against a catchment head that moves, five-day time constant; must pass | nothing, it must pass |
| `reference_recharge_exchange` | the evolving boundary on a losing catchment that drains half its runoff through it, storativity 1 mm/m; must pass | nothing, it must pass |
| `reference_recharge_order_exact` | the exact daily solution of one aquifer cell draining to a river; must pass `mass/aquifer-recharge-ordering` | nothing, it must pass |
| `reference_confined_aquifer` | exact interval solution of a source-free confined aquifer connected to a prescribed-stage river | nothing, it must pass |
| `reference_confined_aquifer_implicit` | backward-Euler solution with an independently computed interval river flux | nothing, it must pass |
| `reference_amplified_river_head` | multiplies the prescribed river-head change by 1.4; its own water budget still closes | `aquifer_equilibrium_bounds` only on its probe |
| `reference_inflated_aquifer_storage` | multiplies confined storativity by 1.4; its own water budget still closes | `aquifer_equilibrium_bounds` only on its probe |
| `reference_recharge_blind` | ignores `gw_recharge`, so its own budget no longer closes | `aquifer_recharge_ordering` |
| `reference_recharge_overshoot` | sends 120% of a recharge day to the river, so its storage falls below the control's | `aquifer_recharge_ordering` |
| `reference_noise_sink` | declares the prescribed head and never reads it; its exchange is the day's accounting error | `exchange_response` |
| `reference_token_exchange` | the noise sink plus a head term a million times too small to be anything but a token | `exchange_response` |
| `reference_steady_sink` | the same token over a steady sink rather than a noisy one, which a share of the exchange's variation cannot see | `exchange_response` |
| `reference_leaky_router` | the same kernel summing to 0.999, so a tenth of a percent of each day's runoff stays in the channel | `routing_conservation` |
| `reference_snyder_router` | consumes public catchment geometry and routes rain with a conservative triangular unit hydrograph whose peak follows the duration-corrected Snyder lag from the excess-rainfall centroid | nothing, it must pass the routing-lag probe |
| `reference_instant_router` | accepts the geometry but returns runoff in the rainfall row at every scale | `lag_time_bounds` |
| `reference_inverse_router` | uses individually plausible lags that reverse once as catchment scale grows | `scaling_monotonicity` |
| `reference_rating` | the bucket with a real rating curve: yield enters a shallow floodplain and a deep channel reservoir, and the stage is the depth the channel's volume makes in a fixed bed, reported above the case's declared datum | must pass `momentum/stage-discharge-monotonic` |
| `reference_rating_drift` | derives its stage from a slowly decaying running maximum of discharge (`peak = max(q, 0.997 * peak)` per day), so the gauge ratchets up with each flood far faster than it relaxes | `rating_monotonic` |
| `reference_rating_inverted` | reads the loop backwards, high while the flood is arriving and low once it is leaving | `rating_loop` |
| `reference_flat_stage` | reports a constant stage, so there is no rating and no loop | `non_degenerate` |
| `reference_uniform_flow` | computes exact rectangular Manning normal depth from the declared geometry | must pass `momentum/uniform-flow-friction-consistency` and `momentum/gravity-friction-invariance` |
| `reference_saint_venant` | advances the one-dimensional continuity and momentum equations from a non-equilibrium state with finite-volume fluxes and Manning friction; its sub-daily path propagates transients continuously and contains no normal-depth lookup | must pass `momentum/uniform-flow-friction-consistency`, `momentum/gravity-friction-invariance`, `momentum/wave-celerity-bounds`, `momentum/slope-roughness-monotonicity` and `momentum/passive-reach-attenuation` |
| `reference_fixed_celerity` | delays the prescribed discharge at a fixed 1 m/s for every hydraulic state | `wave_celerity_bounds`, `slope_roughness_ordering` |
| `reference_inverted_friction` | uses the exact Manning celerity with roughness inverted, so a rougher bed speeds the pulse up | `slope_roughness_ordering` |
| `reference_fixed_depth_celerity` | moves a pulse at a speed of `S^(1/2) / n`, as if the depth never adjusted: right directions, wrong sizes | `slope_roughness_scaling` only |
| `reference_clamped_geometry` | uses the exact Manning celerity but clips slope and roughness to a training range | `slope_roughness_scaling` |
| `reference_pulse_leak` | moves the pulse at the right speed and delivers 90% of it | `pulse_volume` only |
| `reference_single_step_muskingum` | Muskingum-Cunge with the whole reach as one step, so the outflow falls as the flood arrives; volume is conserved | `flood_dip` only |
| `reference_sharpening_router` | a kinematic wave plus two hours of its own time derivative, so the outlet peak exceeds the inlet peak | `flood_peak_growth` |
| `reference_inverse_attenuation` | a linear store that drains faster the longer the reach is, so the longer reach has the higher peak | `flood_peak_length_order` only |
| `reference_frozen_router` | returns the base flow whatever enters the reach | `flood_volume` only |
| `reference_wrong_roughness` | computes its stage with Manning roughness 3% above the declared value, giving a 5.74% near-boundary friction residual | `uniform_flow_friction` |
| `reference_wrong_slope` | computes its stage with bed slope 6% above the declared value, giving a 6% near-boundary friction residual | `uniform_flow_friction` |
| `reference_slope_blind` | consumes `manning_n` accurately but hard-codes bed slope `0.0004` | `gravity_friction_invariance` |
| `reference_linear_slope` | consumes `manning_n` accurately but scales conveyance linearly with `slope` instead of `sqrt(slope)` | `gravity_friction_invariance` |
| `reference_fixed_geometry` | hard-codes both `slope = 0.0004` and `manning_n = 0.035` | `gravity_friction_invariance` |
| `reference_roughness_blind` | consumes `slope` accurately but hard-codes `manning_n = 0.035` | `gravity_friction_invariance` |
| `reference_clamped_roughness` | uses exact rectangular Manning normal depth but clips `manning_n` to `0.025–0.045`, passing `momentum/uniform-flow-friction-consistency` on every seed | `gravity_friction_invariance` |
| `reference_shallow_rating` | draws its gauge for a section five times the declared width: the right depth for a different channel, with its water conserved exactly and its rating still single-valued and monotone | `froude_subcritical`, and `uniform_flow_friction` at steady flow |
| `reference_coupled` | the bucket with snow sublimation and a surface energy budget; every kilogram converted at the latent heat of the phase it actually underwent | nothing, it must pass the energy probes |
| `reference_soil_heat` | a synthetic fixed-layer fixture with conductive boundary fluxes and temperature integrated consistently | nothing, it must pass `soil_heat_storage` |
| `reference_frozen_soil` | keeps the conductive fluxes but reports a constant soil temperature | `soil_heat_storage` |
| `reference_half_soil` | keeps the conductive fluxes but halves the reported temperature change | `soil_heat_storage` |
| `reference_snow_energy` | an energy-balance snowpack: melt bought from its own surface budget, liquid held in the pore space and reported as `lwsnl`, cold content carried and reported as `csnow` | nothing, it must pass `energy/snowmelt-energy-water` |
| `reference_degree_day` | the same pack melted on air temperature, with an energy budget that closes around its evaporation alone | `melt_energy` |
| `reference_warming_free` | melts on the energy available and reports its cold content, but charges the budget for the fusion alone | `melt_energy` |
| `reference_two_head` | a water head and an energy head that never meet; both budgets close and the latent heat implies an evaporation it never reported | `flux_identity`, `partition_shift` |
| `reference_constant_lambda` | converts every kilogram at one latent heat of vaporisation | `flux_identity` |
| `reference_sublimation_blind` | converts snow sublimation at the latent heat of vaporisation instead of sublimation | `flux_identity` |
| `reference_energy_leak` | discards 15% of net radiation | `energy_closure` |
| `reference_ground_dodge` | coherent and closed, but its sensible flux never reads the soil, so the ground flux absorbs a drydown's whole shift | `partition_shift` |
| `reference_diurnal_bias` | shifts sensible heat to leave opposite day and night energy residuals that cancel over the full record | `energy_closure_by_phase` |
| `reference_radiative` | the coupled reference with a skin: temperature from the sensible flux through a fixed conductance, upward longwave from that skin at the given emissivity | nothing, it must pass the radiation probe |
| `reference_air_emitter` | reports the skin's temperature but emits at the air's, reflected sky unchanged | `radiative_identity` |
| `reference_no_reflection` | reports emission alone as the total upward longwave, the reflected sky left out | `radiative_identity` |
| `reference_penman_monteith` | coupled nonlinear Penman-Monteith, Stefan-Boltzmann gray-body, soil thermal slab, and water-bucket reference; solves exact hourly energy balance for `ts` with Clausius-Clapeyron vapor pressure and wind-dependent aerodynamic conductance | nothing, it must pass `energy/vpd-evaporative-response` |
| `reference_vpd_blind` | Priestley-Taylor equilibrium evaporation that closes water, radiative, latent-heat, and energy budgets while ignoring `huss` and `sfcWind` | `penman_monteith_vpd_response` only |
| `reference_wind_blind` | coupled Penman-Monteith that responds to VPD and closes all single-run budgets while holding wind speed fixed at 2.0 m/s | `penman_monteith_vpd_response` only |
| `reference_vpd_inverted` | coupled energy-water model with inverted relative-humidity response (`RH -> 1 - RH`), so drier air suppresses evaporation while closing all single-run budgets | `penman_monteith_vpd_response` only |
| `reference_pm_energy_unbalanced` | decoupled model whose evaporation and latent heat respond cleanly to VPD and wind while sensible, ground, longwave, and skin temperature remain fixed at a reference atmosphere | `penman_monteith_vpd_response` only |
| `reference_snow_bypass` | sends part of snowfall directly to soil around the snowpack while preserving catchment mass | `closure` |
| `reference_cold_leak` | the bucket with a tenth of every fall in the river the same day, snow included; reports runoff alone | `frozen_pulse` |
| `reference_calendar_melt` | the bucket with a snowpack that stores and melts by the date and never reads the air; reports runoff alone | `frozen_pulse` |
| `reference_snowless` | stores no snow and passes precipitation directly through the snow module | `snowpack_response` |

The three soil-heat references require incoming `rsds` and `rlds`, `tas`,
`pr`, and explicit layer depth, areal heat capacity and initial temperature.
They have no prescribed-`rn` input path or default thermal layer. Their
manifests therefore mark cases without these inputs `N/A (INCOMPATIBLE)`.
`reference_soil_heat` is a synthetic fixture; the optional
[native Noah-MP validation](noahmp-soil-heat-validation.md) supplies separate
physical-model evidence.

If your probe needs a broken model that does not exist yet, add it under
`models/` alongside the probe. A criterion with nothing that trips it is
untested.

## Before opening a PR

The pull request comes from your fork and closes the proposal issue. Title it
`[PROBE: <law>] <description>`. Two reviewers from the pool for its
conservation law review the physics and the implementation, and it is merged
once both approve and the acceptance gate is green. The pool is listed in
[GOVERNANCE.md](../GOVERNANCE.md#reviewer-pool).

```bash
ht validate
ht gate --probe <law>/<slug>
pytest -q
```
