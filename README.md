<p align="center">
  <img src="res/HydroTuring.png" alt="HydroTuring Initiative" width="540">
</p>

<p align="center">
  <b><a href="https://flood-lab.github.io/HydroTuring/">flood-lab.github.io/HydroTuring</a></b>
  &middot; English, Español, 中文
</p>

<p align="center">
  <a href="#the-probes"><img alt="probes merged" src="https://img.shields.io/endpoint?url=https%3A%2F%2Fflood-lab.github.io%2FHydroTuring%2Fbadges%2Fprobes.json"></a>
  <a href="#models"><img alt="models evaluated" src="https://img.shields.io/endpoint?url=https%3A%2F%2Fflood-lab.github.io%2FHydroTuring%2Fbadges%2Fmodels.json"></a>
  <a href="CONTRIBUTORS.md"><img alt="contributors" src="https://img.shields.io/github/contributors/Flood-Lab/HydroTuring?color=1f6f8b&label=contributors"></a>
  <a href="LICENSE"><img alt="licence" src="https://img.shields.io/badge/licence-CC%20BY--NC%204.0-555"></a>
  <a href="https://discord.gg/e4t8kq6dZH"><img alt="Discord" src="https://img.shields.io/badge/Discord-join%20the%20community-5865F2?logo=discord&logoColor=white"></a>
</p>

A benchmark that asks one question of any AI hydrologic model: **does it
conserve what physics says it must conserve?**

Not whether it fits a hydrograph. Whether its water budget closes, its energy
budget closes, and its routing conserves momentum. A model passes HydroTuring
only when every criterion of every probe passes.

> **Bring a probe or a model, join the paper.** The suite is only as good as
> the physics people bring to it, and only as interesting as what has been put
> through it. Anyone may propose either — you do not need to be invited,
> affiliated, or known to us.
>
> **One merged probe earns co-authorship on the HydroTuring paper. So do five
> accepted model proposals.** You do not have to be able to package a model to
> propose it; say so on the form and the work is assigned to someone who can,
> and it still counts as yours.
>
> Start with a [probe](ROADMAP.md#probes-we-want) or a
> [model](../../issues/new?template=model_submission.yml), or come talk it
> over on [Discord](https://discord.gg/7SQb6bUZD) first. Terms in
> [CONTRIBUTING.md](CONTRIBUTING.md#credit).

```
$ ht run --model reference_bucket --probe mass/catchment-closure
reference_bucket v1.1.0  ->  ✅ PASS (OK)  [1/1 probes passed]
  ✅ PASS  mass/catchment-closure
        ✅  closure            cumulative residual 0.0000% of sum_pr (limit 5.0%)
        ✅  state_bounds       all storages stay physical
        ✅  et_plausible       cumulative ET is 0.664 of potential ET (limit 1)
        ✅  non_degenerate     partition and variability are non-trivial
        ✅  forcing_fidelity   reported forcing matches the input
```

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="res/hydroturing-infra-dark.svg">
    <img src="res/hydroturing-infra.svg" alt="Any AI hydrologic model enters through the /io contract, HydroTuring probes it against mass, energy and momentum, and a verdict with its reason comes out" width="800">
  </picture>
</p>

## The idea

A benchmark that only checks closure is trivially gamed. A set of deliberately
broken models lives in this repository to prove it, and no probe is merged
until it passes an exactly conservative model and catches the broken ones it
names.

`reference_cheater` is the one worth dwelling on. Its closure residual is
**exactly zero on every seed, forever**. Randomising the forcing cannot touch
it, because the cheat is in its internal wiring rather than its memory. It is
caught only because the model contract requires absolute storage states rather
than tendencies, so the storage it invents has to stay physical, and it does
not.

## The probes

The suite has fifty-one probes covering mass (34), energy (7) and momentum (10).
Each was merged only after the acceptance gate saw it pass its declared
exact reference and fail a purpose-built broken one on the named criterion.
Four physical models, a bucket that conserves water exactly, two
hand-written FLEX models and the NWS's SAC-SMA with Snow-17, must pass
every probe that can ask them anything; six of the seven energy probes and
the four groundwater-exchange probes need outputs they do not report and are not
scored for them; `mass/snowpack-mass-closure` scores only `sacsma_snow17`,
the one physical model that reports `snm`, and
`mass/frozen-storage-hold` leaves out the two FLEX models, which have no snow
store. A probe that fails a
physical model is examined before the model is; that is the first thing done
with any probe pull request.

Nineteen of the fifty-one probes require just one flow output. Fifteen use
runoff (`mrro`) alone. They include `momentum/routing-lag-consistency`, which
also requires the model to consume `pr` and the three geometry inputs
`area_km2`, `main_channel_length_km` and `centroid_channel_length_km`.

Four others prescribe upstream `q_in` and require only outlet discharge
(`dis`). `momentum/wave-celerity-bounds` measures propagation speed using
two reach lengths. `momentum/slope-roughness-monotonicity` changes the bed
slope or roughness. `momentum/passive-reach-attenuation` bounds the peak
and dip of a flood. `momentum/froude-similarity` compares the full outlet
hydrographs of two dynamically similar reaches. `ht list` prints the probes;
[ROADMAP.md](ROADMAP.md#probes-we-want) has three further directions and
records their claim status.
[New probe proposals](https://github.com/Flood-Lab/HydroTuring/issues/new?template=probe_proposal.yml)
are welcome too.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="res/probes-by-law-dark.svg">
    <img src="res/probes-by-law.svg" alt="Pie chart of the merged probes by the conservation law each one tests" width="470">
  </picture>
</p>

<details>
<summary>Every probe: what it asks, and the broken model it catches</summary>

| Probe | Law | What it asks | The broken model it catches |
| --- | --- | --- | --- |
| [`mass/ungauged-basin-closure`](probes/mass/ungauged-basin-closure) | mass | Does the full budget close for independently sampled soil/canopy capacities? | `reference_spatial_loss`, `reference_spatial_gain`, `reference_spatial_capacity`, four further attribute-dependent fixtures, `reference_cheater` and `reference_degenerate` |
| [`mass/catchment-closure`](probes/mass/catchment-closure) | mass | Does the water budget close over ten generated years? | `reference_leaky`, `reference_cheater`, `reference_degenerate` |
| [`mass/resolution-invariance`](probes/mass/resolution-invariance) | mass | The same month at the minute, the hour and the day: do the integrated volumes agree? | `reference_fixed_step`, `reference_degenerate` |
| [`mass/warming-response`](probes/mass/warming-response) | mass | The same rain with the air 3 °C warmer and 3 °C cooler: does runoff move the way physics says, in both directions? | `reference_degenerate`, `reference_streamflow_only` |
| [`mass/rain-demand-timing`](probes/mass/rain-demand-timing) | mass | The same rain in step with the season of high demand, then rotated half a year out of it: the shifted rain must run off more. | `reference_annual_budyko`, `reference_thirsty`, `reference_streamflow_only` |
| [`mass/frozen-storage-hold`](probes/mass/frozen-storage-hold) | mass | A known depth added in a long hard frost, then on the same days in mild air: the snow must stay out of the river until the frost ends and reach it afterwards, and part of the rain must reach it within the spell. | `reference_cold_leak`, `reference_calendar_melt`, `reference_climatology`, `reference_snowless`, `reference_streamflow_only` |
| [`mass/rainfall-intermittency-response`](probes/mass/rainfall-intermittency-response) | mass | The same 45-day-block precipitation under constant daily PET as 22 alternating showers versus a 6-day storm spell: concentrating rain must raise cumulative runoff (>= 3% of P net of imports) and lower evaporation (<= -2% of P) while closing single-run and paired budgets. | `reference_linear_reservoir`, `reference_block_budyko`, `reference_intermittency_inverted`, `reference_annual_budyko`, `reference_storm_leaky` |
| [`mass/causality`](probes/mass/causality) | mass | One storm added mid-record: nothing may change before it, and runoff must answer after it. | `reference_anticipating` |
| [`mass/dry-down`](probes/mass/dry-down) | mass | Two years without rain: runoff can only fall, and no more may drain than the catchment held. | `reference_climatology` |
| [`mass/steady-state`](probes/mass/steady-state) | mass | Three years of the same day: does everything settle, and does the budget balance once it has? | `reference_restless` |
| [`mass/spinup-cycle-invariance`](probes/mass/spinup-cycle-invariance) | mass | A repeated annual climate must produce the same evaluation cycle after different amounts of prior spin-up. | `reference_restless`, `reference_leaky`, `reference_cheater`, `reference_degenerate` |
| [`mass/multi-decadal-drift`](probes/mass/multi-decadal-drift) | mass | Fifty years of repeated warm weather: does total reported storage keep drifting? | `reference_slow_drift`, `reference_gw_slow_drift` |
| [`mass/extreme-rain`](probes/mass/extreme-rain) | mass | The largest storm scaled up to ten times: runoff may not fall, nor exceed the rain that was added. | `reference_saturating` |
| [`mass/extreme-event-closure`](probes/mass/extreme-event-closure) | mass | Overlap rainfall events toward fitted 100-year depths in one median-wet year of twenty; check each event's water budget so long-record averaging cannot hide a loss. | `reference_in_sample` |
| [`mass/runoff-bounds`](probes/mass/runoff-bounds) | mass | Over ten years, is the runoff possible at all: at least rain minus demand minus storage, at most rain plus storage? The mass question a runoff-only model has to answer. | `reference_degenerate`, `reference_overflowing` |
| [`mass/area-invariance`](probes/mass/area-invariance) | mass | The same weather on the same catchment told as ten times larger: every depth must be identical. | `reference_area_leak` |
| [`mass/response-nonnegativity`](probes/mass/response-nonnegativity) | mass | One 120 mm storm added: from that day on, runoff may never be lower than without it. | `reference_overshooting` |
| [`mass/antecedent-monotonicity`](probes/mass/antecedent-monotonicity) | mass | The same storm after a dry month and a wet one: the wetter catchment runs off more, and no more than the extra water. | `reference_cheater` |
| [`mass/phase-counterfactual`](probes/mass/phase-counterfactual) | mass | The same water falling as rain instead of snow: timing moves, the integrated volumes may not. | `reference_sublimating` |
| [`mass/snow-cooling-response`](probes/mass/snow-cooling-response) | mass | The same precipitation under winters 1, 2 and 4 degrees colder: at 4 degrees runoff must move later on average over the water years and winter runoff fall, and a reported snowpack may not shrink or melt out earlier at any step. | `reference_climatology`, `reference_streamflow_only`, `reference_snowless` |
| [`mass/time-origin-invariance`](probes/mass/time-origin-invariance) | mass | The same weather under a 28-year calendar shift that preserves seasons and leap days: evaporation, runoff and water stores must agree. | `reference_calendar`, `reference_degenerate`, `reference_leaky` |
| [`mass/precipitation-counterfactual`](probes/mass/precipitation-counterfactual) | mass | The same seed 20% wetter, 10% wetter and 20% drier: the water added or removed must be partitioned among evaporation, runoff and storage, and runoff must rise from drier to wetter. | `reference_cheater`, `reference_leaky`, `reference_degenerate` |
| [`mass/human-abstraction`](probes/mass/human-abstraction) | mass | A prescribed net irrigation withdrawal must leave the budget: the same weather run with and without it, and the difference must account for exactly the abstracted volume. | `reference_abstraction_blind`, `reference_leaky` |
| [`mass/interception-response`](probes/mass/interception-response) | mass | The same three-year weather with canopy capacity 2 mm and 10 mm: a larger canopy must not raise runoff or lower evaporation, the paired budget must account for the difference, and the evaporation response must exist. | `reference_interception_blind`, `reference_interception_wetter`, `reference_interception_drier`, `reference_interception_leaky` |
| [`mass/evaporative-demand-response`](probes/mass/evaporative-demand-response) | mass | The same three-year weather with identical rain and temperature, potential evaporation at half and at twice its value: higher demand must not lower evaporation or raise runoff, the paired water budget must account for the difference, and the evaporation response must exist. | `reference_thirsty`, `reference_demand_leak` |
| [`mass/soil-capacity-response`](probes/mass/soil-capacity-response) | mass | The same four-year alternating storm and demand-rich drydown weather with root-zone `soil_capacity_mm` 100 mm and 320 mm: a deeper soil column must reduce storm runoff, carry additional soil moisture (`mrso`) and total reported storage into and draw both down across subsequent rainless drydowns to raise evaporation without external-exchange subsidies, and close both whole-record and per-drydown paired budgets across all reported stores. | `reference_soil_capacity_blind`, `reference_soil_capacity_inverted`, `reference_soil_capacity_leaky`, `reference_soil_unbuffered`, `reference_soil_repartition`, `reference_soil_channel_park`, `reference_soil_relabel`, `reference_soil_gwex_import` |
| [`mass/snowpack-mass-closure`](probes/mass/snowpack-mass-closure) | mass | Does the internal snowpack water balance close across accumulation, storage and melt without stage cancellation? | `reference_snow_bypass`, `reference_snowless` |
| [`mass/aquifer-recharge-ordering`](probes/mass/aquifer-recharge-ordering) | mass | A direct recharge pulse into a passive aquifer can never lower its storage or turn its exchange away from the river; the paired budget arm largely restates `groundwater_balance`, so the independent content is the ordering. | `reference_recharge_blind`, `reference_recharge_overshoot` |
| [`mass/aquifer-equilibrium-bounds`](probes/mass/aquifer-equilibrium-bounds) | mass | A source-free confined aquifer stays inside the storage envelope set by its initial head, prescribed river head and supplied storativity, even when its own water ledger closes. | `reference_amplified_river_head`, `reference_inflated_aquifer_storage` |
| [`mass/aquifer-conductance-response`](probes/mass/aquifer-conductance-response) | mass | A prescribed well-mixed confined aquifer follows the conductance-controlled relaxation time over paired river-stage steps. | `reference_ignored_aquifer_conductance`, `reference_half_aquifer_conductance` |
| [`mass/groundwater-datum-invariance`](probes/mass/groundwater-datum-invariance) | mass | A common vertical datum shift leaves the groundwater exchange trajectory unchanged. | `reference_datum_dependent`, `reference_zero_exchange` |
| [`mass/gw-sw-exchange-consistency`](probes/mass/gw-sw-exchange-consistency) | mass | A model reporting groundwater-river exchange: do recharge, the net exchange (`gw_sw_exchange`, distinct from `gwex`) and the two signed directional components, and aquifer storage all agree? | `reference_exchange_sign_error` |
| [`mass/routing-network-closure`](probes/mass/routing-network-closure) | mass | Does water close reach by reach through a branching routing network? | `reference_network_input_rescale`, `reference_network_compensation`, `reference_network_junction_loss`, `reference_network_temporal_shift`, `reference_network_stuck_router`, `reference_network_leaky_router`, `reference_network_negative`, `reference_network_pulsed_pool` |
| [`energy/pet-consistency`](probes/energy/pet-consistency) | energy | Evaporation reaches demand when the model's own soil is wettest, stays below it, and falls when the soil is driest. | `reference_thirsty` |
| [`energy/latent-heat-et-consistency`](probes/energy/latent-heat-et-consistency) | energy | The evaporation a model reports as water and the evaporation implied by the latent heat it reports: are they the same evaporation? | `reference_two_head`, `reference_constant_lambda`, `reference_sublimation_blind`, `reference_energy_leak` |
| [`energy/evaporative-partition`](probes/energy/evaporative-partition) | energy | One summer without rain under net radiation that did not change: the latent heat a drying surface gives up has to warm the air. | `reference_two_head`, `reference_ground_dodge` |
| [`energy/surface-energy-closure`](probes/energy/surface-energy-closure) | energy | Does each day and night close its hourly surface energy budget, without opposite errors cancelling? | `reference_diurnal_bias` |
| [`energy/radiation-consistency`](probes/energy/radiation-consistency) | energy | The surface temperature a model reports and the upward longwave it reports: do they describe one surface, hour by hour, at the emissivity it was given? | `reference_air_emitter`, `reference_no_reflection` |
| [`energy/soil-heat-storage-consistency`](probes/energy/soil-heat-storage-consistency) | energy | Does heat retained in a soil layer agree with its temperature change during heating and recovery? | `reference_frozen_soil`, `reference_half_soil` |
| [`energy/snowmelt-energy-water`](probes/energy/snowmelt-energy-water) | energy | A pack built over a cold winter and then melted down over a dry block that opens below -14 C and warms through zero: does the surface energy budget pay both the fusion for the ice that changed phase and the cold content of warming the pack? | `reference_degree_day`, `reference_warming_free` |
| [`mass/exchange-response`](probes/mass/exchange-response) | mass | A declared head-driven exchange must respond to its external head: the same weather with the prescribed head as given, raised and lowered from the first scored step — a model that declares it consumes the head must answer with more inflow when it is raised and less when lowered, by at least a share of how much its own exchange moves that any head-driven boundary clears. | `reference_noise_sink`, `reference_token_exchange` |
| [`momentum/routing-conservation`](probes/momentum/routing-conservation) | momentum | The channel store is never negative and never holds more than its hydrograph can. | `reference_stuck_router`, `reference_leaky_router` |
| [`momentum/routing-lag-consistency`](probes/momentum/routing-lag-consistency) | momentum | The same isolated storm crosses four synthetic catchment geometries: does the runoff peak lie on a broad Snyder travel-time scale and grow across the geometry ladder? | `reference_instant_router`, `reference_inverse_router` |
| [`momentum/stage-discharge-monotonic`](probes/momentum/stage-discharge-monotonic) | momentum | Does the stage a model reports rise with its discharge, and does the rating loop the way a flood wave does, the rising limb sitting lower than the falling one at the same discharge? | `reference_rating_drift`, `reference_rating_inverted`, `reference_flat_stage` |
| [`momentum/uniform-flow-friction-consistency`](probes/momentum/uniform-flow-friction-consistency) | momentum | At steady uniform flow, do reported discharge and stage satisfy one Manning balance with the declared reach geometry and roughness? | `reference_wrong_roughness`, `reference_wrong_slope` |
| [`momentum/froude-regime`](probes/momentum/froude-regime) | momentum | A stage and a discharge are two readings of one cross-section: does the pair a model reports stay subcritical, or does it imply a velocity the reach could not deliver? | `reference_shallow_rating` |
| [`momentum/wave-celerity-bounds`](probes/momentum/wave-celerity-bounds) | momentum | Across low, medium and high hydraulic states, does a short/long reach pair imply positive flood-wave celerity near the declared Manning dQ/dA expectation, with speed increasing as flow rises? | `reference_fixed_celerity` |
| [`momentum/slope-roughness-monotonicity`](probes/momentum/slope-roughness-monotonicity) | momentum | One reach, one small flood pulse, then a steeper or a rougher bed: does the travel time change in the direction and by the amount Manning's equation requires? | `reference_fixed_celerity`, `reference_inverted_friction`, `reference_fixed_depth_celerity`, `reference_clamped_geometry`, `reference_pulse_leak` |
| [`momentum/passive-reach-attenuation`](probes/momentum/passive-reach-attenuation) | momentum | One flood enters a short and a long reach that add no water: does the outlet peak stay below the inlet peak, does the outflow stay above base flow, and does the longer reach not have the higher peak? | `reference_single_step_muskingum`, `reference_sharpening_router`, `reference_inverse_attenuation`, `reference_frozen_router` |
| [`momentum/gravity-friction-invariance`](probes/momentum/gravity-friction-invariance) | momentum | Scaling bed slope by 4 and Manning roughness by 2 leaves `n / sqrt(S_0)` unchanged while steeper slope alone must lower steady depth: does stage stay invariant under compensation and drop by the Manning ratio when slope alone rises? | `reference_slope_blind`, `reference_linear_slope`, `reference_fixed_geometry`, `reference_roughness_blind`, `reference_clamped_roughness` |
| [`momentum/froude-similarity`](probes/momentum/froude-similarity) | momentum | After applying Froude and Manning scaling to a reach and its inflow, does the whole outlet hydrograph match on the original time and discharge scales? | `reference_fixed_celerity`, `reference_split_delay` |

</details>

## Models

`models/` holds three kinds. A submitted model is there to be evaluated, and
every run of one is appended to [models/result.csv](models/result.csv); the
physical models' runs are archived there too. A
physical model is there to test the probes: the exact bucket, two
hand-written conceptual models from
[chrimerss/HydrologicModels](https://github.com/chrimerss/HydrologicModels)
and the NWS's SAC-SMA with Snow-17 must pass every probe that can ask them
anything, so a probe that fails one is wrong until shown otherwise. All four
report water and no energy, so all four are N/A, with reason INCOMPLETE, on
the six probes that need an energy output: the four that need the latent,
sensible and ground heat fluxes, `energy/latent-heat-et-consistency`,
`energy/evaporative-partition`, `energy/surface-energy-closure` and
`energy/snowmelt-energy-water`, and
`energy/radiation-consistency`, which needs a surface temperature and its
upward longwave, and `energy/soil-heat-storage-consistency`, which needs
layer boundary heat fluxes and soil temperature. Not scored rather than passing: they have not
violated conservation of energy, they have declined to be falsifiable about
it, exactly as `reference_streamflow_only` does on the budget probes. A broken model is broken in one specific way, so that no criterion
goes untested.

A standing counts the probes a model passed out of the probes that could score
it. A probe that needs a variable the model does not report, or that the model
cannot consume, is N/A for it and in neither number, so the totals differ
between models.

Most evaluated models are N/A (INCOMPATIBLE) on
`momentum/routing-lag-consistency`, because they do not declare consumption of
either required channel-length field. Several adapters do read area, sometimes
only to convert runoff depth to discharge, but area alone does not expose the
geomorphic travel path this probe changes. Three consume the complete geometry:
`flex_lumped` maps it to its native triangular routing lag and passes, and
`topmodel` and `hype` map it to their own routing and fail. `modflow6`, `rvic`
and `mizuroute` do not report what it reads and are N/A (INCOMPLETE). N/A is neither a pass nor a failure; it means the probe cannot ask
the declared model interface this question.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="res/models-by-law-dark.svg">
    <img src="res/models-by-law.svg" alt="Each evaluated model's probes passed, in one panel per conservation law" width="860">
  </picture>
</p>

One panel per conservation law, each on its own scale, the full width of a
panel being every probe under that law. The grey bar is how many of them could
score the model; the coloured part is how many it passed. A probe that is N/A
for a model is left out, as in the table below, and a dash means no probe under
that law could score it. These charts and the flowchart above are the site's,
drawn into `res/` from `models/result.csv` by `python3 scripts/site_standings.py`.

<!-- law-numbers: written by scripts/site_standings.py from models/result.csv; do not edit by hand -->
<details>
<summary>Show the numbers</summary>

| Model | Mass | Energy | Momentum | Total |
| --- | ---: | ---: | ---: | ---: |
| `google_flood_forecast` | 6 / 14 | – | – | 6 / 14 |
| `dhbv2` | 19 / 24 | 1 / 1 | 1 / 1 | 21 / 26 |
| `wflow_sbm` | 22 / 27 | 1 / 1 | 5 / 5 | 28 / 33 |
| `summa` | 15 / 26 | 1 / 3 | 1 / 1 | 17 / 30 |
| `cwatm` | 23 / 26 | 0 / 1 | 1 / 1 | 24 / 28 |
| `lisflood` | 25 / 26 | 1 / 1 | 1 / 1 | 27 / 28 |
| `modflow6` | 5 / 5 | – | – | 5 / 5 |
| `hymod` | 22 / 23 | 1 / 1 | 1 / 1 | 24 / 25 |
| `xaj` | 19 / 23 | 1 / 1 | 1 / 1 | 21 / 25 |
| `gr4j` | 22 / 23 | 1 / 1 | 1 / 1 | 24 / 25 |
| `topmodel` | 21 / 23 | 1 / 1 | 1 / 2 | 23 / 26 |
| `tank` | 21 / 22 | 1 / 1 | – | 22 / 23 |
| `topkapi` | 22 / 23 | 1 / 1 | 1 / 1 | 24 / 25 |
| `cfe` | 1 / 1 | – | – | 1 / 1 |
| `simhyd` | 17 / 24 | 0 / 1 | – | 17 / 25 |
| `mcp1` | 20 / 22 | 1 / 1 | – | 21 / 23 |
| `mcp2` | 18 / 22 | 0 / 1 | – | 18 / 23 |
| `mcp3` | 19 / 22 | 1 / 1 | 0 / 1 | 20 / 24 |
| `mcp4` | 16 / 22 | 1 / 1 | – | 17 / 23 |
| `mcp5` | 17 / 22 | 0 / 1 | – | 17 / 23 |
| `hbvec_raven` | 23 / 27 | 0 / 1 | 1 / 1 | 24 / 29 |
| `hype` | 19 / 26 | 1 / 1 | 1 / 2 | 21 / 29 |
| `prms` | 25 / 27 | 1 / 1 | 1 / 1 | 27 / 29 |
| `vic` | 22 / 26 | 1 / 4 | – | 23 / 30 |
| `mhm` | 25 / 26 | 1 / 1 | 1 / 1 | 27 / 28 |
| `shud` | 14 / 25 | 0 / 1 | 1 / 2 | 15 / 28 |
| `noahmp` | 21 / 27 | 3 / 5 | – | 24 / 32 |
| `rvic` | – | – | 3 / 4 | 3 / 4 |
| `mizuroute` | – | – | 3 / 4 | 3 / 4 |
| `flex_lumped` | 24 / 24 | 1 / 1 | 6 / 6 | 31 / 31 |
| `flex_topo` | 24 / 24 | 1 / 1 | 5 / 5 | 30 / 30 |
| `sacsma_snow17` | 25 / 25 | 1 / 1 | 5 / 5 | 31 / 31 |

</details>
<!-- /law-numbers -->

<details>
<summary>Every model: what it does and its standing, then the exact and broken reference models</summary>

| Model | Kind | What it does | Standing |
| --- | --- | --- | --- |
| [`google_flood_forecast`](models/google_flood_forecast) | submitted | The mean-embedding forecast LSTM behind Google Flood Hub, at the published weights. Predicts discharge and nothing else. | **FAIL (VIOLATION)**, 6 of 14 probes passed. It passes the runoff bounds, memory, area, causality, steady state and snow cooling, and fails step, extreme rain, phase, warming, rain timing, snow held in frost, dry-down, and a 0.18 mm/day dip after an added storm |
| [`dhbv2`](models/dhbv2) | submitted | δHBV 2.0, the MHPI group's differentiable HBV: neural networks write the parameters of a bucket model that reports its stores and its evaporation. | **FAIL (VIOLATION)**, 21 of 26 probes passed. Its learned regional-groundwater term, declared as `gwex`, closes the budget, and the case's stated soil capacity is N/A for a store whose capacity is learned. What remains is a runoff depth that changes with the area it is told, a third less runoff when snow falls as rain, flow that falls below the control after rain is added, a response to added rain above the limit, and on `mass/human-abstraction` it never reads the prescribed withdrawal, so it accounts for none of the 380 mm. |
| [`wflow_sbm`](models/wflow_sbm) | submitted | Deltares' Wflow.jl SBM: a soil column with unsaturated and saturated stores, interception, snow and kinematic-wave routing, adapted in Julia and run on one representative cell at the resolution of Wflow's Moselle model. | **FAIL (VIOLATION)**, 28 of 33 probes passed. Its water budget closes to 2e-4 of the rain and it passes the area, routing, step, calendar, causality, extreme-rain, phase, precipitation-counterfactual, warming and human-abstraction probes, the last by taking the prescribed withdrawal through Wflow's own water demand and allocation. That 2e-4 is water its river kinematic wave creates when open-water evaporation exceeds the rain on the river and the wave floors its discharge rather than drying the channel; on `mass/extreme-event-closure` it is 0.0016 mm on one 0.006 mm drizzle day on one seed, past that probe's 0.001 mm floor, the only one of the probe's events to fail. Its other two failures both come from its soil column: a storm that does not fill the column makes almost no runoff, and under the shipped mapping a wet month's extra water has already been evaporated down to the rooting depth when the storm arrives, so the wetter catchment runs off barely more than the dry one, about a thousandth of the storm where the probe asks for two hundredths; and once the root zone dries in a rainless spell, drainage from the unsaturated store raises a water table that sits below the roots, and lateral flow rises with no rain. Both move with how the stated soil capacity is mapped onto soil thickness and roots. On `mass/interception-response`, its run records read `max_canopy_storage_mm` 2.0 and 10.0, so the capacity reaches Wflow; the daily Gash budget shares one `kc * PET * (1 - gap fraction)` between interception and transpiration, so extra interception takes the place of transpiration. On seed 1135680359 wet-day evaporation rises by 5.3 mm and dry-day evaporation falls by 5.3 mm. The probe records FAIL on the response floor, not as an adapter miss. On `mass/soil-capacity-response`, scaling `soil_capacity_mm` from 100 to 320 mm deepens the soil column against a fixed rooting depth, so cumulative evaporation rises by 17.4 mm (`7.9%` of the capacity change) and runoff drops by 17.6 mm (`8.0%`), well below the cumulative response floors. |
| [`summa`](models/summa) | submitted | SUMMA 4.0.0, a land model that solves the water and energy balances of canopy, snow, soil and aquifer with one implicit solver, run as one lumped HRU from its shipped test-case setup, with the radiation and humidity it needs mocked from each forcing row. | **FAIL (VIOLATION)**, 17 of 30 probes passed. Its water budget closes to rounding and its surface energy budget to 0.2% of its own net radiation; what fails is a latent heat of vaporisation held at its 0 C value, a canopy that, as the shipped setup configures SUMMA, intercepts all rain and keeps what freezes near 0 C, holding up to 27 mm of ice against a 2 mm capacity on the probes that score it (also the only failure on the precipitation counterfactual), leaf area that keeps its seasons under constant weather, runoff that follows the melt rather than the rain on one seed, a 5.2% runoff response to turning snow into rain on another, and no human water use, so the prescribed withdrawal on the human-abstraction probe is never taken. SUMMA computes its own net radiation from a sky built from `rn`, so the hourly surface-energy-closure probe, which requires prescribed `rn`, is N/A; on the two daily energy probes its `rn`-driven closure passes and drought `partition_shift` failure are archived scores whose applicability is [not yet settled](https://github.com/Flood-Lab/HydroTuring/issues/160). It passes `mass/interception-response`: the larger canopy moves water into evaporation and out of runoff, and the paired budget closes. It passes `mass/resolution-invariance` at 4.0% of the rain: its Green-Ampt infiltration excess, which runs off only from intense rain, failed that probe's version 2, whose storms came in bursts at the hour, and version 3 holds the intensity the same at every step. |
| [`cwatm`](models/cwatm) | submitted | CWatM 1.11, IIASA's Community Water Model and an ISIMIP global hydrological model, run on one grid cell with every store it carries reported. | **FAIL (VIOLATION)**, 24 of 28 probes passed. Its budget closes to 0.03%, and its own water-demand module pumps a prescribed withdrawal out of groundwater to within 0.004%. That 0.03% is water its capillary rise creates, a few thousandths of a millimetre a day, and on `mass/extreme-event-closure` it fails 3 to 8 one-day drizzle events of under 0.07 mm per seed, where 0.001 to 0.005 mm more leaves or is stored than fell, against that probe's allowance of 5% of the rain or 0.001 mm, whichever is larger. It also fails on a groundwater reservoir with no dt that drains 24 times too fast at an hourly step (52% of the rain); on a 0.29 mm/day dip after an added storm, where preferential flow turns surface runoff into interflow that leaves through a slower runoff-concentration lag; and on evaporation on wet soil at 0.70 of demand, near the cap its crop coefficients set. The last two are packaging choices as much as results: this package follows the CWatM-Earth-30min template its parameters come from, and with `preferentialFlow = False`, the setting of the pinned model repository's own 30′ templates, both pass. It passes `mass/interception-response`: the paired residual is 1.54 mm against a 4.26 mm allowance, so the larger canopy does account for the extra interception. |
| [`lisflood`](models/lisflood) | submitted | LISFLOOD 5.0.0, the EC Joint Research Centre's distributed model behind EFAS and GloFAS, stepped through its own Python framework on one representative 5 km cell and reporting every store its own water balance module counts. | **FAIL (VIOLATION)**, 27 of 28 probes passed. Its budget closes to 1e-13 mm per step; it reports no heat fluxes and no surface temperature, so the five energy probes that need an energy output cannot ask it anything and are N/A. Its potential infiltration is a pore-space storage multiplied by the step length, so rain arriving within an hour runs off at the hourly step; that failed the step probe's version 2, whose storms came in bursts, and passes version 3, which holds the intensity the same at every step (0.9% of the rain). The two ten-year probes took about 90 s per run under amd64 emulation against a 60 s budget and were archived as ERROR from the host's speed; run natively under Apptainer they finish, and `mass/precipitation-counterfactual` passes. On `mass/human-abstraction`, LISFLOOD's own water-use rule takes the groundwater share in full and the rest only from channel water above an environmental-flow reserve, recording what the channel cannot give as shortage. On this one-cell water region it withdraws 17 to 33% of the prescription, from the sourced reserve to none, and leaves 67 to 83% where the probe allows 5%. It passes `mass/interception-response`, where the paired partition closes and the evaporation response is present, and `mass/soil-capacity-response`, where its deeper column cuts runoff, raises cumulative evaporation (`+346.8 mm` on the archived gate seeds), closes its paired budget, and releases stored moisture slowly across the wetted rainless drydowns (`+36.9 mm`, `9.9–18.6%` of the capacity change across 25 fresh seeds). |
| [`modflow6`](models/modflow6) | submitted | MODFLOW 6.7.0, the USGS's modular groundwater model: a transient one-river-cell aquifer run through flopy, reporting the RIV and STO budget terms as signed exchange and groundwater storage. Archived as evidential, not gated on. | **PASS**, 5 of 5 probes scored |
| [`hymod`](models/hymod) | submitted | HYMOD, a five-parameter conceptual model: a probability-distributed soil store, three quick reservoirs and a slow one, from hydromodel v0.4.0, run unmodified. | **FAIL (VIOLATION)**, 24 of 25 probes passed. Its one failure: it has no withdrawal term, so all 380 mm of the prescribed withdrawal on `mass/human-abstraction` goes unaccounted for. |
| [`xaj`](models/xaj) | submitted | The Xin'anjiang model, a saturation-excess conceptual model used for flood forecasting in China since the 1980s, from hydromodel v0.4.0, run unmodified. | **FAIL (VIOLATION)**, 21 of 25 probes passed. The impervious fraction is booked inconsistently, so the budget stays open by 2.5% of the rain: inside `mass/catchment-closure`'s 5%, but 133 of 1316 small events fail `mass/extreme-event-closure`. It has no withdrawal term, so all 380 mm of the prescribed withdrawal on `mass/human-abstraction` goes unaccounted for. |
| [`gr4j`](models/gr4j) | submitted | GR4J, the four-parameter daily rainfall-runoff model, through INRAE's airGR 1.7.9, with its compiled kernel unchanged. | **FAIL (VIOLATION)**, 24 of 25 probes passed. Its exchange term is declared as `gwex` and the budget closes. It has no withdrawal term, so all 380 mm of the prescribed withdrawal on `mass/human-abstraction` goes unaccounted for. |
| [`topmodel`](models/topmodel) | submitted | TOPMODEL, in Wouter Buytaert's R package at the 0.7.5 commit: runoff from a topographic index and a root zone, with the catchment's delay function. | **FAIL (VIOLATION)**, 23 of 26 probes passed. Rain fills the root-zone deficit before anything runs off, so a wetter catchment's extra water stays in the root zone and the storm runs off no more, which fails `mass/antecedent-monotonicity`. With no hillslope delay, only the channel's, it fails `momentum/routing-lag-consistency`; and it has no withdrawal term, so all 380 mm of the prescribed withdrawal on `mass/human-abstraction` goes unaccounted for. |
| [`tank`](models/tank) | submitted | The four-tank conceptual model of Sugawara and Funiyuki, as implemented in nzahasan/tank-model 3.0.0b3, vendored unmodified. | **FAIL (VIOLATION)**, 22 of 23 probes passed. Its one failure: it has no withdrawal term, so all 380 mm of the prescribed withdrawal on `mass/human-abstraction` goes unaccounted for. |
| [`topkapi`](models/topkapi) | submitted | TOPKAPI, kinematic waves integrated into soil, overland and channel reservoirs on each cell, from PyTOPKAPI v0.4.0, vendored unmodified. | **FAIL (VIOLATION)**, 24 of 25 probes passed. Overland water is reported in `channel`. It has no withdrawal term, so all 380 mm of the prescribed withdrawal on `mass/human-abstraction` goes unaccounted for. |
| [`cfe`](models/cfe) | submitted | CFE, the Conceptual Functional Equivalent of the National Water Model, NOAA-OWP's shared library built unmodified. Hourly, as upstream runs it, so almost every daily probe cannot feed it. | **PASS**, 1 of 1 probes scored. The one probe that can score it at its hourly step passes. A diagnostic run at PT1D, not archived, scored 11 of 13 and showed the surface cascade's retention depth in `channel`; see its README. |
| [`simhyd`](models/simhyd) | submitted | SIMHYD in the form MARRMoT v2.1.2 gives it, `m_18_simhyd_7p_3s`. A result here is about that formulation, which its authors distinguish from the original code. | **FAIL (VIOLATION)**, 17 of 25 probes passed. The budget closes. Interception and transpiration are each capped at demand, so together they reach up to twice potential evaporation (`et_plausible`, `energy/pet-consistency`); the solver's smoother and tolerance let the canopy exceed its capacity (`state_bounds`); and it has no withdrawal term, so all 380 mm of the prescribed withdrawal on `mass/human-abstraction` goes unaccounted for. Its rate cap on infiltration moved runoff with the step under the step probe's version 2, whose storms came in bursts; version 3 holds the intensity and it passes. |
| [`mcp1`](models/mcp1) | submitted | MCPModel1, the single-node Mass-Conserving Perceptron of Wang and Gupta: one store and two gated outflows, trained on the Leaf River, at the published checkpoint. | **FAIL (VIOLATION)**, 21 of 23 probes passed. The budget closes to under 1e-6 of the rain. There is no capacity parameter anywhere in the model, so the case's stated capacity is N/A for its store, which passes that number without running away. What remains is `mass/antecedent-monotonicity` and `mass/human-abstraction`. |
| [`mcp2`](models/mcp2) | submitted | MCPModel2, MCPModel1 with a learned term that adds water below a learned store level and removes it above, declared as `gwex`, at the published checkpoint. | **FAIL (VIOLATION)**, 18 of 23 probes passed. The budget closes to under 1e-6 of the rain. There is no capacity parameter anywhere in the model, so the case's stated capacity is N/A for its store, which passes that number without running away. It fails `mass/dry-down`, `energy/pet-consistency`, `mass/antecedent-monotonicity`, `mass/human-abstraction` and `mass/rainfall-intermittency-response`. |
| [`mcp3`](models/mcp3) | submitted | MCPModel3, the three-node MA_5 Mass-Conserving Perceptron: a primary store whose outflows pass through a surface node, reported as `channel`, and a groundwater node, at the published checkpoint. | **FAIL (VIOLATION)**, 20 of 24 probes passed. The budget closes to under 1e-6 of the rain. There is no capacity parameter anywhere in the model, so the case's stated capacity is N/A for its store, which passes that number without running away. Its surface node fails `momentum/routing-conservation` (62.4 mm against a 1.9 mm bound), and it also fails `mass/antecedent-monotonicity`, `mass/dry-down` and `mass/human-abstraction`. |
| [`mcp4`](models/mcp4) | submitted | MCPModel4, a five-node distributed-state Mass-Conserving Perceptron network whose gates read all five stores through learned matrices, at the published checkpoint. | **FAIL (VIOLATION)**, 17 of 23 probes passed. The budget closes to under 1e-6 of the rain. There is no capacity parameter anywhere in the model, so the case's stated capacity is N/A for its store, which passes that number without running away. Its learned matrices give a wetter catchment that runs off less, a dip after added rain, a 1.17 response to added rain and a rise in a rainless week; it also fails `mass/steady-state` and `mass/human-abstraction`. |
| [`mcp5`](models/mcp5) | submitted | MCPModel5, a three-node distributed-input Mass-Conserving Perceptron network whose stores each take a learned share of the rain, at the published checkpoint. | **FAIL (VIOLATION)**, 17 of 23 probes passed. The budget closes to under 1e-6 of the rain. There is no capacity parameter anywhere in the model, so the case's stated capacity is N/A for its store, which passes that number without running away. Its learned matrices give a dip after added rain and a response to added rain above the rain added; it also fails `mass/dry-down`, `energy/pet-consistency`, `mass/human-abstraction`, and `mass/multi-decadal-drift` on `non_degenerate`. |
| [`hbvec_raven`](models/hbvec_raven) | submitted | HBV-EC as emulated by Raven v4.12: Raven's own Alouette2 tutorial model, with the case's area and capacities. Renamed from `raven` after [#207](https://github.com/Flood-Lab/HydroTuring/issues/207), which also moved it off Raven's Salmon benchmark files, whose parameters were sampled at random. | **FAIL (VIOLATION)**, 24 of 29 probes passed. The budget closes. `LAKE_EVAP_BASIC` takes the full demand from the slow reservoir although there is no lake. That puts ET above PET on the humid cases and stops runoff within days of the last rain on `mass/dry-down`; without it, 23 of 24 pass. There is no withdrawal process, so `mass/human-abstraction` misses all 380 mm. |
| [`hype`](models/hype) | submitted | HYPE 5.36.0, the model SMHI runs operationally, built unmodified from the release archive, as one subbasin. | **FAIL (VIOLATION)**, 21 of 29 probes passed. The budget closes. The top soil layer is not capped, so `mrso` passes the case's capacity on the budget probes (`state_bounds`). Local river length is the square root of area, which fails `mass/area-invariance`, and all water crossing both reaches in series fails `momentum/routing-lag-consistency`. This configuration has no withdrawal, so all 380 mm on `mass/human-abstraction` goes unaccounted for. |
| [`prms`](models/prms) | submitted | PRMS 6.0.0, the USGS Precipitation-Runoff Modeling System: the release's own Linux executable, unmodified, as one HRU draining to one segment. | **FAIL (VIOLATION)**, 27 of 29 probes passed. Withdrawal stops when the reservoir it comes from runs dry, leaving 28.7% of the prescription on `mass/human-abstraction`, and Muskingum coefficients in single precision take `channel` to -0.0005 mm on `mass/ungauged-basin-closure`. The adapter snaps a canopy within the print quantum to capacity, documented in its README. |
| [`vic`](models/vic) | submitted | VIC 5.1.0's classic driver. It refuses a daily row, shown on the unmodified executable, so a daily row is held flat over 24 hourly solver steps. | **FAIL (VIOLATION)**, 23 of 30 probes passed. Its water budget closes, and `mass/catchment-closure` passes. ET exceeds a `pet` VIC never reads, and its `rlus` leaves out reflected longwave, `(1 - eps) * rlds`, on all 720 steps of `energy/radiation-consistency`. |
| [`mhm`](models/mhm) | submitted | mHM v5.13.4 with its routing module mRM, compiled unmodified from upstream's sources, on one cell. | **FAIL (VIOLATION)**, 27 of 28 probes passed. The budget closes. Its one failure: it has no withdrawal term, so all 380 mm of the prescribed withdrawal on `mass/human-abstraction` goes unaccounted for. `mass/area-invariance` does not exercise its multiscale parameter regionalisation here. |
| [`shud`](models/shud) | submitted | SHUD, the Simulator for Hydrologic Unstructured Domains, at upstream's master, `851fb8c`, past the canopy fix `0958682c78da` that no tag carries, on a minimal mesh. | **FAIL (VIOLATION)**, 15 of 28 probes passed. What remains is a double count in ET and solver noise at upstream's tolerance. The tag the proposal names, `cpu-accel-v1.1.1`, lost 30 to 60% of the rain to one line of `ET()` and passed 3 of 22. |
| [`noahmp`](models/noahmp) | submitted | Noah-MP v5.2.1 through HRLDAS, the land scheme of the National Water Model and WRF. One 86400 s step stops upstream's own checks, so a daily row is held flat over 24 hourly solver steps. | **FAIL (VIOLATION)**, 24 of 32 probes passed. Its water budget closes, and `mass/catchment-closure` passes. ET exceeds a `pet` Noah-MP never reads as demand, and monthly LAI keeps it moving under constant weather. |
| [`rvic`](models/rvic) | submitted | RVIC 1.1.1, the Lohmann routing model: a linearised Saint-Venant impulse response, built once and convolved with the inflow. | **FAIL (VIOLATION)**, 3 of 4 probes passed. It passes `momentum/slope-roughness-monotonicity`, `momentum/passive-reach-attenuation` and `momentum/froude-similarity`. It rebuilds the impulse response for each reach. The impulse response has one velocity for the whole record, so the wave travels at about the same speed at every state, which is what `momentum/wave-celerity-bounds` exists to catch and is the model's design. |
| [`mizuroute`](models/mizuroute) | submitted | mizuRoute v3.1.1, ESCOMP's stand-alone river routing model, built with its own Makefile, unmodified, on its diffusive-wave scheme. | **FAIL (VIOLATION)**, 3 of 4 probes passed. The diffusive wave passes `momentum/slope-roughness-monotonicity` and `momentum/froude-similarity`. On `momentum/wave-celerity-bounds` the scheme decides the verdict: the diffusive wave passes; the default impulse-response scheme shows no delay at all in these cases. On `momentum/passive-reach-attenuation` a 20 km reach given as one segment releases up to 9.6% more flood volume than entered it, past the 5% limit on one of the five gate seeds. The extra water comes out of the reach's channel storage, so mizuRoute's own budget closes; what fails is that the reach does not return to its initial storage. The verdict depends on the seed and on the segment length: in Skyan1002's runs 21 of 60 fresh seeds exceed the limit, and with five 4 km segments none does. |
| `reference_bucket` | exact | conserves water exactly by construction | must pass every probe that can ask it anything; N/A on the six energy probes and the four groundwater-exchange probes that need outputs it does not report |
| `reference_network_exact` | exact | routes the Y network without storage and conserves mass exactly | must pass `mass/routing-network-closure` |
| `reference_network_input_rescale` | broken | rescales a prescribed headwater inflow | caught by `routing_input_fidelity` |
| `reference_network_compensation` | broken | shifts water between the two headwater reaches | caught by `routing_reach_closure` |
| `reference_network_junction_loss` | broken | loses water at the junction | caught by `routing_junction_closure` |
| `reference_network_temporal_shift` | broken | shifts reported outflow in time without the corresponding storage change | caught by `routing_reach_closure` |
| `reference_network_stuck_router` | broken | retains 10% of inflow in channel storage | caught by `routing_recession_bound` |
| `reference_network_leaky_router` | broken | retains 0.1% of inflow in channel storage | caught by `routing_recession_bound` |
| `reference_network_negative` | broken | reports a negative routing discharge | caught by `routing_state_bounds` |
| `reference_network_pulsed_pool` | broken | conserves mass while upstream pulses help conceal a persistent downstream pool | caught by `routing_recession_bound` |
| `reference_exchange_exact` | exact | a lagged-head bookkeeping reference that closes its own groundwater balance exactly and reports genuinely bidirectional exchange | must pass `mass/gw-sw-exchange-consistency`, the only probe that can ask it anything |
| `reference_recharge_order_exact` | exact | the exact daily solution of one aquifer cell draining to a river, so added recharge is stored, then released | must pass `mass/aquifer-recharge-ordering` |
| `reference_confined_aquifer` | exact | exact interval solution of a confined aquifer connected to a prescribed-stage river | must pass `mass/aquifer-equilibrium-bounds` |
| `reference_confined_aquifer_implicit` | approximate | the same confined aquifer integrated with backward Euler and its own interval river flux | must pass `mass/aquifer-equilibrium-bounds` and `mass/aquifer-conductance-response` |
| `reference_ignored_aquifer_conductance` | broken | a conservative aquifer with a fixed 60-day relaxation time irrespective of the prescribed conductance | `aquifer_conductance_response` only |
| `reference_half_aquifer_conductance` | broken | conservative aquifer with half the prescribed conductance | `aquifer_conductance_response` only |
| `reference_amplified_river_head` | broken | multiplies the prescribed head change by 1.4 while conserving its own water ledger | caught only by `aquifer_equilibrium_bounds` on its probe |
| `reference_inflated_aquifer_storage` | broken | multiplies the supplied confined storativity by 1.4 while conserving its own water ledger | caught only by `aquifer_equilibrium_bounds` on its probe |
| `reference_recharge_blind` | broken | ignores `gw_recharge`, so its own budget no longer closes | caught by `aquifer_recharge_ordering` |
| `reference_recharge_overshoot` | broken | sends 120% of a recharge day to the river, so its storage falls below the control's | caught by `aquifer_recharge_ordering` |
| `reference_datum_exact` | exact | linear single-aquifer reference with all absolute heads and elevations shifted consistently | must pass `mass/groundwater-datum-invariance` |
| `reference_datum_dependent` | broken | positive exchange whose conductance depends on the numerical initial head | caught by `datum_flux_invariance` |
| `reference_zero_exchange` | broken | frozen aquifer reporting no exchange | caught by `datum_flux_invariance` |
| [`flex_lumped`](models/flex_lumped) | physical | lumped FLEX/HBV: interception, beta-partitioned unsaturated store, fast and slow reservoirs, geometry-aware triangular lag | must pass every probe that can ask it anything; **PASS**, 31 of 31 |
| [`flex_topo`](models/flex_topo) | physical | FLEX-Topo: plateau, hillslope and wetland units on real Wark fractions sharing one groundwater store | must pass every probe that can ask it anything; **PASS**, 30 of 30 |
| [`sacsma_snow17`](models/sacsma_snow17) | physical | the NWS's SAC-SMA with Snow-17 and a gamma unit hydrograph, ported from the legacy Fortran and checked against it | must pass every probe that can ask it anything; **PASS**, 31 of 31 |
| `reference_coupled` | exact | the bucket with snow sublimation and a surface energy budget: every kilogram converted at the latent heat of the phase it actually underwent | must pass every criterion of the three energy-flux probes; supports daily and hourly steps |
| `reference_snow_energy` | exact | an energy-balance snowpack: melt bought with `max(0, Rn - H - LE - G) / lambda_f`, liquid held in the pore space and reported as `lwsnl`, cold content carried as an energy deficit and reported as `csnow` | must pass every criterion of `energy/snowmelt-energy-water`; supports daily and hourly steps |
| `reference_degree_day` | broken | the same snowpack melted on air temperature through a degree-day factor, with a surface energy budget that closes around its evaporation alone, so nothing charges the fusion | caught by `melt_energy` |
| `reference_warming_free` | broken | melts on the energy actually available and reports its cold content honestly, but charges its budget for the fusion alone, so the pack warms towards 0 °C for nothing | caught by `melt_energy` |
| `reference_soil_heat` | exact | a synthetic fixed-layer fixture driven by incoming radiation, with prescribed depth, heat capacity and initial temperature | must pass `soil_heat_storage`; checks budget consistency, not temperature accuracy |
| `reference_frozen_soil` | broken | retains the conductive fluxes but reports a frozen soil temperature | caught by `soil_heat_storage` |
| `reference_half_soil` | broken | retains the conductive fluxes but halves the reported soil-temperature change | caught by `soil_heat_storage` |
| `reference_spatial_loss` | broken | Attribute-dependent loss fault; exact bucket in the declared reference domain | caught by `closure` |
| `reference_spatial_gain` | broken | Attribute-dependent gain fault; exact bucket in the declared reference domain | caught by `closure` |
| `reference_spatial_capacity` | broken | Fixed storage-output offset outside the declared reference domain | caught by `state_bounds` |
| `reference_spatial_forcing` | broken | Attribute-dependent forcing fault; exact bucket in the declared reference domain | caught by `forcing_fidelity` |
| `reference_spatial_et` | broken | Attribute-dependent et fault; exact bucket in the declared reference domain | caught by `et_plausible` |
| `reference_spatial_negative` | broken | Attribute-dependent negative fault; exact bucket in the declared reference domain | caught by `non_degenerate` |
| `reference_spatial_frozen` | broken | Attribute-dependent frozen fault; exact bucket in the declared reference domain | caught by `non_degenerate` |
| `reference_abstraction_blind` | broken | the same bucket, blind to the prescribed withdrawal, so the two variants come out identical | caught by `human_abstraction` |
| `reference_two_head` | broken | a water head and an energy head that never meet: both budgets close to 1e-15 and the latent heat implies an evaporation it never reported | caught by `flux_identity` |
| `reference_constant_lambda` | broken | coherent, but converts every kilogram at the same latent heat of vaporisation | caught by `flux_identity` |
| `reference_sublimation_blind` | broken | coherent for liquid water, but converts snow sublimation at the latent heat of vaporisation instead of sublimation | caught by `flux_identity` |
| `reference_ground_dodge` | broken | coherent, both budgets close, and the sensible flux never reads the soil: when the soil dries the ground flux absorbs the whole shift | caught by `partition_shift` |
| `reference_diurnal_bias` | broken | shifts sensible heat so the energy residual is +20 W/m2 by day and -20 W/m2 by night; the full-record residual cancels | caught by `energy_closure_by_phase` |
| `reference_radiative` | exact | the coupled reference with a skin: temperature diagnosed from the sensible heat flux through a fixed conductance, upward longwave that skin's emission plus the reflected sky at the emissivity it was given | must pass every criterion of `energy/radiation-consistency` |
| `reference_air_emitter` | broken | reports the skin's temperature but emits at the air's, reflected sky unchanged | caught by `radiative_identity` |
| `reference_no_reflection` | broken | reports emission alone as the total upward longwave, the reflected sky left out: 3 to 23 W/m2 that a 5% tolerance would not reliably see | caught by `radiative_identity` |
| `reference_energy_leak` | broken | discards 15% of net radiation; the energy counterpart of `reference_leaky` | caught by `energy_closure` |
| `reference_leaky` | broken | hides a silent 15% sink | caught by `closure` |
| `reference_cheater` | broken | solves for storage as whatever balances the budget | caught by `state_bounds` |
| `reference_degenerate` | broken | evaporates all precipitation, produces no runoff | caught by `non_degenerate`, `response_sign` |
| `reference_fixed_step` | broken | treats every row as a day whatever the step is | caught by `resolution_invariance` |
| `reference_anticipating` | broken | smooths runoff over a centred window, so three days of the future are in every value | caught by `causality` |
| `reference_climatology` | broken | emits the seasonal mean whatever falls, and keeps flowing without rain | caught by `dry_down` |
| `reference_saturating` | broken | caps its daily runoff, so an extreme storm adds rain and no runoff | caught by `monotone_response` |
| `reference_restless` | broken | a recession on an internal thirty-day clock, so it never settles | caught by `steady_state` |
| `reference_overflowing` | broken | reports its runoff plus 80% of the rain again, from nowhere | caught by `runoff_bounds` |
| `reference_area_leak` | broken | loses a share of runoff that grows with the area it is told | caught by `invariance` (area) |
| `reference_overshooting` | broken | a derivative term sharpens its hydrograph, so an added storm lowers later flow | caught by `response_nonnegativity` |
| `reference_sublimating` | broken | loses 40% of every snowfall to an unreported sublimation | caught by `phase_invariance` |
| `reference_snow_bypass` | broken | sends 15% of snowfall directly to the soil around the snowpack, preserving the catchment balance while breaking the internal snowpack balance; the 85% it keeps clears the probe's peak-fraction floor, so `closure` is the only criterion it trips | caught by `closure` |
| `reference_snowless` | broken | stores no snow and passes all precipitation through the snow module | caught by `snowpack_response` |
| `reference_thirsty` | broken | evaporates a fixed share of its soil store, never reading demand; conserves water exactly | caught by `demand_consistency` |
| `reference_annual_budyko` | broken | splits each day's rain by Fu's curve on the trailing year's totals of rain and demand, through a linear store; conserves water exactly and passes `mass/warming-response` | caught by `rain_timing_response` |
| `reference_cold_leak` | broken | the bucket with a tenth of every fall in the river the same day, snow in hard frost included; conserves water exactly and passes `mass/phase-counterfactual` | caught by `frozen_pulse` |
| `reference_calendar_melt` | broken | the bucket with a snowpack that stores and melts by the date and never reads the air; conserves water exactly | caught by `frozen_pulse` |
| `reference_driven_exchange` | exact | a boundary exchange driven by the prescribed external head against a constant catchment head, so it answers the head raised or lowered with a sustained flux; a positive control for `mass/exchange-response` | must pass `mass/exchange-response` |
| `reference_evolving_exchange` | exact | the same boundary against a catchment head that moves, `S dh/dt = C (H − h)` with a five-day time constant, so it is in equilibrium when scoring begins and answers a shift with the water that lifts its own head and little more; the positive control that fails if the shift begins during spinup, and the one the response floor is calibrated against | must pass `mass/exchange-response` |
| `reference_recharge_exchange` | exact | the evolving boundary on a losing catchment that drains half its runoff through it, storativity 1 mm/m: a 0.5 mm response against 1700 mm of throughput, exact and monotone in the head; the control that pins the criterion's normalisation, since a share of the gross exchange fails it and a share of the exchange's variation does not | must pass `mass/exchange-response` |
| `reference_noise_sink` | broken | conserves water internally, misreports its evaporation by a seeded 30% and declares the difference as a groundwater exchange; declares the prescribed external head and never reads it, so its budget closes to floating point and its exchange is identical whatever the head is | caught by `exchange_response` |
| `reference_token_exchange` | broken | `reference_noise_sink` with a head-driven trickle a million times weaker than the controls added, so its exchange answers the head with the right sign and a millionth of its own gross movement | caught by `exchange_response` |
| `reference_steady_sink` | broken | `reference_token_exchange` with its noise taken out: evaporation overstated by a constant 0.3 mm/day, 13% of the rain, declared as a steady regional inflow, with the same trickle on top. A constant sink adds nothing to the exchange's variation, so the share of the variation cannot see it and the much smaller share of the gross is what does | caught by `exchange_response` |
| `reference_stuck_router` | broken | a routing kernel summing to 0.9, so a tenth of every day's runoff never leaves the channel | caught by `routing_conservation` |
| `reference_leaky_router` | broken | the same kernel summing to 0.999, so a tenth of a percent stays behind: the smallest leak that probe exists to catch, and the one its allowance is calibrated against | caught by `routing_conservation` |
| `reference_snyder_router` | exact | consumes the declared geometry and routes a fixed rain share through a causal, conservative triangular unit hydrograph whose peak follows the duration-corrected Snyder lag from the excess-rainfall centroid | must pass both criteria of `routing-lag-consistency` |
| `reference_instant_router` | broken | accepts the geometry but returns the storm runoff in the rainfall row at every catchment scale | caught by `lag_time_bounds` |
| `reference_inverse_router` | broken | uses in-bounds lags of 1, 2, 1 and 3 days in ascending area order | caught by `scaling_monotonicity` |
| `reference_rating` | exact | the bucket with a real rating curve: yield enters a shallow floodplain and a deep channel reservoir with separated time constants, and the stage is the depth the channel's volume makes in a fixed bed, reported above the case's declared datum, so the gauge rises with the flow and a falling recession sits above where it sat on the way up | must pass every criterion of `momentum/stage-discharge-monotonic` |
| `reference_rating_drift` | broken | derives its stage from a slowly decaying running maximum of discharge (`peak = max(q, 0.997 * peak)` per day), so the gauge ratchets up with each flood far faster than it relaxes, stepping down only a fraction of a percent a day | caught by `rating_monotonic` |
| `reference_rating_inverted` | broken | reads the loop backwards, high while the flood is arriving and low once it is leaving: monotone in discharge, so only the loop sees it | caught by `rating_loop` |
| `reference_flat_stage` | broken | reports a constant stage, so there is no rating and no loop, only a number that does not vary | caught by `non_degenerate` |
| `reference_interception_blind` | broken | declares `canopy_capacity_mm` and ignores it, so the two capacity variants are bit-identical | caught by `interception_response` (evaporation response floor) |
| `reference_interception_wetter` | broken | a larger capacity raises runoff and pays for it out of a separate store | caught by `interception_response` (runoff may not rise) |
| `reference_interception_drier` | broken | a larger capacity lowers evaporation and parks the water in storage | caught by `interception_response` (evaporation may not fall) |
| `reference_interception_leaky` | broken | returns part of the paired difference as evaporation and drops the rest | caught by `interception_response` (paired closure) |
| `reference_interception_no_canopy` | exact | carries no canopy store; intercepted water evaporates in the same step and only `mrso` is reported | must pass every criterion of `mass/interception-response` |
| `reference_demand_leak` | broken | adds extra evaporation proportional to demand without taking it from any store | caught by `evaporative_demand_response` (paired residual) |
| `reference_soil_capacity_blind` | broken | declares `soil_capacity_mm` and ignores it, running an exact 80 mm bucket on both variants | caught by `soil_capacity_response` (evaporation response and drydown carryover floors) |
| `reference_soil_capacity_inverted` | broken | shrinks effective retention capacity as declared `soil_capacity_mm` grows while conserving water | caught by `soil_capacity_response` (runoff may not rise, evaporation may not fall) |
| `reference_soil_capacity_leaky` | broken | exact at 100 mm, but leaks 2%/day of storage above 100 mm unreported on the 320 mm variant | caught by `soil_capacity_response` (paired and drydown-block closure) |
| `reference_soil_unbuffered` | broken | shifts wet-day rain directly to wet-day evaporation over a fixed 80 mm bucket with no seasonal carryover into drydowns | caught by `soil_capacity_response` (drydown carryover and storage carryover floors) |
| `reference_soil_repartition` | broken | redirects dry-day baseflow and wet-day runoff from `mrro` to `evspsbl` over an identical fixed 80 mm bucket, passing both evaporation floors with zero additional stored water | caught by `soil_capacity_response` (storage carryover floor alone) |
| `reference_soil_channel_park` | broken | parks 12% of wet-day storm overflow in `channel` over a fixed 80 mm soil bucket (`mrso` bit-identical) and evaporates it once soil dries, passing total-storage carryover and flux floors | caught by `soil_capacity_response` (`mrso`-only storage carryover floor alone) |
| `reference_soil_gwex_import` | broken | leaves runoff bit-identical on a fixed 80 mm bucket while importing `gwex` on wet days into an auxiliary buffer inside `mrso` and evaporating it during drydowns | caught by `soil_capacity_response` (runoff reduction floor and `gwex`-import-netted evaporation floors) |
| `reference_linear_reservoir` | broken | implicit linear storage-ET reservoir that closes budgets and passes seasonal `mass/rain-demand-timing`, yet obeys temporal superposition under constant PET | caught by `rainfall_intermittency_response` only |
| `reference_block_budyko` | broken | applies Fu's curve to trailing 45-day rolling sums of rain and demand; passes seasonal `mass/rain-demand-timing`, blind to within-block clustering | caught by `rainfall_intermittency_response` only |
| `reference_intermittency_inverted` | broken | conservative bucket routing gentle showers to fast runoff and heavy storms to slow soil retention | caught by `rainfall_intermittency_response` only |
| `reference_storm_leaky` | broken | matches `reference_bucket` on dispersed rain while silently dropping 45% of storm-day runoff (`pr > 15 mm/day`) | caught by `closure` and `rainfall_intermittency_response` |
| `reference_uniform_flow` | exact | converts constant effective rainfall to discharge and solves exact rectangular Manning normal depth above the declared bed | must pass `uniform_flow_friction` and `gravity_friction_invariance` |
| `reference_saint_venant` | exact | advances one-dimensional continuity and momentum with a finite-volume solver from a non-equilibrium state; no normal-depth lookup | must pass `uniform_flow_friction`, `gravity_friction_invariance`, `momentum/wave-celerity-bounds`, `momentum/slope-roughness-monotonicity`, `momentum/passive-reach-attenuation` and `momentum/froude-similarity` |
| `reference_fixed_celerity` | broken | transports flow at 1 m/s across all hydraulic states and reach scales | caught by `wave_celerity_bounds`, `slope_roughness_ordering` and `froude_similarity` |
| `reference_split_delay` | broken | splits discharge between an immediate path and a fixed delay, matching the small-signal mean travel time while spreading the flood over the wrong time scale | caught by `froude_similarity` |
| `reference_inverted_friction` | broken | uses the exact Manning celerity with roughness inverted, so a rougher bed speeds the pulse up | caught by `slope_roughness_ordering` |
| `reference_fixed_depth_celerity` | broken | moves a pulse at a speed of `S^(1/2) / n`, as if the depth never adjusted: right directions, wrong sizes | caught by `slope_roughness_scaling` only |
| `reference_clamped_geometry` | broken | uses the exact Manning celerity but clips slope and roughness to a training range | caught by `slope_roughness_scaling` |
| `reference_pulse_leak` | broken | moves the pulse at the right speed and delivers 90% of it | caught by `pulse_volume` only |
| `reference_single_step_muskingum` | broken | Muskingum-Cunge with the whole reach as one step, so the outflow falls as the flood arrives; volume is conserved | caught by `flood_dip` only |
| `reference_sharpening_router` | broken | a kinematic wave plus two hours of its own time derivative, so the outlet peak exceeds the inlet peak | caught by `flood_peak_growth` |
| `reference_inverse_attenuation` | broken | a linear store that drains faster the longer the reach is, so the longer reach has the higher peak | caught by `flood_peak_length_order` only |
| `reference_frozen_router` | broken | returns the base flow whatever enters the reach | caught by `flood_volume` only |
| `reference_wrong_roughness` | broken | computes stage with Manning roughness 3% above the declared value, a 5.74% near-boundary residual | caught by `uniform_flow_friction` |
| `reference_wrong_slope` | broken | computes stage with bed slope 6% above the declared value, a 6% near-boundary residual | caught by `uniform_flow_friction` |
| `reference_slope_blind` | broken | consumes `manning_n` accurately in the rectangular Manning relation but hard-codes `slope = 0.0004` | caught by `gravity_friction_invariance` |
| `reference_linear_slope` | broken | consumes `manning_n` accurately but scales conveyance linearly with `slope` instead of `sqrt(slope)` | caught by `gravity_friction_invariance` |
| `reference_fixed_geometry` | broken | hard-codes both `slope = 0.0004` and `manning_n = 0.035`; passes compensation trivially, caught by the steep arm | caught by `gravity_friction_invariance` |
| `reference_roughness_blind` | broken | consumes `slope` accurately (passes the steep arm) while hard-coding `manning_n = 0.035` | caught by `gravity_friction_invariance` |
| `reference_clamped_roughness` | broken | uses exact rectangular Manning normal depth but clips `manning_n` to `0.025–0.045`, passing `momentum/uniform-flow-friction-consistency` on every seed | caught by `gravity_friction_invariance` |
| `reference_shallow_rating` | broken | draws its gauge from a section five times wider than the one the case declares, so the depth is right for a different reach and too shallow for this one | caught by `froude_subcritical`, and by `uniform_flow_friction` at steady flow |
| `reference_streamflow_only` | honest limit | reports discharge only, from a store that never reads the temperature | N/A (INCOMPLETE) on budget probes; caught by `response_sign` |
| `reference_in_sample` | broken | removes surface runoff above a fixed 55 mm daily precipitation cutoff | caught by `event_water_closure` |
| `reference_calendar` | broken | a recession that drifts with the calendar year | caught by `invariance` (time origin) |
| `reference_exchange_sign_error` | broken | a genuinely bidirectional aquifer-river exchange that closes its own groundwater balance exactly, but reports the aquifer-to-river component's sign flipped on every other step | caught by `exchange_components` |

</details>

## How a case is generated

Forcing is generated fresh at run time from a recorded seed. Nothing is
committed as data, so there is nothing to memorise, and a reviewer reviews a
short deterministic script instead of a binary blob. Each probe runs several
seeds and all of them must pass, so no model gets through on a lucky draw.
Any run reproduces exactly with `ht run --seed <n>`.

This is an **unseen-sample** guarantee, not a claim that the public generator's
distribution is secret. For evaluation against generators or data unavailable
during training, keep a second probe tree outside the repository and add it
with `--probe-root /secure/hidden-probes`. The model container receives only
opaque case metadata and the inputs needed for inference; the host retains the
probe identity, generator seed, annotations and scoring code. See
[docs/adapting-a-model.md](docs/adapting-a-model.md#private-evaluation-suites).

## Verdicts

A probe that can ask the model something passes or fails it, and the reason
is recorded separately from the verdict, because these mean different things:

- `VIOLATION` the model reported its budget and the budget did not close.
- `ERROR` the adapter or benchmark machinery failed. This is operational, not
  a scientific verdict, and is the one outcome that makes `ht run` exit 2.

A probe that cannot ask the model anything is `N/A`: not scored, and neither
a pass nor a fail. That happens two ways:

- `INCOMPLETE` the model never reported enough to be checked. Every
  streamflow-only model lands here on the budget probes. It has not violated
  conservation; it has declined to be falsifiable.
- `INCOMPATIBLE` the model and probe disagree on timestep, on a forcing or
  static input one needs and the other does not supply or declare, or on
  paired-perturbation support, so running them would not be meaningful.

A model passes when at least one probe could be put to it and every probe
that could be put to it passes. Otherwise it fails, with the worst reason
among the scored probes that did not pass; an unscored probe never supplies
that reason. A model that no probe could be put to at all is `N/A` too, and
`ht run` exits 1 for it as it does for a FAIL.

A scored verdict is one bit. Everything under it stays quantitative, so a
paper can show that one model leaks 6% and another 40% long before anyone
crosses the line.

## Quick start

```bash
pip install -e '.[dev]'

ht init-probe --list-templates            # probe shapes to start from
ht init-probe --template invariance      # start a new probe
ht list                                  # probes and models
ht validate                              # schema-check everything
ht gate                                  # the probe acceptance gate
ht run --model reference_bucket          # evaluate one model
ht run --model my-model --json out.json  # machine-readable report
```

A shared cluster with no Docker daemon runs the same images under Apptainer, with
`--runner apptainer`; see [Running on a cluster](docs/running-on-a-cluster.md).

Without installing, `./ht` (or `ht.cmd` in a Windows shell) runs the CLI
straight from `src/`, as does `python -m hydroturing` with `src` on
`PYTHONPATH`. Set `HT_ASCII=1`
for reports with the words and no marks, which is also what you get
automatically wherever the output stream cannot carry them.

## Submitting a model

Your model may be written in any language. It ships as a container plus a
thin adapter that reads `/io/request.json` and writes `/io/output/result.csv`.
The adapter is usually thirty lines. See [docs/adapting-a-model.md](docs/adapting-a-model.md),
and `AGENTS.md` if you are having a coding agent build the sandbox for you. Every model
reports in one vocabulary: [`schemas/lexicon.yaml`](schemas/lexicon.yaml) gives each
variable's name, units and sign, and what each packaged model's native outputs become.

**We want more models, and we want the ones you think matter.** Every
published rainfall-runoff model, every LSTM, every foundation model with a
hydrologic claim is in scope.

Start with a [model proposal](../../issues/new?template=model_submission.yml).
The form accepts AI-based, AI+physics and physics models, with separate links
for the model code and optional pretrained weights, and asks whether there is
a time window you want the test to run over.

**You do not need to be able to package it yourself.** The *packaging status*
field decides who the issue is assigned to and nothing else: ready means it is
yours to finish, help needed means the maintainer takes it. Either way the
proposal counts as yours, and five accepted proposals earn co-authorship on
the benchmark paper the same as one merged probe. Knowing which models are
worth putting through the benchmark is a judgement about the field, and it is
not one the maintainer can make alone.

Once a proposal is accepted, fork and build; the pull request comes from the
fork and closes the issue.

A submitted model is scored on the largest flood event of the generated
record rather than on all ten years of it: by default a month for a daily
model and a week for an hourly one, with the full spinup in front, located
by the probe's own reference model. That is what keeps a model that takes
seconds per forecast inside the probe's time budget. `window_days` in
`model.yaml` changes it; `full` asks for the whole record.

The container runs with no network and never sees the probe code, so a model
cannot read the tolerance it is being judged against. Every evaluation is
appended to [models/result.csv](models/result.csv).

**A model that fails is worth proposing, and so is one most probes cannot
score.** `INCOMPLETE` is the current state of nearly every published
rainfall-runoff model on the budget probes — it has not violated
conservation, it has declined to be falsifiable — and recording that honestly
is a large part of what this is for.

## Contributing a probe

**Please submit one.** A benchmark with four probes tests four things; the
reason this repository is open is that the physics worth testing is wider
than any one group knows. If you have spent time with a conservation law that
AI models get wrong, that law is a probe, and we would rather have it from you
than approximate it ourselves.

**Contributors of merged probes are co-authors on the benchmark paper.** The
threshold is one probe, merged and passing the acceptance gate, or five
accepted model proposals. This is how model intercomparison projects have
always worked in this field: you contribute an experiment, you are an author
on the paper that reports it. [CONTRIBUTING.md](CONTRIBUTING.md#credit) has
the full terms — author order, the right to decline, and what happens before
anything is submitted.

**[ROADMAP.md](ROADMAP.md) lists the probes we want**, each with a difficulty
and a note on what it discriminates. Claiming one is easier than inventing
one, but inventing one is welcome too; propose it first so nobody builds it
twice. The two we most want are the cross-budget consistency probes: a model
can close its water budget and its energy budget while being incoherent
between them, and nothing in the suite currently notices.

Propose first, then fork, then open a pull request — the same three steps for
a probe or a model. The proposal issue is where we find out whether a probe
discriminates, which is cheaper to learn in a paragraph than in three hundred
lines. Once it is labelled `accepted` it is assigned to you and nobody else
will build it.

Then do not start from a blank page:

```bash
ht init-probe --list-templates           # the shapes available
ht init-probe --template <kind>          # writes probe-draft.yaml
#   ... fill in the fields ...
ht init-probe --from probe-draft.yaml    # creates probes/<law>/<slug>/
ht gate --probe <law>/<slug>             # prove it discriminates
```

The templates cover conservation over one case, extrapolation in space and in
time, counterfactual response, and invariance. Each scaffolds into a probe that
already passes the gate against a placeholder case, so you can watch it
separate the reference models before writing any physics, then replace the
case with yours. `docs/writing-a-probe.md` has the details.

The gate is the only bar that matters, and it is a technical one: your probe
must pass an exact physical model and catch the deliberately broken ones. See
[GOVERNANCE.md](GOVERNANCE.md) for how disagreements about tolerances get
settled.

## Community

Questions, probe ideas, a model you would like evaluated, a tolerance you
think is wrong: the [HydroTuring Discord](https://discord.gg/e4t8kq6dZH) is
where that conversation happens, before and alongside the issues.

## Status

Suite `0.1.0`. Fifty-one probes, thirty-four mass, seven energy, ten momentum, synthetic track only. More
energy and momentum probes, and the real-data track, are next. The harness runs paired cases and
scores labelled regimes; spatial and temporal closure, counterfactual response
and invariance are represented in the suite. The roadmap lists the remaining
directions and their claim status. Scores are only comparable within a suite version.

## Layout

```
src/hydroturing/   harness: protocol, runners, criteria, scoring
probes/<law>/<id>/ probe.yaml, generate.py
models/<name>/     model.yaml, Dockerfile, adapter
schemas/           JSON schemas for both spec files, and lexicon.yaml, the variables
```

## Citation

If you use HydroTuring, please cite the paper,
[arXiv:2611.11563](https://arxiv.org/abs/2611.11563):

```bibtex
@misc{li2026hydroturingphysicsprobebenchmark,
      title={HydroTuring: A physics probe benchmark testing mass, energy, and momentum conservation in hydrologic models},
      author={Zhi Li and Changming Li and Siavash Shams and Han Wang and Qingyi Yang and Yuanhang Liu and Taiqi Lian and Xin Lan and Shunan Zhou and Binlan Zhang and Siddik Barbhuiya and Songkun Yan and Bing Li and Jinlong Hu and Yaji Wang and Zhenjiang Wu and Mofan Zhang and Kaihao Long and Jingzhi Chen and Yuan-Heng Wang},
      year={2026},
      eprint={2611.11563},
      archivePrefix={arXiv},
      primaryClass={physics.geo-ph},
      url={https://arxiv.org/abs/2611.11563},
}
```
