# Rain-on-snow response to warming

This probe asks whether a model conserves water through a rain-on-snow
event and simulates the loss of antecedent snow in a catchment near the
rain–snow transition. HydroTuring's existing warming-response probe
isolates evaporative demand in a rain-dominated catchment. This case adds
cold-season precipitation, snow storage and a warm storm.

## Storyline

The daily generator uses one weather draw per seed. Each variant runs
through 365 days before the same seven-day storm, followed by 23 dry days.
The control storm starts below freezing, then warms above freezing while
precipitation is near its peak. Daily temperatures include small seeded
perturbations around a prescribed storm profile.
The last 28 days before the event form the accumulation phase.
Control temperatures cool from −0.5 to −7.25 °C with daily perturbations
of up to ±0.15 °C. Even at +5 K, the last nine days are below freezing
with precipitation, allowing snow to accumulate before the storm.
The preceding 337 days are spinup. The accumulation phase is scored so that
misrouted snowfall can be detected when it enters the snow module.

The four scenarios are control, +1 K, +3 K and +5 K. Daily total
precipitation is identical across scenarios, as in the paper's
fixed-precipitation experiment. Apply each temperature offset throughout
the record, including spinup. Calculate daily potential evaporation (mm/day)
as `pet = max(0, 0.13 * (tas + 5))` using that scenario's air temperature
in °C. This synthetic forcing lets evaporative demand respond to warming.
Changes in runoff may reflect both snow processes and evaporation.
The model partitions the same total precipitation into
rain and snow. The dates, weather and catchment are synthetic.

Following `mass/snowpack-mass-closure`, all scenarios set `canopy_capacity_mm` to zero so that canopy interception does not reduce the precipitation entering the snow module. For models that ignore this setting, check for upstream interception losses before interpreting the residual.

## Scoring

All fluxes and SWE are expressed per unit area of the entire catchment. The probe does not prescribe snow cover fraction. Under partial snow cover, `prra` includes rain on both snow-covered and snow-free ground. If a model reports only drainage from the base of the snowpack, its adapter must add the rain reaching snow-free ground directly, weighting each contribution by area where needed. If the model already includes that rain, the adapter must not add it again.


The snow module receives total precipitation `pr` and releases liquid
water `snm` to the ground and sublimation `sbl` where reported. All
fluxes are in mm/day. For each contiguous phase, the residual in mm is
integrated precipitation minus integrated liquid delivery and
sublimation minus the change in snow water equivalent (SWE, `snw`).
Each scenario must have nonnegative post-spinup SWE and a sum of absolute
phase residuals within 5% of total scored precipitation. Absolute phase
residuals prevent opposite errors in accumulation and melt from canceling.

All four runs must have snow on the ground immediately before the storm.
Each warmed run (+1, +3 and +5 K) must have strictly less prestorm SWE
than the control. The warmed runs may tie. The reported SWE ratio is the
largest warmed prestorm SWE divided by control prestorm SWE, and a zero prestorm SWE fails independently of that ratio. All runs must close their mass budgets.

Where reported, `prra` measures rain reaching the snow-module boundary
before interaction with the snowpack. Daily `prra` must lie between zero
and total precipitation. Storm-total `prra` must be nondecreasing along
the warming ladder and higher at +5 K than in the control if the control
includes any snowfall. Equal totals are valid once precipitation is
entirely liquid. Models that omit `prra` are still scored on the snow
budget and antecedent SWE, with the liquid-precipitation check explicitly
marked unavailable.

The report gives prestorm and end-of-storm SWE, total storm precipitation,
and total liquid water delivered to the ground (`snm`) for each scenario.
It also reports changes from the control in prestorm SWE, liquid delivery
and, where available, storm rainfall and runoff. Only the seven storm days
contribute to event totals. Liquid delivery and runoff may change in either
direction under warming.

The experiment covers a single synthetic transition regime. It does not
resolve elevation bands, reproduce the four historical floods, or
estimate flood occurrence. Models need to report SWE and liquid water delivered by the snow module
to be scored. Runoff diagnostics are included where reported.

## Acceptance gate

```sh
ht gate --probe mass/rain-on-snow-warming
```

The conservative bucket and SAC-SMA with Snow-17 must pass, including the storm rainfall check.
`reference_snowless` closes its budget algebraically and fails the snow
response. `reference_snow_bypass` diverts some snowfall into soil and
fails the snow-module budget while conserving catchment water.
For a single seed, compare the four warming levels in the JSON report
under `rain_on_snow_response.diagnostics.variants`. The
`changes_from_control` field gives the differences from control.

```sh
ht run --probe mass/rain-on-snow-warming --model reference_bucket --seed 4242 --json bucket.json
ht run --probe mass/rain-on-snow-warming --model sacsma_snow17 --seed 4242 --json snow17.json
```

Based on [Hao et al. (2025), Divergent responses of historic rain-on-snow flood extremes to a warmer climate](https://doi.org/10.1038/s43247-025-02354-6).
