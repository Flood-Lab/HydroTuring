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

The case sets `canopy_capacity_mm = 0` by default to isolate snow processes.
Models such as mHM may retain their own canopy interception schemes.
The mass balance accounts for changes in canopy storage and evaporation
of intercepted water where reported.

## Scoring

All fluxes and SWE are expressed per unit area of the entire catchment. The probe does not prescribe snow cover fraction. Under partial snow cover, `prra` includes rain on both snow-covered and snow-free ground. If a model reports only drainage from the base of the snowpack, its adapter must add the rain reaching snow-free ground directly, weighting each contribution by area where needed. If the model already includes that rain, the adapter must not add it again.


For each phase, sum fluxes in mm/day over the time steps and take storage
changes from the end of the preceding phase to the end of this one.

```text
R = sum((pr - snm - sbl - evspsblcan) * step_days) - Δsnw - Δcanopy
```

Here `snm` is liquid reaching the ground. Include `sbl`, `evspsblcan`
and canopy storage (`canopy`) where reported. `sbl` includes sublimation
from both ground snow and canopy-intercepted snow. `evspsblcan` represents
evaporation of intercepted liquid water only. The two fluxes must not overlap.
With no canopy interception, the canopy terms vanish. If interception is active,
unreported losses remain in the residual. Subtracting total `evspsbl`
would incorrectly credit soil evaporation and transpiration against
snowfall diverted to the soil.

Each scenario must have nonnegative post-spinup SWE and a sum of absolute
phase residuals within 5% of total scored precipitation. Absolute phase
residuals prevent opposite errors in accumulation and melt from canceling.

All four runs must have snow on the ground immediately before the storm.
Each warmed run (+1, +3 and +5 K) must have strictly less prestorm SWE
than the control. The warmed runs may tie. At +5 K, pre-storm SWE must be
at least 20% lower than in the control. The reported ratio is
`SWE_plus5k / SWE_control`. A pass requires a ratio in (0, 0.80].

Warming can reduce snowfall even without melt. As a sensitivity check,
sum precipitation on days at or below 2.4 °C during the 28-day accumulation
period. Across the five gate seeds and seeds 960000–960019, this simple
partition gives 27.2–33.8% less snowfall at +5 K than in the control.
The illustrative cutoff is the upper end of the range of rain–snow
transition temperatures covering 95% of stations in
[Jennings et al. (2018)](https://doi.org/10.1038/s41467-018-03629-7).
Models use their own phase rules.

The 20% floor is specific to this synthetic event. It allows for differences
in phase partitioning, initial snow storage, refreezing and liquid water
retention while rejecting a nearly constant pack with only trace sublimation
changes. Across the same 25 seeds, HBV-EC/Raven, HYPE, mHM, Noah-MP, PRMS,
the bucket and SAC-SMA/Snow-17 retained 19.74–39.82% of control SWE at +5 K.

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
fails the canopy and snow budget while conserving catchment water.
For a single seed, compare the four warming levels in the JSON report
under `rain_on_snow_response.diagnostics.variants`. The
`changes_from_control` field gives the differences from control.

```sh
ht run --probe mass/rain-on-snow-warming --model reference_bucket --seed 4242 --json bucket.json
ht run --probe mass/rain-on-snow-warming --model sacsma_snow17 --seed 4242 --json snow17.json
```

Based on [Hao et al. (2025), Divergent responses of historic rain-on-snow flood extremes to a warmer climate](https://doi.org/10.1038/s43247-025-02354-6).
