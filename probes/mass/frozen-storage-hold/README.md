# mass/frozen-storage-hold

**Snow that falls in hard frost waits until the frost lets go.**

## The physics

Precipitation that falls while the air stays well below freezing is stored on
the ground as snow. No liquid water leaves it until there is energy to melt
it, so a known extra depth added inside a long frost may not change the river
before the frost is over, and has to change it afterwards. The same depth on
the same days in mild air is rain, and on wet ground part of it reaches the
river before the spell is out.

The suite can already audit a snowpack: `mass/snowpack-mass-closure` balances
the pack's own fluxes and storage. It needs `snm` and `snw`, so a model that
reports runoff alone is N/A there. `mass/phase-counterfactual` does reach such
a model, but it compares volumes integrated over the record, and a leak moves
water in time rather than in volume. `reference_cold_leak`, the bucket with a
tenth of every snowfall in the river the day it falls, passes it. The nearest
probe is `mass/snow-cooling-response`, which also reaches a model that reports
runoff alone: it asks that colder winters move the season's timing, and accepts
`reference_cold_leak` too. This probe follows one prescribed depth of water
through the runoff, under sustained freezing and then after it, and catches it.

## The case

One spinup water year and one scored water year from 1 October, daily. Between
5 and 25 December a spell of 65 to 80 days starts. Four variants cross two
changes inside it:

| Variant | Air during the spell | Precipitation |
| --- | --- | --- |
| `cold` | -8 C or colder every day | base |
| `cold_added` | the same | base + 150 mm in five falls, days 12 to 32 of the spell |
| `mild` | +4 C every day | base |
| `mild_added` | the same | the same base + the same 150 mm |

Everything else is identical, potential evaporation included: it is computed
once from the cold air, so demand cannot carry the signal. October and November
of the scored year are scaled to 400 mm, so that the soil is near capacity when
the spell starts and added rain has to show in the runoff.

## Criteria

All three shares are of the added 150 mm, which the case prescribes, so no
denominator can approach zero. `dQ` is runoff with the added water minus runoff
without it.

| Clause of `frozen_pulse` | What it asserts | Limit |
| --- | --- | --- |
| held | cold pair: the sum of `abs(dQ)` from the start of the scored year to the end of the spell | at most 0.05 |
| released | cold pair: the sum of `dQ` from the end of the spell to the end of the record | at least 0.20 |
| warm-state responsiveness | mild pair: the sum of `dQ` from the first added day to the end of the spell | at least 0.10 |

The third clause is what makes the first one mean something. A long lag and a
pack that never reads the air both hold the water in the frost, for no reason
that has to do with the frost. A model that never reads the air gives
both pairs the same `dQ`, so with the third limit above the first it cannot
meet both, whatever else it does.

There is no ceiling on the release, because added water can push out water that
was already stored. A non-finite runoff fails.

`non_degenerate` runs without its rain-runoff correlation (`min_response:
null`): in a year whose flood is melt that correlation can honestly be negative.

### Where the limits come from

The first two limits were set on seeds 0 to 199 and checked, unchanged, on
2000 to 2199. The third was then lowered from 0.30, because it failed honest
packs above a slow store, and all three were checked on 3000 to 3199, which had
not been looked at. Extremes over all 600:

| Model | held (max) | released (min) | mild (min) | Passes |
| --- | --- | --- | --- | --- |
| `reference_bucket` | 0.000 | 0.895 | 0.880 | 600 of 600 |
| `sacsma_snow17` | 0.0001 | 0.839 | 0.912 | 600 of 600 |
| `reference_sublimating` | 0.000 | 0.276 | 0.727 | 600 of 600 |
| degree-day pack above a store that gets 60% of the water and drains 0.6% a day | 0.000 | 0.342 | 0.132 | 600 of 600 |

- *Held*, 0.05, is the suite's engineering rule. The leaking control sits at
  0.100 on every seed.
- *Released*, 0.20, is set by a pack that loses snow to the air, which is
  physical: `reference_sublimating` bottoms out 1.4 times above it. A pack that
  saturates at 100 mm and loses the rest releases 0.000.
- *Warm-state responsiveness*, 0.10, is twice the first limit. Anything above
  0.05 rules out a model that never reads the air; the rest is room for slow
  basins.

Each must-fail model fails `frozen_pulse` on all 600 seeds. So do four synthetic
runoff rules that never read the air: lags of 60 and 90 days, and linear stores
draining 0.2% and 1% a day.

## What it does not claim

- **It is not a thaw test.** *Held* is judged to the end of the spell. On the
  200 calibration seeds the air first rises above 0 C between 6 and 52 days
  later (median 29), and some days after the spell can be as cold as those in it.
  Nothing is asked of that stretch except that the water is
  out by the end of the record: near freezing, a basin with height or a daily
  range can honestly melt a little. A model that leaks only between -8 and 0 C
  therefore passes.
- **It does not ask what melts the pack.** A model that stores by the air and
  then melts from 1 April at a fixed rate, whatever the air, passes. So does one
  that delays every fall in frost by a fixed 70 days, because the spell never
  ends more than 68 days after the first added fall.
- **It counts any change in the runoff, not the added water itself.** Deeper snow
  can insulate the soil and change how water already in it drains. A model that
  moves its winter runoff by more than 5% of the added depth that way fails
  *held* without releasing any snow.
- **It needs a basin that answers rain within the spell.** The limits allow a
  slow one, not any: an honest degree-day pack above a linear store that receives
  60% of the liquid water passes when the store drains 0.6% a day and fails
  *warm-state* at 0.3%, on every seed. With all the water through the store it
  still passes at 0.3%.
- **It misses a drip that does not depend on the added snow.** A pack that drips
  2 mm a day in any air passes on nearly every seed, because both cold runs drip
  alike.
- **It assumes little open water.** Snow that falls on open water and goes straight
  to the river counts as a leak, so a model that does this fails *held* once the
  water covers more than 5% of the basin.
- **It can fail a pack that loses most of its snow to the air.** One that loses 60%
  fails *released* on about a quarter of the seeds.
- **It does not prove a snowpack, or a closed budget.** These pass, and are left to other
  probes: `reference_snow_bypass`, which sends 15% of snowfall to the soil and
  shows at most 0.045 in the river; a queue that holds rain while the air is
  below freezing; and a model that destroys half of every snowfall, which fails
  on 2 seeds of 600. Unreported sublimation cannot be told from such a loss with
  runoff alone.
- `tas` stands for the whole contributing area.

## Baselines

On the gate seeds, lowest to highest:

| Model | held | released | mild | Verdict |
| --- | --- | --- | --- | --- |
| `reference_bucket` | 0.000 | 0.959 to 0.990 | 0.997 to 1.000 | pass |
| `sacsma_snow17` | 0.000 | 0.945 to 0.982 | 0.916 to 0.986 | pass |
| `reference_cold_leak` | 0.100 | 0.837 to 0.898 | 0.913 to 1.000 | fail, *held* |
| `reference_calendar_melt` | 0.000 | 0.694 to 0.923 | 0.000 | fail, *warm-state* |
| `reference_climatology` | 0.000 | 0.000 | 0.000 | fail, *released* and *warm-state* |
| `reference_snowless` | 0.976 to 1.000 | 0.000 to 0.024 | 0.976 to 1.000 | fail, *held* and *released* |
| `reference_streamflow_only` | 0.939 to 0.963 | 0.037 to 0.061 | 0.939 to 0.963 | fail, *held* and *released* |

Off the gate, `reference_sublimating`, `reference_snow_bypass` and
`reference_calendar` pass; the last repeats its baseflow by the year, but its
snow is driven by the air.

`flex_lumped` and `flex_topo` declare that they have no snow module and are N/A.

Of the packaged models that run in containers, eleven pass on the gate seeds and
on ten other seeds each: `cwatm`, `hbvec_raven`, `hype`, `lisflood`, `mhm`,
`noahmp`, `prms`, `shud`, `summa`, `vic` and `wflow_sbm`. `dhbv2` passes on the
gate seeds. `google_flood_forecast` fails *held*, by a small margin: before the
frost ends its runoff moves by 7.9% of the added water on the gate seeds, and on
the ten others by 4.1% to 7.3%, with six of the ten over the limit. One of the
six also releases too little, 15.8%.

## Adapting a model to this probe

Only `mrro` is required, plus consuming `tas`. An adapter that derives other
inputs from temperature should let them move.

A model with no snow store should say so with `snw` under `zero_stores` in
run.json, in all four variants. It reads N/A if its runoff is finite, no variant
reports snow and the river gets at least 0.9 times as much of the added water
during the frost as it does in mild air, where it has to get the 0.10 that
*warm-state responsiveness* asks. Otherwise the declaration is ignored and the
model is scored. Snow that is merely zero is not a declaration, and is scored.
