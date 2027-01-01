# mass/dry-down

**Without rain, runoff can only fall, and only stored water can drain.**

## The physics

A year of ordinary weather fills the catchment. Then no rain falls for two
years, and temperature and evaporative demand are held at their means over
those two years. For a model that takes in no water from outside, two things
are then exact. Nothing arrives to raise the flow, so once the water already
on its way has drained, runoff can only decrease. And the total that runs
off in the dry years cannot exceed what the catchment was holding when the
rain stopped, which is bounded above by its storage capacities: here 320 mm
of soil and 2 mm of canopy, plus any snow, groundwater and channel water the
model reports at that moment.

## What it measures

The criterion sums the runoff over the 730 rainless days and compares it
with that bound. It also checks that weekly means of runoff, and of the
soil, snow and canopy stores, never rise by more than 2 percent of their
level in the second week. The stores are judged from the second week on,
which allows for a model's own sampling noise but not for a season. The
exact model never rises at all.

Runoff is judged from the tenth week on, day 63, because water already in
the ground goes on draining for weeks after the rain stops. It wets the
bottom of the soil column or fills an aquifer, and the flow out of there
rises while the catchment as a whole dries. SUMMA and Wflow.sbm failed
version 1 in this way, on one gate seed each.

What fails it is a model whose runoff comes from something other than the
water it has: `reference_climatology` emits the long-term mean for the day
of the year whatever falls, and over two dry years runs off 613 mm from a
catchment that could hold 322, rising with each winter. An LSTM that has
learned a baseflow floor from its training basins does the same thing more
quietly.

When a model reports a non-zero `gwex`, the result also shows its net total over the
dry years next to the runoff, unless a value is missing or not a finite number. It is
not scored. A declared exchange with the outside is a source, and it can keep a store
up, or raise it, with no rain. MCPModel2 takes in 601 to 700 mm over the two years and
dHBV 2.0 918 to 1,054 mm, and both pass.

Demand is constant because a seasonal one can raise the flow without rain.
SAC-SMA evaporates water from the channel in proportion to unmet demand, so
a cool week takes less and the flow rises slightly. Version 1 kept the
seasonal demand and failed `sacsma_snow17` on 14 of 300 fresh seeds.
Temperature is constant for the same reason. A model can work out its own
demand from it: with only `pet` constant, `sacsma_snow17` with a Hamon
demand of its own fails 30 of 300 fresh seeds. A warm week can also
bring more condensation: in Noah-MP a little of it runs off, and that
fails 8 of 43 seeds. With both constant they pass every one.

## Results on the gate seeds

The exact bucket drains 39, 28 and 15 mm in two dry years against the
322 mm bound and never rises. The climatology model runs off 613 mm on
every seed and rises by 3.5 percent a week each autumn. The streamflow-only
reference drains 37, 42 and 24 mm and passes: a model needs no evaporation
to be right about this.

## Criteria

| Criterion | What it asserts |
| --- | --- |
| `dry_down` | runoff over the dry stretch stays under the storage bound; the soil, snow and canopy stores never rise after the first week, nor runoff from the tenth week on |
| `non_degenerate` | runoff is there and varies as it drains, so a constant zero cannot pass |

## Baselines

- `must_pass: reference_bucket, flex_lumped, flex_topo, sacsma_snow17`
- `must_fail: reference_climatology` on `dry_down`
