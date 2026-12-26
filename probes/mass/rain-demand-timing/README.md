# mass/rain-demand-timing

**The same rain, out of step with demand, must run off more.**

## The physics

Whether rain runs off or goes back to the atmosphere depends on when it
arrives as much as on how much of it there is. Rain that falls in the season
of high evaporative demand meets an atmosphere ready to take it back, so much
of it is spent wetting a soil that dries again within days. The same rain
falling in the season of low demand fills the soil, stays there, and leaves
as runoff. Over a long record the difference is large: with the same rain and
the same demand in total, a climate whose wet season coincides with its warm
season runs off less than one whose wet season does not (Milly 1994,
doi:10.1029/94WR00586; it is why Mediterranean catchments yield more water
than a Budyko curve on their annual totals predicts).

The probe moves only that timing. Two runs share the spinup, the air
temperature and the potential evaporation step by step, and every scored
year carries exactly the same rain. In `in_phase` the wet season sits on top
of the demand peak; in `anti_phase` each year's rain is rotated by half a
year into the season of low demand. Integrated over the record, the shifted
rain must run off more, by a real share of the rain, and where the model
reports evaporation, that must not rise, because the extra runoff comes out
of it.

This is not `mass/warming-response`. That probe moves the amount of demand
and asks for the sign of the response; here the amount of demand and the
amount of rain are both fixed. A model can get the warming probe exactly
right while knowing nothing about timing: one that relates evaporation to the
trailing year's totals of rain and demand, as a Budyko curve does, or a
learned model that reads the climate from static attributes such as aridity
rather than from the sequence. To either, the two runs here are the same
climate, and it responds by nothing.

## The case

Ten scored years of daily weather after a one-year spinup, on the warm,
rain-dominated catchment of the warming probe: air temperature around 16
degC with no days below freezing, about 810 mm of rain and 1040 mm of
potential evaporation a year, so the catchment is water-limited and the
timing of rain against demand matters. Snow is avoided because it would add
its own timing.

The scored rain is a wet-day process whose probability peaks in midsummer,
with the demand; the spinup rain has no season, so both runs enter the
window from the same state. `anti_phase` applies `np.roll(pr[block], 182)`
to each scored block of 365 rows independently. A rotation is a permutation,
so each year's total, and the record's, is the same to the last bit, and so
is the distribution of storm sizes. Years are blocks of rows rather than
calendar years, as in the other synthetic probes (`doy = day % 365`), so
leap days move the timestamps and nothing else.

## Criteria

| Criterion | What it asserts |
| --- | --- |
| `rain_timing_response` | over the scored record, runoff in `anti_phase` exceeds `in_phase` by at least 2% and at most 50% of the rain, net of any extra declared import (`gwex`), and evaporation, where reported, does not rise by more than 0.5% of the rain; the reported value is that net runoff change as a share of the rain |
| `non_degenerate` | in both variants runoff varies over the record, so a constant cannot pass, and is at most 98% of the rain |

`non_degenerate` sets no floor on the runoff ratio here and does not check that
runoff correlates with the last week's rain, as it does on most probes. In
`in_phase` the rain falls when demand is highest, so most of it evaporates and
what runs off comes mainly from stored water. A weak correlation or a very low
runoff ratio is then no sign of a degenerate model: SUMMA shows a weak
correlation and a ratio just under 2% on some fresh seeds, TOPMODEL the first
and SAC-SMA the second, and SHUD's ratio falls to 0.3%. Neither check is needed
to catch a constant or a timing-blind model, which fail the 2% floor of
`rain_timing_response`.

The criterion checks the forcing before it scores: demand and temperature
identical step by step, the rain the same set of daily values, and the rain
actually moved.

Water a model declares as imported (`gwex`) is a legitimate source in the
budget probes, but it is not a response to the timing of the rain. A model
that sees only annual totals could otherwise pass by importing more
groundwater in the cool season, where the shifted rain now falls, so any
extra import in `anti_phase` is subtracted from the runoff change, and less
import is not credited. The accepted proposal also had a paired budget
(`|R| <= 0.05 |dQ|`); it is not used, because closure is already scored for
every model by `mass/catchment-closure`, and a declared import was the way a
closed budget could still fake a response here. Only runoff is required, so a model that reports streamflow
and nothing else is measured here; its evaluation window is the whole scored
record (`min_window_days: 3650`), because the response is a statement about
seasons and years.

## Baselines

Range over the three gate seeds:

| Model | Runoff change, share of rain |
| --- | --- |
| `reference_bucket` | +6.6% to +9.6% |
| `flex_lumped` | +9.0% to +11.5% |
| `flex_topo` | +7.2% to +8.8% |
| `sacsma_snow17` | +10.8% to +15.6% |
| `reference_annual_budyko` | -0.1% to +0.3% (must fail) |
| `reference_thirsty` | 0.0% to +0.1% (must fail) |
| `reference_streamflow_only` | -0.8% to -0.6% (must fail) |

Over 100 further seeds (900001 to 900100) the four physical models range
from +4.8% to +17.9% and never fail; the smallest, `reference_bucket`, stays
more than twice the 2% floor. The three broken models range from -1.4% to
+0.7% and fail on every seed.

In every physical model the extra runoff is most of the evaporation that did
not happen; the remainder is still in storage at the end of the record,
because the last year's shifted rain falls late in it.

- `reference_annual_budyko` is new with this probe. It splits each day's rain
  by Fu's curve (w = 2.6) evaluated on the trailing 365 days' totals of rain
  and demand, and releases the runoff share through a linear store. It
  conserves water exactly and passes `mass/warming-response` in both
  directions (runoff falls by 0.22 and rises by 0.27 per unit of demand
  added and removed), so it is a model the rest of the suite does not catch.
- `reference_thirsty` evaporates a fixed share of its store whatever the
  demand, so the season of the demand cannot reach it.
- `reference_streamflow_only` runs off a fixed share of a store that never
  reads the demand.

## What the probe cannot tell apart

Only the rain moves, so the probe shows that a model's evaporation follows
the season, not that it reads the demand it is given. A model that sets its
evaporative share from the day of year passes too: a 15% seasonal swing
around the same annual Budyko share scores +7.7% to +8.8% on the gate seeds.
Telling the two apart would need a case that moves the demand against the
calendar, which this probe does not do.

## Adapting a model to this probe

Nothing beyond the standard forcing: `pr`, `tas` and `pet` are supplied as
always, and only the arrangement of `pr` within each year differs between
the variants. A model that computes its own demand from temperature sees the
same demand in both, because the temperature is identical.
