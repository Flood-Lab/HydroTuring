# mass/snow-cooling-response

**Colder winters over the same precipitation must delay the runoff.**

## The physics

In a catchment with a real winter, the air temperature decides when the
year's water leaves. Precipitation that falls as snow is held until spring,
so the colder the winter, the more of the same water waits in the pack and
the later it runs off. Over a water year the runoff's centre of timing, the
day by which half of it has passed weighted by flow, moves later as winters
cool, and the winter runoff falls (Stewart, Cayan and Dettinger 2005,
doi:10.1175/JCLI3321.1, observed the reverse as western North American
winters warmed).

No probe in the suite asks this of a model. `mass/phase-counterfactual`
turns snow into rain and asks that the integrated volumes stay put, which a
model that never reads the temperature satisfies by doing nothing:
`reference_climatology` passes it. `mass/warming-response` uses a snow-free
catchment on purpose. So a model whose snowpack, or whose runoff seasonality,
comes from the calendar or from learned climatology rather than from the air
passes every snow probe there is. This one cools the winters in
three steps and asks for the response the physics requires.

## The case

Five scored years of phase-counterfactual's continental weather after a
one-year spinup, which hold four complete water years: about 850 mm of precipitation a year and a fifth of the
scored days below freezing. The variants `cool1`, `cool2` and `cool4` take
1, 2 and 4 degrees off every scored day from day of year 305 to 119 (early
November to the end of April). Precipitation and potential evaporation are
byte-identical across all four, and so is the spinup, so only the phase of
the precipitation and the timing of melt can change. Rows define the years
(`day % 365`); water years start at day 273.

## Criteria

| Criterion | What it asserts |
| --- | --- |
| `cooling_response` | at `cool4` the runoff centre of timing, averaged over the water years, moves at least 3 days later and November to March runoff falls by at least 5%; where `snw` is reported, from each variant to the next colder one no season's peak shrinks (1 mm) and the last day with snow on the ground never comes earlier (1 day) |
| `non_degenerate` | runoff varies with the weather, so a constant cannot pass |

Runoff is scored only at `cool4`. The accepted proposal also asked that its
timing never move earlier from one step to the next, but frozen ground breaks
that rule for a physical reason. These winters average close to 0 degC and
still bring rain, so one or two degrees of cooling can freeze the soil while
rain is falling, and that rain runs off at once instead of reaching
groundwater and leaving in spring. CWatM, which stops infiltration into
frozen soil, moves up to 2.9 days earlier between two steps on some seeds. At
4 degrees the snow outweighs this. No broken reference needs the rule to be
caught: the three temperature-blind ones move by exactly nothing and fail
both floors. The snowpack checks hold at every step.

Only the mean over the water years is scored, not each year. In a dry year a
later melt can lose part of the spring peak to evaporation while the autumn
runoff stays put, so that year's centre moves earlier although the snow
behaves correctly. SAC-SMA does this between steps on 4 of 595 fresh seeds, by
up to 7 days, and CWatM on every gate seed, by up to 9 days.

Only runoff is required, plus consuming `tas`, so a model that reports
streamflow and nothing else is scored on the timing. A model that declares
it has no snow store (`snw` under `zero_stores`, or a note in run.json saying
so) and reports `snw` as zero in every variant is N/A: cooling winters does
not have to move its runoff. A declaration is accepted only when the reported
snow bears it out, because it may only cost the model; with snow on the
ground it is ignored and the model is scored. Snow that is merely zero is not
a declaration, because a model with a snow module that never builds any snow
in this climate is exactly what the probe looks for. Non-finite `snw` fails,
since it would switch off the snow checks.

## Baselines

Range over the gate seeds:

| Model | Timing shift at `cool4` | Winter runoff at `cool4` | Verdict |
| --- | --- | --- | --- |
| `reference_bucket` | +12.3 to +24.9 d | -40% to -73% | pass |
| `sacsma_snow17` | +16.0 to +33.3 d | -68% to -87% | pass |
| `reference_climatology` | 0.0 d | 0% | fail |
| `reference_streamflow_only` | 0.0 d | 0% | fail |
| `reference_snowless` | 0.0 d | 0% | fail |

`flex_lumped` and `flex_topo` declare that they have no snow module and are
N/A. Off the gate, `reference_snow_bypass`, `reference_calendar` and
`reference_sublimating` pass, because their snow is driven by the air.

Over 100 further seeds (900001 to 900100) all three pass on every one: the
timing shift at `cool4` ranges from 11.2 to 27.8 days for `reference_bucket`,
14.4 to 38.0 for `sacsma_snow17` and 6.4 to 20.2 for `reference_sublimating`,
and winter runoff falls by at least 29%. The smallest shift seen on any seed
is 4.6 days, for `reference_sublimating` on seed 950074.

## Adapting a model to this probe

The probe changes `tas` only, and only in the cold season; `pr` and `pet` are
held. An adapter that derives inputs from temperature should let them move;
one that recomputes demand from the cooler air will see less demand in winter,
which adds to the delay but leaves more water to run off, so its winter runoff
can rise slightly at `cool1` or `cool2`. If the model has no snow module,
say so with `zero_stores` in run.json and the probe reads N/A.
