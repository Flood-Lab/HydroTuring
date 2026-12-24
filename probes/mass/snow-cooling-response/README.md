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
passes every snow probe there is. This one cools the winters a degree at a
time and asks for the response the physics requires.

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
| `cooling_response` | the runoff centre of timing, averaged over the water years, never moves earlier along the ladder (0.5 day tolerance); at `cool2` the timing moves at least a day later and November to March runoff falls by at least 1%; where `snw` is reported, no season's peak shrinks (1 mm) and the last day with snow on the ground never comes earlier (1 day) |
| `non_degenerate` | runoff varies with the weather, so a constant cannot pass |

Only the mean over the water years is held to the ladder, not each year. In
a dry year a later melt can lose part of the spring peak to evaporation while
the autumn runoff stays put, so that year's centre moves earlier although the
snow behaves correctly. SAC-SMA does this on 4 of 595 fresh seeds, by up to
7 days, and CWatM on every gate seed, by up to 9 days, while both move later on
average. The three temperature-blind references fail the two floors on their
own, moving by exactly nothing, so a per-year check would catch nothing more.
In the driest winters the bucket's winter runoff falls by only 2%, which sets
the 1% floor.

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

| Model | Timing shift at `cool2` | Winter runoff at `cool2` | Verdict |
| --- | --- | --- | --- |
| `reference_bucket` | +6.1 to +13.5 d | -15% to -44% | pass |
| `sacsma_snow17` | +10.2 to +17.6 d | -48% to -60% | pass |
| `reference_climatology` | 0.0 d | 0% | fail |
| `reference_streamflow_only` | 0.0 d | 0% | fail |
| `reference_snowless` | 0.0 d | 0% | fail |

`flex_lumped` and `flex_topo` declare that they have no snow module and are
N/A. Off the gate, `reference_snow_bypass`, `reference_calendar` and
`reference_sublimating` pass, because their snow is driven by the air.

Over 100 further seeds (900001 to 900100) all three pass on every one: the
timing shift at `cool2` ranges from 4.3 to 13.6 days for `reference_bucket`,
6.2 to 21.0 for `sacsma_snow17` and 1.1 to 9.8 for `reference_sublimating`.

## Adapting a model to this probe

The probe changes `tas` only, and only in the cold season; `pr` and `pet` are
held. An adapter that derives inputs from temperature should let them move;
one that recomputes demand from the cooler air will see slightly less demand
in winter, which only adds to the delay. If the model has no snow module,
say so with `zero_stores` in run.json and the probe reads N/A.
