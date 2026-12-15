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
| `cooling_response` | the runoff centre of timing, averaged over the water years, never moves earlier along the ladder (0.5 day tolerance), and no water year under a cooler variant comes more than 2 days earlier than the control; at `cool2` the timing moves at least a day later and November to March runoff falls by at least 1%; where `snw` is reported, no season's peak shrinks (1 mm) and the last day with snow on the ground never comes earlier (1 day) |
| `non_degenerate` | runoff varies with the weather, so a constant cannot pass |

The tolerances come from running the two physical references on 47 seeds
beyond the gate's (and, on the five-year record, 30 more): between neighbouring rungs a single water year can wobble
by a day or so (a little more snow can melt in one pulse rather than two), and
in the driest winters the bucket's winter runoff falls by only 2%. On every
seed both pass, the smallest timing shift at `cool2` being 2.4 days (4.7 on
the five-year record); the
temperature-blind references move by exactly nothing.

Only runoff is required, plus consuming `tas`, so a model that reports
streamflow and nothing else is scored on the timing. A model that declares
it has no snow store (`snw` under `zero_stores`, or a note in run.json saying
so) is N/A: cooling winters does not have to move its runoff. Snow that is
merely zero is not a declaration, because a model with a snow module that
never builds any snow in this climate is exactly what the probe looks for.

## Baselines

On the gate seeds:

| Model | Timing shift at `cool2` | Winter runoff at `cool2` | Verdict |
| --- | --- | --- | --- |
| `reference_bucket` | +13.5 d | -44% | pass |
| `sacsma_snow17` | +17.6 d | -48% | pass |
| `reference_climatology` | 0.0 d | 0% | fail |
| `reference_streamflow_only` | 0.0 d | 0% | fail |
| `reference_snowless` | 0.0 d | 0% | fail |

`flex_lumped` and `flex_topo` declare that they have no snow module and are
N/A. Off the gate, `reference_snow_bypass` and `reference_calendar` pass
(their snow is driven by the air), and `reference_sublimating` fails because
in one water year its runoff moves earlier as the winter cools.

## Adapting a model to this probe

The probe changes `tas` only, and only in the cold season; `pr` and `pet` are
held. An adapter that derives inputs from temperature should let them move;
one that recomputes demand from the cooler air will see slightly less demand
in winter, which only adds to the delay. If the model has no snow module,
say so with `zero_stores` in run.json and the probe reads N/A.
