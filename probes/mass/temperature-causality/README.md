# mass/temperature-causality

Can a forecast of year two change when only the winters of years three
through six get colder?

## Physics and design

A forward simulation with fixed parameters and initial conditions has the
same history under identical forcing. A melt coefficient derived from the
entire weather record breaks that property. Such a model can conserve water
and release its snow later in cold winters while using information that was
unavailable on the day it simulated.

The [rain test](../causality) changes precipitation. The
[snow cooling test](../snow-cooling-response) starts cooling on the first
scored day. This probe keeps its own copy of the weather equations so the
two experiments can evolve independently. Both runs share 365 days of
spinup **and** the next 365 scored days. Starting on day 731, only the cold
season of the second run is 4 °C cooler. Dates, precipitation, potential
evaporation and catchment properties stay fixed. Each pair covers 2,190 days.

## Criterion

Let `k` be the first scored row where air temperature differs. For each
reported output `X`, measure the peak absolute difference on scored rows
strictly before `k`. Divide by `1e-6 × max(1, max |X_control|)` using only
those same rows. The floor is in the output's units. The tolerance allows
for numerical noise, since identical histories imply equality. Future peaks
cannot inflate the denominator.

Check runoff (`mrro`, mm/day) and, where reported, snow water equivalent
(`snw`, mm) and liquid outflow (`snm`, mm/day). Any ratio over one fails.
A response on day 731 itself is allowed. The criterion reports each ratio
and the largest absolute runoff change from that day onward.

To pass, that later runoff change must exceed 0.01 mm/day. In the five
fixed cases plus seeds 70401–70420 the two physical references both changed
by over 1 mm/day in every pair. The floor is a sensitivity check on this
forcing. A small response alone gives no evidence of anticipation. If both
runs explicitly declare no snow store, report zero snow throughout the
scored record and have insufficient response, the result is N/A. A measured
early change always fails first. Runoff-only models that consume temperature
can be tested without snow diagnostics.

## Controls and limitations

| Model | Expected outcome |
| --- | --- |
| `reference_bucket`, `sacsma_snow17` | Identical history followed by a measurable response |
| `reference_future_snow` | Early response. Its melt factor uses the fraction of days below freezing over the entire record |
| `reference_snowless` | Insufficient response. Zero snow alone cannot establish a structural absence of snow |

A model can still anticipate changes outside this intervention, or respond
at the right time with the wrong sign. The seasonal timing and volume
checks remain separate. Run `ht gate --probe mass/temperature-causality`
to reproduce the five fixed pairs per baseline.
