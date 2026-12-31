# `mass/snow-threshold-response`

## Physics

In temperate maritime and montane catchments, a large fraction of winter
precipitation falls within a few degrees of freezing (Jennings et al., 2018).
Changing the declared rain-snow partitioning temperature
(`static.snow_threshold_degC`) under byte-identical meteorological forcing
(`pr`, `tas`, `pet`) reassigns precipitation in the mixed-phase band
`(t_low, t_high)` from rainfall to snowfall without altering total atmospheric
water input:

1. **Paired whole-record mass conservation:**
   $$R_{\text{paired}} = \Delta\sum \text{evspsbl} + \Delta\sum \text{mrro} - \Delta\sum \text{gwex} + \Delta(\Delta S_{\text{reported}}) = 0$$
   bounded by $|R_{\text{paired}}| \le \max(0.05 \cdot W_{\text{moved}}, 1.0\text{ mm})$,
   where $W_{\text{moved}}$ is the largest seasonal/annual water transfer driven
   by the threshold change.
2. **Winter runoff suppression:** withholding mixed-band precipitation as snow
   reduces cumulative Nov–Mar runoff by at least 5%.
3. **Snowpack accumulation:** mean annual peak `snw` increases by at least 20%
   of the mean annual winter precipitation falling strictly inside `(t_low, t_high)`.
4. **Runoff timing delay and spring melt release:** the mean water-year runoff
   centre of timing (Stewart et al., 2005) shifts later by at least 5.0 days,
   and cumulative Apr–Jul spring runoff recovers at least 30% of the withheld
   winter runoff.
5. **No external exchange escape:** $|\Delta\sum \text{gwex}|$ must stay within
   the paired budget allowance rather than exporting/importing the shifted mass.

## Scope and denominators

The forcing has one spinup year and five scored years. The paired budget
uses all scored days, including the two partial water years. The seasonal
checks use only the four complete October–September years. Dates in the
generator label successive days; the seasons follow the suite's 365-row
year, not leap-year calendar boundaries.

For the budget scale, take the maximum absolute change in winter runoff,
spring runoff, total runoff, total evaporation, or the sum of annual peak
snow storage. The last quantity is a scale, not a flux in the budget.
Normalizing by all precipitation would dilute losses in the water actually
moved. Use the same 5% relative allowance as catchment closure with a
1 mm absolute floor. Winter runoff in the low run must be positive. Spring
gain is divided by the larger of 1 mm and the winter drop. A zero or reversed
drop therefore cannot pass by a sign cancellation. Each pair must report the
same stores and agree on whether it reports groundwater exchange.

These response minima are separation tests for this generated climate, not
universal bounds for real catchments. The reference bucket uses the same
threshold for partitioning and melt. A model with a separate melt threshold
can respond differently. Passing this probe does not establish absolute
closure: an identical leak in both variants cancels. Use the catchment
closure probe for that question.

## Discrimination

On the five gate seeds the bucket delays runoff by 24.49–34.28 days.
Winter runoff drops by 57.2–72.9%, and spring gain recovers 94.2–102.1%
of that drop. The spring fraction need not equal one: the two seasons
exclude August–October and evaporation can change. The paired residual
stays below 2e-12 mm in magnitude.

Each control below fails on all five seeds. The named check is the largest
normalized violation, not necessarily the only one.

| Control (prefix `reference_snow_threshold_`) | Leading check | What distinguishes it |
| --- | --- | --- |
| `blind` | `winter_runoff_drop` | Winter runoff does not change. |
| `inverted` | `spring_release` | Spring flow falls rather than rises. |
| `leaky` | `paired_budget` | Spring recovery exceeds 30%, yet at least 599 mm is missing. |
| `soil_park` | `peak_snw_gain` | Runoff timing matches the bucket but reported snow stays zero. |
| `gwex_escape` | `gwex_escape` | The budget closes, but exchange exceeds 19 times the allowance. |

## Running locally

```bash
ht validate
ht gate --probe mass/snow-threshold-response
pytest -q tests/test_snow_threshold_response.py
```
