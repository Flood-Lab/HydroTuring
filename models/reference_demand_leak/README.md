# reference_demand_leak

Synthetic negative control for `mass/evaporative-demand-response`.

It is the conserving bucket of `reference_bucket` with one deliberate fault:
every step it adds `0.2 * pet` of evaporation without removing that water
from soil, canopy, snow or runoff. The paired demand response therefore looks
present and directionally right, while `R = delta evspsbl + delta mrro -
delta gwex + delta stores` equals the water it created. The criterion must
fail it on the `residual` check.

It is not a physical model and is not archived in `models/result.csv`.
