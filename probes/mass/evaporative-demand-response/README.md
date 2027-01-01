# mass/evaporative-demand-response

The same three years of weather twice: identical rain and air temperature,
with potential evaporation at half and at twice its drawn value. Higher
atmospheric demand must move more water to the atmosphere, not create it or
send it the wrong way.

## The paired budget

Let `Delta X = X(demand_high) - X(demand_low)` over the scored record, with
fluxes integrated to depths in mm:

```
R = Delta evspsbl + Delta mrro - Delta gwex
    + Delta(mrso + snw + canopy + gw + channel)        [mm]
```

`gwex` is positive into the catchment, so it is subtracted.
`reported_states` counts every store a model actually reports. The only
forcing column that differs between the two runs is `pet`; `pr` and `tas`
must be byte-identical.

Five checks:

1. `max(0, -Delta evspsbl) / Delta pet <= 0.05` — higher demand may not lower
   evaporation.
2. `max(0, Delta mrro) / Delta pet <= 0.05` — higher demand may not raise
   runoff.
2a. `max(0, Delta mrro) <= 0.5 * max(0, Delta evspsbl - max(0, Delta gwex_import))` — runoff may not rise by more than half the net evaporation gain, in addition to the 5% `Delta pet` limit.
3. `abs(R) <= max(0.05 * max(abs(Delta evspsbl - max(0, Delta gwex_import)), abs(Delta mrro)), 1 mm)` —
   the paired budget must account for the response. The allowance scales
   with the water the demand change actually moved, with a 1 mm floor.
4. `(Delta evspsbl - max(0, Delta gwex_import)) / Delta pet >= 0.015` — the
   catchment evaporation response must exist, after subtracting any extra
   positive imported `gwex` (`sum(max(0, gwex_high)) - sum(max(0, gwex_low))`).
   `Delta pet` is prescribed by the generator and is not model-chosen.

## Measured on the gate seeds

Seeds `71161184, 578113298, 1085065412`:

| model | Delta pet mm | Delta evspsbl mm | Delta mrro mm | R mm | allowance mm | response | verdict |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `reference_bucket` | 4531.4 | +630.9 | -654.5 | 0.0 | 32.72 | 0.139 | PASS |
| `flex_lumped` | 4527.7 | +926.7 | -953.1 | -0.0 | 47.65 | 0.205 | PASS |
| `flex_topo` | 4478.7 | +821.8 | -840.5 | 0.0 | 42.02 | 0.183 | PASS |
| `sacsma_snow17` | 4531.4 | +849.0 | -864.8 | 0.0 | 43.24 | 0.187 | PASS |
| `reference_thirsty` | 4531.4 | +5.3 | -11.4 | 0.0 | 1.0 | 0.001 | FAIL `evaporation_response` |
| `reference_demand_leak` | 4531.4 | +1537.2 | -654.5 | +906.3 | 76.9 | 0.339 | FAIL `residual` |

The 1.5 percent (`0.015`) response floor separates physical models whose
evaporation responds weakly to demand — across ten fresh seeds (`960000`–`960009`),
`vic` passes 10/10 at 2.8–5.2 percent, `simhyd` passes 10/10 at 4.9–10.6 percent,
`summa` passes 10/10 at 5.3–9.2 percent, and `hbvec_raven` passes 10/10 at
7.2–13.8 percent, alongside the four reference baselines at 10.9–32.6 percent
across 60 fresh seeds (`960000`–`960059`) — from the demand-blind control
`reference_thirsty` (0.02–0.33 percent across 60 fresh seeds, roughly five times
below the floor). Subtracting extra positive `gwex` prevents a demand-blind model
from passing the floor by importing water to fund extra evaporation.

## Baselines and controls

`must_pass`: `reference_bucket`, `flex_lumped`, `flex_topo`, `sacsma_snow17`
— all subprocess references, so the gate does not need Docker.

`must_fail`:

- `reference_thirsty` — its soil evaporation evaporates a fixed share of the soil store and ignores `pet`; its canopy evaporation still reads `pet`, so the two runs differ slightly, but it fails the response floor.
- `reference_demand_leak` — adds extra evaporation proportional to demand
  without taking that water from any store; it fails the paired residual.

`tests/test_evaporative_demand.py` also covers a synthetic conserving pair
with a declared `gwex`, the demand-blind `gwex`-import attack, non-finite
guard checks, and the wrong-direction runoff and evaporation cases that the
gate's two controls do not exercise.

## Why this is not another existing probe

- `energy/pet-consistency` checks absolute ET/PET ratios and wet-versus-dry
  regimes in a single run. It never compares identical weather at two demand
  levels and does not ask where the difference went.
- `mass/warming-response` changes temperature and potential evaporation
  together. This probe holds temperature identical and varies only `pet`, so a
  model that derives its own demand from temperature cannot hide behind the
  temperature response; and the paired residual is scored explicitly.
- `mass/precipitation-counterfactual` changes rain, not demand.
- `mass/rain-demand-timing` varies the timing of rain against a demand; this
  varies the magnitude of demand.

## What this probe does not catch

- A model whose internal evaporation response to `pet` is directionally right
  and closes the budget but has the wrong magnitude beyond the 1.5 percent
  floor is not rejected; the probe scores allocation, not a full calibration.
- A model that ignores `pet` and instead derives demand from `tas` is caught
  here even though it may pass `mass/warming-response`.
- The generator fixes the pair at half and twice the drawn demand; a model
  that only works outside that range is out of scope.

## Reproducing

```bash
ht run --model reference_bucket --probe mass/evaporative-demand-response
ht run --model reference_demand_leak --probe mass/evaporative-demand-response
ht gate --probe mass/evaporative-demand-response
```
