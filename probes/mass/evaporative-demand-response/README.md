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

Four checks:

1. `max(0, -Delta evspsbl) / Delta pet <= 0.05` — higher demand may not lower
   evaporation.
2. `max(0, Delta mrro) / Delta pet <= 0.05` — higher demand may not raise
   runoff.
3. `abs(R) <= max(0.05 * max(abs(Delta evspsbl), abs(Delta mrro)), 1 mm)` —
   the paired budget must account for the response. The allowance scales
   with the water the demand change actually moved, with a 1 mm floor.
4. `Delta evspsbl / Delta pet >= 0.10` — the response must exist. `Delta pet`
   is prescribed by the generator and is not model-chosen.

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

The 0.10 response floor clears all four physical references, whose worst
response is `reference_bucket` at 0.139. A demand-blind model sits two orders
of magnitude below it.

## Baselines and controls

`must_pass`: `reference_bucket`, `flex_lumped`, `flex_topo`, `sacsma_snow17`
— all subprocess references, so the gate does not need Docker.

`must_fail`:

- `reference_thirsty` — evaporates a fixed share of its soil store and never
  reads `pet`; the two runs are identical, so it fails the response floor.
- `reference_demand_leak` — adds extra evaporation proportional to demand
  without taking that water from any store; it fails the paired residual.

`tests/test_evaporative_demand.py` also covers a synthetic conserving pair
with a declared `gwex`, and the wrong-direction runoff and evaporation cases
that the gate's two controls do not exercise.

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
  and closes the budget but has the wrong magnitude beyond the 0.10 floor is
  not rejected; the probe scores allocation, not a full calibration.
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
