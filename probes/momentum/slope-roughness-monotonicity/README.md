# momentum/slope-roughness-monotonicity

This probe implements accepted proposal #247. It takes one river reach and one
small flood pulse, makes the bed steeper or rougher, and changes nothing else.
The pulse has to speed up or slow down by the amount Manning's equation
requires.

## The physics

For a small pulse on a settled flow `Q0`, the travel speed is the slope of the
steady rating. In a rectangular section of width `B` and normal depth `h`:

```
Q0 = (1/n) B h [B h / (B + 2h)]^(2/3) S^(1/2)
c  = dQ/dA = Q0 / (B h) * [5/3 - 4h / (3 (B + 2h))]
```

A steeper bed makes the flow faster and also shallower, so in a wide channel
`c` grows as `S^(3/10)` and not as `S^(1/2)`. In the same way it falls as
`n^(-3/5)` and not as `1/n`. The criterion uses the exact rectangular form.

The travel time `tau` is the delay between the centroid of the inflow pulse and
that of the outflow pulse. The reach length is the same in all variants, so it
cancels:

```
tau_baseline / tau_steep = c(2.5 S, n) / c(S, n)      1.32 to 1.35 over the sampled reaches
tau_baseline / tau_rough = c(S, 1.6 n) / c(S, n)      0.73 to 0.75
```

## What the neighbouring probes leave open

| Probe | What it constrains | What it leaves open |
| --- | --- | --- |
| `momentum/wave-celerity-bounds` | absolute celerity at three discharges, on slopes of 0.0008-0.002 and roughnesses of 0.028-0.038 | it never changes slope or roughness alone, so a router that is exact inside that range and clipped outside it can pass |
| `momentum/uniform-flow-friction-consistency` | steady discharge and stage satisfy Manning friction | propagation |
| `momentum/routing-lag-consistency` | rainfall-to-runoff lag grows with catchment size | the response of one reach to its bed |
| `momentum/routing-conservation` | the channel store is bounded | timing |

`reference_clamped_geometry` is that clipped router, and it fails here on every
seed tried. With its celerity taken at each base flow, the same rule passes
`wave-celerity-bounds` on all three of that probe's gate seeds. The shipped
fixture is simpler: it takes one celerity from the first row, so it fails there.

The gap runs the other way too. A router that is 15 percent too slow everywhere
passes this probe, because the bias cancels in the ratios.
`wave-celerity-bounds` catches it. The two probes are meant to be read together.

## The case

Each seed draws one rectangular reach: width 20-40 m, length 50-70 km, slope
0.0005-0.001, Manning n 0.025-0.040 and base flow 12-28 m3/s. After 20 days of
spinup at base flow, a 7-day window is scored. It holds one Gaussian pulse of 10
percent of the base flow, with a standard deviation of 4 h. There is no rain,
and `q_in` is the only source of water.

| Variant | `slope` | `manning_n` |
| --- | --- | --- |
| `baseline` | S | n |
| `steep` | 2.5 S | n |
| `rough` | S | 1.6 n |

Forcing and every other attribute are byte-identical, and the criteria refuse a
case where they are not. Over the sampled reaches the flow stays subcritical
(Froude number 0.11-0.56) and the Manning travel time is about 6-31 h.

## Criteria

1. `pulse_volume`, on every variant. The outflow has settled within 1 percent of
   the base flow before the pulse, and the volume of the pulse leaves the reach
   to within 5 percent.
2. `slope_roughness_ordering`. `tau_steep < tau_baseline < tau_rough`. A travel
   time of 0.25 h or less fails, because it cannot be a divisor. So does an
   outflow pulse below 1 percent of the inflow pulse: rounding noise alone can
   have that volume, and its centroid means nothing.
3. `slope_roughness_scaling`. Both ratios above match to within 5 percent.

The outflow pulse is measured from the model's own settled outflow, not from the
prescribed base flow. Summed over the window, an allowed offset of 1 percent
would be 1.7 times the pulse volume.

## Tolerance

The limit is the suite's 5 percent rule. The denominators are the pulse volume,
which is prescribed and positive, and the two celerity ratios, which stay inside
the narrow ranges above.

| Model | Seeds | Scaling error |
| --- | ---: | ---: |
| `reference_saint_venant` | 12 | at most 0.003 |
| `reference_clamped_geometry` | 30 | at least 0.108 |
| `reference_fixed_depth_celerity` | 30 | at least 0.174 |
| `reference_fixed_celerity` | 30 | at least 0.336 |
| `reference_inverted_friction` | 30 | at least 0.782 |

The seeds are the three gate seeds plus random ones. Every broken router fails
on every seed.

## Reference models

| Model | What is wrong with it | Caught by |
| --- | --- | --- |
| `reference_saint_venant` | nothing | must pass |
| `reference_fixed_celerity` | 1 m/s whatever the bed | `slope_roughness_ordering` |
| `reference_inverted_friction` | a rougher bed speeds the pulse up | `slope_roughness_ordering` |
| `reference_fixed_depth_celerity` | speed as `S^(1/2) / n`, as if the depth never adjusted | `slope_roughness_scaling` only |
| `reference_clamped_geometry` | exact in a training range, clipped outside it | `slope_roughness_scaling` |
| `reference_pulse_leak` | right speed, loses 10 percent of the pulse | `pulse_volume` only |

`reference_fixed_depth_celerity` is the counterexample that matters most. It
conserves the pulse and gets both directions right, so a test of direction alone
would pass it.

## Why the gate uses `reference_saint_venant` alone

This is the process-missing exception in `docs/writing-a-probe.md`, used as in
`wave-celerity-bounds`. None of the four physical baselines routes a river
inflow, and none has a routing speed that depends on slope or roughness.
`flex_lumped` comes closest, but its channel lag uses a fixed celerity of 1 m/s.
Making it pass would mean writing the Manning `dQ/dA` into it, which is the
formula the criterion uses. All four are N/A (INCOMPATIBLE).

The exception asks for a submitted physical model that has the process and
passes. All three routers in the suite do. Each row is the gate seed that comes
closest to the limit:

| Model | Verdict | Slope ratio error | Roughness ratio error |
| --- | --- | ---: | ---: |
| `wflow_sbm` 1.0.4-ht.6, kinematic wave | PASS | -0.9% | +1.6% |
| `mizuroute` 3.1.1-ht.2, diffusive wave | PASS | -0.9% | +1.5% |
| `rvic` 1.1.1-ht.4, fixed impulse response | PASS | +3.3% | -2.2% |

`rvic` still fails `wave-celerity-bounds`, because its speed does not change with
the discharge. Here the discharge is the same in all variants, and its speed does
follow slope and roughness.

### Why the reach is this long

A constant latency does not cancel in the ratios. `rvic` releases its outflow
about one hour early, which its README documents as upstream's convention, and
its impulse response is sampled once an hour. That hour is an error in the travel
time, and its share shrinks as the reach grows:

| Reach length | `rvic` seeds that pass | Largest error |
| --- | ---: | ---: |
| 40-60 km, as proposed | 28 of 30 | 5.8% |
| 50-70 km, as used | 30 of 30 | 4.2% |

Both rows use the same 30 draws: the three gate seeds, 26 random ones and seed
960007, which the review of this probe had found to miss at 40-60 km.

At 40-60 km the verdict on a router that answers slope and roughness correctly
could depend on the seed. The extra 10 km leaves the broken routers where they
were, because their errors do not depend on the reach length. A router with a
latency well above one hour can still fail.

## Changes from the proposal

- Reaches are 50-70 km instead of 40-60 km, for the reason above.
- Spinup is 20 days instead of 3. `wflow_sbm` starts from an empty channel and
  takes the reach as one cell. With 3 days it had not settled when the pulse
  arrived, which was a fault of the case and not of the model.
- The pulse is measured from the model's settled outflow, as described above.

## Scope

A mild prismatic rectangular reach, a small pulse, no backwater and no lateral
inflow. Passing says nothing about absolute speed, attenuation or natural
channels.

## Reproduction

```sh
ht validate
ht gate --probe momentum/slope-roughness-monotonicity
pytest -q tests/test_slope_roughness.py
```
