# momentum/passive-reach-attenuation

This probe implements accepted proposal #248. One flood enters a river reach
that adds no water. The outlet peak may not be higher than the inlet peak, the
outflow may not fall below the base flow, and a longer reach may not deliver a
higher peak than a shorter one.

## The physics

With inertia neglected, continuity and momentum in a rectangular reach combine
into the diffusive wave equation:

```
dQ/dt + c(Q) dQ/dx = D(Q) d2Q/dx2,      c = dQ/dA,   D = Q / (2 B S) >= 0
```

This equation obeys a maximum principle: starting from a settled base flow, the
outflow stays between the lowest and the highest inflow. The kinematic wave is
the limit `D = 0`, where the peak moves downstream unchanged. Pure translation
therefore passes. The probe does not ask how much a flood should attenuate.

The full Saint-Venant equations carry no such theorem. That they respect the
bounds in the sampled reaches is measured, not assumed; see Tolerance.

## What the neighbouring probes leave open

| Probe | What it constrains | What it leaves open |
| --- | --- | --- |
| `momentum/wave-celerity-bounds` | propagation speed, from the centroids of 5 percent pulses | peak and dip, which do not move a centroid |
| `momentum/routing-conservation` | the channel store is non-negative and bounded | the shape of the outflow |
| `mass/routing-network-closure` | mass closes in each reach and at the junction | an outflow that conserves mass and has a false peak |
| `mass/response-nonnegativity` | added rain never lowers runoff | a prescribed river inflow, and any overshoot of the peak |

`reference_single_step_muskingum` shows the gap: its outflow drops as the flood
arrives. With its celerity taken at each base flow, the same scheme passes
`wave-celerity-bounds` on all three of that probe's gate seeds. The shipped
fixture is simpler: it takes one celerity from the first row, so it fails there.

The gap runs the other way too. `reference_fixed_celerity` moves every flood at
1 m/s and passes this probe. `wave-celerity-bounds` catches it.

## The case

Each seed draws one rectangular reach: width 60-90 m, slope 0.0008-0.002 and
Manning n 0.028-0.038. The two variants, `short` (4 km) and `long` (20 km),
differ in `reach_length_m` alone. The criteria refuse a case where anything else
differs.

After 20 days of spinup at a base flow of 8-14 m3/s, a 6-day window is scored.
It opens with one settled day, then one triangular flood of 20-45 m3/s that
rises in 4-8 h and recedes in twice that. There is no rain, and `q_in` is the
only source of water.

## Criteria

`Qb` is the prescribed base flow and `A` the prescribed flood amplitude. Neither
is read from the model.

| Criterion | Requires | Limit |
| --- | --- | ---: |
| `flood_volume`, each reach | the outflow settles within 1 percent of `Qb`, and the whole flood comes out | 5% |
| `flood_peak_growth`, each reach | `(max Q_out - Qb) / A - 1` | 5% |
| `flood_dip`, each reach | `(Qb - min Q_out) / A` | 7% |
| `flood_peak_length_order` | `(max Q_out,long - max Q_out,short) / A` | 5% |

`flood_volume` is what catches a router that never responds, which would satisfy
the other three. It measures the flood from the model's own settled outflow.
Summed over the window, an allowed offset of 1 percent of `Qb` could reach 17
percent of the smallest flood volume.

## Tolerance

The denominators are the prescribed amplitude, 20-45 m3/s, and the prescribed
flood volume. Neither can approach zero.

Three limits are the suite's 5 percent rule. The length ordering needs one
because hourly means clip a sharp peak by an amount that depends on where it
falls within the hour, which alone moved it by up to 0.027 in standalone
routers.

`flood_dip` is wider, by measurement. A Muskingum-Cunge scheme dips a little even
when its sub-reaches are resolved. Over 20 000 draws of the sampled reaches, from
a standalone script that imports nothing from HydroTuring:

| Muskingum-Cunge | Smallest dip | Largest dip |
| --- | ---: | ---: |
| sub-reaches of about 1 h of travel | 0.000 | 0.0461 |
| sub-reaches of about 0.5 h | 0.006 | 0.0504 |
| sub-reaches of about 0.25 h | 0.007 | 0.0405 |
| whole reach as one step (broken) | 0.0912 | 0.364 |

At 5 percent a properly resolved scheme would fail about one seed in 5000. The
limit of 7 percent is 1.4 times the worst resolved case and 1.3 times below the
mildest broken one.

`reference_saint_venant` passes on the 5 gate seeds and 15 random ones. It does
not dip, and its outlet peak stays at least 2 percent of `A` below the inlet
peak. Each broken router fails on all 50 seeds tried.

## Reference models

| Model | What is wrong with it | Caught by |
| --- | --- | --- |
| `reference_saint_venant` | nothing | must pass |
| `reference_single_step_muskingum` | takes the whole reach as one step | `flood_dip` only |
| `reference_sharpening_router` | adds a derivative term to its hydrograph | `flood_peak_growth` |
| `reference_inverse_attenuation` | uses the reach length backwards | `flood_peak_length_order` only |
| `reference_frozen_router` | returns the base flow whatever arrives | `flood_volume` only |

The first broken router is a common mistake rather than an invented one. The
first Muskingum coefficient is

```
C0 = (dt - 2 K X) / (2 K (1 - X) + dt)
```

and it is negative when `dt < 2 K X`. The outflow then falls when the inflow
starts to rise, although volume is conserved.

## Why the gate uses `reference_saint_venant` alone

This is the process-missing exception in `docs/writing-a-probe.md`, used as in
`wave-celerity-bounds`. None of the four physical baselines routes a river
inflow through a reach, so all four are N/A (INCOMPATIBLE). Adding a reach to one
of them would invent the process rather than expose it.

The exception asks for a submitted physical model that has the process and
passes. `wflow_sbm` is that evidence. Each figure below is from the gate seed
that comes closest to the limit, or goes furthest past it:

| Model | Verdict | Flood volume out | Peak growth, larger of the two reaches | Long over short peak |
| --- | --- | ---: | ---: | ---: |
| `wflow_sbm` 1.0.4-ht.6, kinematic wave | PASS | 100.0% | -6.7% | -23.2% |
| `rvic` 1.1.1-ht.4, fixed impulse response | PASS | 100.0% | -0.6% | -0.7% |
| `mizuroute` 3.1.1-ht.2, diffusive wave | FAIL, `flood_volume` | 109.6% | -6.3% | -9.3% |

None of the three dips. The archived rows in `models/result.csv` quote other
seeds for the criteria a model passes, because the harness reports the largest
absolute value there, and these values are negative.

### What the `mizuroute` failure means

The failure is for a 20 km reach given to mizuRoute as one segment, which is how
`models/mizuroute/ht_adapter.py` writes it. More water then leaves the long reach
during the scored window than entered it, by 1.8 to 9.6 percent on the five gate
seeds. One seed, 837928260, exceeds the limit.

**Segment length decides the verdict.** In the review of this probe
([#269](https://github.com/Flood-Lab/HydroTuring/pull/269)), Skyan1002 ran the
same unmodified executable and changed only the number of equal segments:

| 20 km reach | Volume out, 5 gate seeds | Volume out, 60 fresh seeds | Seeds over the limit |
| --- | ---: | ---: | ---: |
| 1 segment (the adapter) | 101.8 to 109.6% | 101.7 to 109.7% | 1 of 5, 21 of 60 |
| 5 segments of 4 km | 100.1 to 100.9% | 100.0 to 100.8% | 0 of 5, 0 of 60 |

**The verdict also depends on the seeds.** With 21 of 60 fresh seeds over the
limit, an ordinary run on five fresh seeds would pass about one time in nine. The
gate seeds are fixed, so the archived verdict does not move.

**mizuRoute's own budget closes.** It updates the reach storage as inflow minus
outflow, and the extra water comes out of that storage. What fails is that the
reach does not return to its initial storage, although the discharge is the same
steady value before and after the flood.

The diffusive scheme in `dfw_route.f90` solves
`dQ/dt + ck dQ/dx = dk d2Q/dx2` with one `ck` and one `dk` for the whole segment,
recomputed from the discharge at every step. A separate rewrite of that solver
reproduces the surplus on all five gate seeds to within 0.0001. With `ck` held at
its base-flow value the error is at most 0.14 percent, and with `dk` held as well
it is zero. So the surplus needs both a changing `ck` and a long segment. mizuRoute's
Lagrangian kinematic scheme, on the same one-segment input, returns 99.1 to 100.0
percent.

This covers one idealised 20 km reach at an hourly step. It says nothing about
mizuRoute on a real network.

## Changes from the proposal

- `flood_dip` is limited to 7 percent instead of 5, for the reason above.
- The flood volume is measured from the model's settled outflow instead of the
  prescribed base flow.

## Scope

A mild prismatic reach with no lateral inflow, backwater, tide or gate.

## Reproduction

```sh
ht validate
ht gate --probe momentum/passive-reach-attenuation
pytest -q tests/test_flood_attenuation.py
```
