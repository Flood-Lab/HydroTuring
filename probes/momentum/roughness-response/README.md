# momentum/roughness-response

A paired static counterfactual on the declared Manning roughness of one
prismatic rectangular reach. The same weather, geometry, bed elevation and
slope are run twice; only `static.manning_n` differs: `smooth = 0.02` and
`rough = 0.06`. Three long constant-flow plateaus (low, medium, high) let both
ratings settle. For each plateau where **both** variants are steady, the
rougher channel must be deeper at the same steady discharge, and the paired
depth ratio must follow exact rectangular Manning normal depth.

## Checks and denominators

For `d = stage - bed_elevation_m` and reported `Q = dis`, compute the exact
rectangular normal depth `d_pred(Q, n)` from
`Q = (1/n) A R_h^(2/3) slope^(1/2)`, `A = width_m d`,
`R_h = A/(width_m + 2 d)`, and
`r_pred = d_pred(Q_smooth, 0.06) / d_pred(Q_smooth, 0.02)`.

Three paired checks per scored plateau, each with the suite's 5% rule:

1. `abs(Q_rough - Q_smooth)/Q_smooth <= 0.05` — steady discharge agrees.
2. `d_rough >= d_smooth` — the rougher channel is deeper.
3. `abs((d_rough/d_smooth)/r_pred - 1) <= 0.05` — the magnitude of the paired
   depth response matches Manning scaling. The denominator is fixed by case
   geometry and reported discharge; a roughness-blind model gives
   `r_obs = 1` against `r_pred ~ 1.93`, a 48% miss.

A plateau is scored only when **both** variants pass the parent probe's
steadiness tests on the last 90 days: CV of discharge and depth <= 1.5% and
first-to-last-quarter change <= 1%. A failure on any scored plateau fails the
seed even if another plateau was skipped. A pass needs all three plateaus
scored and passing; if no scored plateau fails but one is skipped because
either variant did not settle, the seed is `N/A (INCOMPATIBLE)`, never a pass.
`min_scored_fraction` is 1.0.

## Measured on the gate seeds

Seeds `1161958125, 1668910239, 28378706`, six must-pass references:

| model | verdict | r_obs | r_pred | max ratio error | max Q diff |
| --- | --- | ---: | ---: | ---: | ---: |
| `reference_bucket` | PASS | 1.9332 | 1.9347–1.9366 | 0.18% | 0.00% |
| `flex_lumped` | PASS | 1.9332 | 1.9347–1.9366 | 0.18% | 0.00% |
| `flex_topo` | PASS | 1.9332 | 1.9347–1.9366 | 0.18% | 0.00% |
| `sacsma_snow17` | PASS | 1.9332 | 1.9347–1.9366 | 0.18% | 0.00% |
| `reference_uniform_flow` | PASS | 1.9343–1.9357 | 1.9343–1.9357 | 0.00% | 0.00% |
| `reference_saint_venant` | PASS | 1.9338–1.9346 | 1.9338–1.9346 | 0.00% | 0.00% |
| `reference_fixed_roughness` | FAIL | 1.0000 | 1.9347–1.9366 | 48.3% | 0.00% |
| `reference_clamped_roughness` | FAIL | 1.0000 at 0.02/0.06 | clamped | 26% | 0.00% |

Across all six must-pass models the gate-seed ranges are
`r_obs = 1.9332–1.9366` and `r_pred = 1.9338–1.9366`. On 200 fresh seeds the
six pass every time with largest ratio error 0.27%, and
`reference_fixed_roughness` fails every time by 48%.

## Controls and why this probe is not the absolute friction probe

`reference_fixed_roughness` hard-codes `manning_n = 0.035`. It also fails
`momentum/uniform-flow-friction-consistency` on four of its five gate seeds,
so it does not alone show what pairing adds. `reference_clamped_roughness`
does: it is the exact uniform-flow rating with `manning_n` clipped to
`0.025–0.045`, the range the friction probe samples. It passes the absolute
friction probe on 200 of 200 seeds and fails this paired probe on 200 of 200,
by 26%. This is the learned-rating failure mode that saturates outside its
training range. The two probes are complementary: the friction probe checks
one run's absolute Manning residual; this one changes the declared roughness
and checks the paired response while steady discharge stays fixed.

`momentum/slope-roughness-monotonicity` (#247) and
`momentum/gravity-friction-invariance` (#301) also vary roughness on steady
plateaus, but #247 scores transient `q_in` travel-time ratios and #301 varies
gravity/friction scaling; neither duplicates this absolute Manning ratio.
`reference_fixed_roughness` is the same model as #301's
`reference_roughness_blind`; the first one merged should be reused by the
second.

## What this probe cannot see

- A depth wrong by the same factor in both runs passes. `reference_shallow_rating`
  passes here although the friction probe fails it by 2,400%; so does a model
  that reports half the correct depth. The ratio check is a paired response,
  not an absolute depth calibration.
- Over 40 seeds the detectable boundary for a rating with `manning_n` floored:
  floor 0.0217 passes, 0.0219 fails; for a cap: 0.0553 passes, 0.0550 fails;
  for a constant depth offset: +0.0027 passes, +0.0029 fails.
- A model that does not declare the reach geometry/roughness statics or cannot
  run the daily plateaus is N/A (INCOMPATIBLE); 29 of 32 evaluated models are
  in that position today (28 do not report `stage`, and `shud` does not read
  the reach width/slope/roughness).

## Reproducing

```bash
ht run --model reference_bucket --probe momentum/roughness-response
ht run --model reference_fixed_roughness --probe momentum/roughness-response
ht run --model reference_clamped_roughness --probe momentum/roughness-response
ht gate --probe momentum/roughness-response
```
