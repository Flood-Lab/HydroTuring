# IHACRES (MARRMoT m_05_ihacres_7p_1s) under HydroTuring

IHACRES with the catchment moisture deficit module, in the form the MARRMoT toolbox gives it:
`m_05_ihacres_7p_1s` from [wknoben/MARRMoT](https://github.com/wknoben/MARRMoT) v2.1.2 (`a95b925`).
Proposed as [Flood-Lab/HydroTuring#222](https://github.com/Flood-Lab/HydroTuring/issues/222).

MARRMoT's authors distinguish their formulations from the models that inspired them, so this is
not the IHACRES code of Croke and Jakeman, and a result here is about MARRMoT's formulation.

GPL-3.0; the image carries the licence at `/model/LICENSE`.

## What runs

MARRMoT's own MATLAB, unmodified, under GNU Octave 6.4.0 with `optim`, in the same image recipe as
`simhyd`: `ubuntu:22.04` pinned by digest, `octave=6.4.0-2` and `octave-optim=1.6.1-2build1`
pinned by version, the MARRMoT tag checked against its commit at build time. `ihacres_run.m`
instantiates the class, sets `delta_t`, `theta`, `S0`, `solver_opts` and `input_climate`, and calls
`get_output()`. `ht_adapter.py` is the units layer, standard library only. Nothing is
reimplemented.

## What is reported

| Column | Native | Note |
| --- | --- | --- |
| `pr` | the forcing | echoed from the CSV |
| `evspsbl` | `Ea` | mm per step from MARRMoT, turned back into mm/day |
| `mrro` | `Q` = `Qt` | the flow after both unit hydrographs and the pure delay, mm/day |
| `mrso` | `soil_capacity_mm - S1` | `S1` is a moisture deficit (`StoreSigns = -1`): 0 when the soil is full, unbounded as it dries. The contract asks for absolute storage, so the deficit is measured against the case's soil capacity |
| `channel` | content of the three still-to-flow vectors | effective rainfall that has left the soil store but not yet the outlet. Rebuilt each step from MARRMoT's fluxes and unit hydrographs, and checked against the vectors the model holds at the end (see `mass/resolution-invariance` below) |
| `snw`, `canopy` | none | identically zero, named under `zero_stores` in `run.json`: the model has no snow or interception store |

Not reported: `gw` (no groundwater store; slow flow is a unit hydrograph) and `dis` (a runoff
depth, not a routed discharge), both named under `not_reported` in `run.json`, and `gwex` and
`abstr`, which the model has no process for.

## Water balance

At a daily step `P - Ea - Q - d(mrso) - d(channel)` closes to rounding: `dS1 = -P + Ea + u`, and
the routing vectors carry `u` until it leaves as `Qt`. Below a daily step it does not, because
MARRMoT loses part of the routed water (see `mass/resolution-invariance` below). `run.json` records the residual of the
reported columns, MARRMoT's own `check_waterbalance` (meaningful at a daily step), the check of the
rebuilt routing vectors against the model's, the solver statistics, and the smallest and largest
deficit against the capacity.

## The step

The manifest declares PT1D, as the proposal does. Every process is a rate in mm/d against
`delta_t` in days, so the step is handed over as `delta_t` and nothing is rescaled.

## Parameters and initial store

Fixed before evaluation. No calibration exists for the synthetic catchment, so the values are
the midpoints of the ranges `m_05_ihacres_7p_1s.m` declares (`obj.parRanges`), which is what
MARRMoT itself starts from (`MARRMoT_model.calibrate`, `workflow_example_4.m`). The wilting point
and the flow threshold are both deficits in mm, so they are set to the case's soil capacity when
`static.json` gives one, as `simhyd` does with its capacities.

| Parameter | Value | Range | Unit | Meaning | Source |
| --- | --- | --- | --- | --- | --- |
| `lp` | `soil_capacity_mm` | 1 to 2000 | mm | wilting point (deficit) | **static.json**; midpoint 1000.5 if absent |
| `d` | `soil_capacity_mm` | 1 to 2000 | mm | flow threshold (deficit) | **static.json**; midpoint 1000.5 if absent |
| `p` | 5 | 0 to 10 | - | flow response non-linearity | midpoint |
| `alpha` | 0.5 | 0 to 1 | - | fast share of effective rainfall | midpoint |
| `tau_q` | 350.5 | 1 to 700 | d | base of the fast unit hydrograph | midpoint |
| `tau_s` | 350.5 | 1 to 700 | d | base of the slow unit hydrograph | midpoint |
| `tau_d` | 59.5 | 0 to 119 | d | pure delay | midpoint |

`tau_q` and `tau_s` are not IHACRES time constants. MARRMoT's `uh_5_half` spreads `exp(-x)` on
[0, 7] over the base, so the e-folding time is the base over 7: 50 days for both flows at the
midpoints. That is typical for IHACRES slow flow (10 to 350 days) and far slower than its quick
flow (0.5 to 10 days), and the 59.5-day pure delay is longer than any routing delay IHACRES is
usually given. The evaluation below also runs the same model with quick flow at a 2-day e-folding
time (base 14) and no delay.

The deficit starts at 0 (a full soil), the routing vectors empty. Solver settings are
`workflow_example_1.m`'s defaults; `rand` and `randn` are seeded from the request.

## Evaluation

Gate seeds, all 47 probes, as packaged: **3 PASS, 21 FAIL, 23 N/A** (20 INCOMPLETE, 3
INCOMPATIBLE). The default window applies. The same suite with only the routing changed (quick flow
at a 2-day e-folding time, no pure delay; see "Routing" below): **14 PASS, 10 FAIL, 23 N/A**.

| Probe | As packaged | Routing changed | Mechanism |
| --- | --- | --- | --- |
| `energy/pet-consistency` | FAIL `non_degenerate` | PASS | routing |
| `mass/antecedent-monotonicity` | FAIL `antecedent_monotonicity`, `non_degenerate` | FAIL `antecedent_monotonicity` | deficit |
| `mass/area-invariance` | FAIL `non_degenerate` | PASS | routing |
| `mass/catchment-closure` | FAIL `non_degenerate` | PASS | routing; the budget closes in both |
| `mass/causality` | FAIL `non_degenerate` | PASS | routing |
| `mass/dry-down` | FAIL `dry_down` | FAIL `dry_down` | delayed release |
| `mass/evaporative-demand-response` | PASS | PASS | |
| `mass/extreme-event-closure` | FAIL `state_bounds`, `non_degenerate` | FAIL `state_bounds` | deficit |
| `mass/extreme-rain` | FAIL `non_degenerate` | PASS | routing |
| `mass/human-abstraction` | FAIL `human_abstraction`, `state_bounds` | FAIL `human_abstraction`, `state_bounds` | no withdrawal term; deficit |
| `mass/multi-decadal-drift` | FAIL `non_degenerate` | PASS | routing |
| `mass/phase-counterfactual` | FAIL `non_degenerate` | PASS | routing |
| `mass/precipitation-counterfactual` | FAIL `state_bounds` | FAIL `state_bounds` | deficit |
| `mass/rain-demand-timing` | PASS | PASS | |
| `mass/resolution-invariance` | FAIL `non_degenerate` | FAIL `resolution_invariance` | MARRMoT loses routed water below a day |
| `mass/response-nonnegativity` | FAIL `non_degenerate` | PASS | routing |
| `mass/runoff-bounds` | FAIL `non_degenerate` | PASS | routing |
| `mass/soil-capacity-response` | FAIL `soil_capacity_response` | FAIL `soil_capacity_response` | soil uptake |
| `mass/spinup-cycle-invariance` | FAIL `state_bounds`, `non_degenerate` | FAIL `state_bounds` | deficit |
| `mass/steady-state` | PASS | PASS | |
| `mass/time-origin-invariance` | FAIL `non_degenerate` | PASS | routing |
| `mass/ungauged-basin-closure` | FAIL `state_bounds`, `non_degenerate` | FAIL `state_bounds` | deficit |
| `mass/warming-response` | FAIL `non_degenerate` | PASS | routing |
| `momentum/routing-conservation` | FAIL `routing_conservation`, `non_degenerate` | FAIL `routing_conservation` | slow flow held as `channel` |

N/A in both: 20 INCOMPLETE (outputs the model does not have, such as `gwex`, `snm`, `dis`, `stage`
and the groundwater-exchange components) and 3 INCOMPATIBLE (`mass/interception-response` and
`momentum/routing-lag-consistency`, which need static inputs the model does not consume, and
`mass/snow-cooling-response`, which needs `tas`).

Every mechanism below was checked on the harness's own cases, against MARRMoT's fluxes or the
model's stores. The flux functions are MARRMoT's. The parameter values are this package's, and
some verdicts depend on them (see Caveats).

### Routing: `non_degenerate` on 17 probes

With the bases at their midpoints, both flows recede with a 50-day e-folding time and everything
then waits 59.5 days in the pure delay, so runoff hardly follows rain (`r` between -0.31 and 0.00
against a floor of 0.05) and on the 30-day windows is nearly or exactly constant. This is a
finding about the parameters, not the model: with quick flow at a 2-day e-folding time (base 14)
and no delay, everything else unchanged, `non_degenerate` passes on every probe, runoff is 0.42 of
the rain over ten years, and evaporation follows demand (1.00 of potential on wet soil, 0.42 on
dry).

### The deficit leaves the soil: `state_bounds` on five probes, `antecedent-monotonicity`

Two flux functions decide this, and both are MARRMoT's own.

- `saturation_5` makes effective rainfall `u = (1 - min(1, (S1/d)^p)) P`, so the soil takes up only
  `(S1/d)^p` of each storm. With `p = 5`, a soil at half the flow threshold keeps 3% of the rain
  and passes 97% on to the routing. The deficit therefore barely refills until it is close to `d`.
- `evap_12` gives `Ea = min(1, exp(2 (1 - S1/lp))) Ep`: full potential evaporation until the
  deficit reaches the wilting point, then an exponential decay that never reaches zero. Past `d`
  all rain goes to the soil, and under steady rain the deficit grows until evaporation falls to the
  rain rate, at `S1 = lp (1 + ln(Ep/P) / 2)`: 1.69 times `lp` for `Ep` 4 and `P` 1 mm/d. Without
  rain it grows without limit.

With `lp` and `d` at the soil capacity, dry seasons take the deficit past the capacity the case
declares, so `mrso = soil_capacity_mm - S1` goes negative: down to -227 mm against a capacity of
320 mm on `extreme-event-closure`, and to -310 mm against 679 mm on `ungauged-basin-closure`. The
deficit is unbounded by design in IHACRES; the probes ask whether it stays inside the soil the case
declares, and here it does not.

The same threshold fails `antecedent-monotonicity`. On two of three seeds the wetter catchment
still ends its wet month 69 and 58 mm past `d`, the 60 mm storm does not bring it back, and neither
catchment makes any effective rainfall: both run off the same 0.87 and 2.36 mm. On the third seed
the storm crosses the threshold and the wetter catchment runs off 14.2 mm more.

### `mass/soil-capacity-response`: deeper soil starts the dry season little wetter

The probe wants a 320 mm soil to enter its three dry spells holding at least 26.4 mm more in total
than a 100 mm one. On the five gate seeds the surplus is 15.3, -1.7, 4.2, -51.8 and 61.0 mm, so
four fail. The cause is the `(S1/d)^5` uptake above: each soil passes on most of the rain until its
deficit nears its own `d`, so both reach the dry spell with `mrso` close to zero. The deeper soil
does evaporate 388 to 436 mm more over the three years, by running further past its capacity.

These numbers come from solving the two flux functions above on the probe's forcing, and they match
the reported -51.77 mm on the worst seed. With `p = 1` instead of 5 the surplus is 79 to 205 mm on
all five seeds.

### `mass/resolution-invariance`: MARRMoT loses routed water below a day

`MARRMoT_model.run` stores each step's fluxes as depths (`obj.fluxes(t,:) = f * obj.delta_t`). The
model's `step()` passes those depths to `update_uh`, so the still-to-flow vectors hold depths,
while `route()` returns `uh(1,1) * flux_in + uh(2,1)` and `model_fun` treats the result as a rate,
which `run` multiplies by `delta_t` again. At `delta_t = 1` the two agree. At an hourly step the
delayed part of the flow is scaled down 24 times when it leaves, and the rest never leaves.
Reported upstream as [wknoben/MARRMoT#65](https://github.com/wknoben/MARRMoT/issues/65).

With the routing changed, `mrro` moves by 69.9% of the rain between PT1H and PT1D. On the first
gate seed's whole 40-day case the daily run returns 204.4 mm of runoff and closes to 2e-13 mm; the
hourly run returns 11.6 mm and loses 192.0 mm of 305.4 mm of rain, while evaporation, the deficit
and the channel agree with the daily run to within 1.1 mm. With `route` changed to divide the
carried depth by `delta_t` (a diagnostic copy, not the packaged model), the hourly run returns
203.6 mm and closes, and the shift between the steps falls to 0.3% of the rain. So the failure is
the toolbox's routing arithmetic, and IHACRES itself is close to step-independent here. As
packaged, runoff on the 30-day window is zero at both steps (the deficit is past `d`), so the probe
cannot see the loss and fails on `non_degenerate` instead.

The adapter does not hide this. `channel` is the content of MARRMoT's three vectors, rebuilt step
by step from the model's per-step fluxes and unit hydrographs and checked against the vectors the
model holds after the last step (`MARRMOT_UH_CONTENT` in the Octave output; the run stops if they
disagree). A first version reported cumulative `u` minus cumulative `Qt`, which booked the lost
water as storage and showed a closed budget at the hourly step.

### `mass/dry-down`: rain released after the probe's lag

As packaged, the 59.5-day pure delay releases rain that fell before the dry spell: on the worst
seed, 31 mm from late December reaches the outlet in the seventh week, and weekly runoff rises
188%.

With no delay, runoff still rises by 2.3% between two weeks. The rises come one slow-flow base
(350 days) after each storm. `uh_5_half` puts the whole tail of `exp(-x)` beyond 7 into the
hydrograph's last ordinate, so for a base of 350.5 days the last ordinate is 9.2e-4 against
1.9e-5 for the one before it, and every storm comes back as a small pulse 351 days later: 19 mm of
slow flow from a 38.6 mm storm returns 0.018 mm/day, against a measured rise of 0.017.

### `momentum/routing-conservation`: slow flow held as `channel`

The slow path is a unit hydrograph, so its water is `channel`, as AGENTS.md asks. With a 50-day
e-folding time it holds more than a 15-day hydrograph could: 31.0 mm against an allowance of 18.0 mm
with the routing changed, 169.2 mm against 17.2 mm as packaged.

### `mass/human-abstraction`: no withdrawal term

The model never reads `abstr`, so all 380 mm of the prescribed withdrawal is missing from the budget.

## Caveats

- Mid-range parameters are not a calibration. The routing in particular is not a typical IHACRES
  routing at the midpoints, and the comparison above shows it decides 11 of the 21 failures. The
  wilting point and flow threshold at the soil capacity decide how far the deficit runs past it.
- Several verdicts depend on `lp` being set to the soil capacity. With the routing changed and `lp`
  at half the capacity, `antecedent-monotonicity`, `dry-down`, `precipitation-counterfactual` and
  `soil-capacity-response` pass and `energy/pet-consistency` fails: 17 PASS, 7 FAIL, 23 N/A.
  `state_bounds` still fails on four probes, with `mrso` down to -22 mm instead of -310 mm.
- `marrmot_water_balance_mm` in `run.json` is MARRMoT's `check_waterbalance`, which sums rain rates
  without `delta_t`, so it is a balance in mm only at a daily step and is left out otherwise.
- The closure family flags `suspicious_exact`: the budget closes to about 1e-12 mm per step because
  `MARRMoT_model.run` advances the store from the fluxes it evaluates, as in `simhyd`, not because a
  store is solved as a residual.
- One suite of 40 probes on gate seeds took 13 to 14 minutes on a 12-thread laptop.
