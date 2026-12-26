# Confined aquifer conductance response

Accepted proposal [#252](https://github.com/Flood-Lab/HydroTuring/issues/252).

## Physical experiment and applicability

A source-free, spatially uniform confined aquifer with area A [m²],
dimensionless storativity σ, and prescribed river conductance C [m²/day]
obeys Aσ dh/dt = C(H − h). The river-stage step ΔH is applied after two
equilibrium days, at daily resolution. Storage changes by
B = 1000 σ ΔH [mm] at equilibrium, and after day n its predicted fraction
is 1 − exp(−Cn/(Aσ)). For either sign of ΔH, the criterion computes

    max over six variants and 240 scored intervals |(S_n − S_spinup)/B − (1 − exp(−Cn/(Aσ))|.

The threshold is 0.05 inclusive. Neither sign nor time can cancel an error.
A known analytic amplitude |B| ≥ 1 mm, rather than the large initial
inventory or a possibly zero observed flow, fixes the denominator.

Each seed draws area 0.5–2 km², storativity 0.002–0.01, stage-step
magnitude 0.5–1.5 m, baseline time constant 40–80 days, initial
geometry and specific yield before selecting conductance multiplier
0.5/1/2 and sign ±. At the fastest allowed time constant, dt/τ ≤ 0.05;
the single-day backward Euler model stays within 1% of the exact
trajectory. All inputs are reproducible from the seed. Recharge is zero,
head stays above the aquifer top and the moving riverbed stays at least
one metre below the lowest admissible head.

This is an isolated **well-mixed** volume, not a universal law of distributed
aquifers. Spatial diffusion adds response time, even for a conservative
and correctly configured native model. The implementation draft explicitly
prescribes `aquifer_well_mixed: 1`; models must consume that regime before
they are scored. Existing forcing and result fields are otherwise unchanged.
A native MODFLOW case uses one cell covering the stated area only for that
explicit regime, while the historical 10×10 configuration remains the
default for every old case. The new static opt-in and six-variant schema
require maintainer review because the proposal anticipated no new field.

## Controls and gate

The exact and backward Euler references must pass. Two conservative
negative adapters use half the supplied C or a fixed 60-day response
time (the fixed-time version never sees hidden generator/variant metadata).
Each computes its own flux integral normally, not from the scoring
residual. Their water balances, directional components and storage bounds
must pass; only the conductance response must fail. A cumulative
exchange-versus-storage guard prevents a false trajectory unsupported by
the reported river flux; the standard per-interval balance and component
checks run independently on all arms. A declared active additional
boundary is out of this isolated experiment's domain. Missing output is
handled by the harness's ordinary compatibility checks. At equilibrium, the
net exchange and both directional components are independently bounded
by the existing 0.001 mm per-interval tolerance, including both spinup rows.

The shipped gate uses five seeds, six arms per seed, 240 scored daily rows,
two spinup rows, and the existing 60-second per-run timeout. Historical
reference behavior is unchanged when the conductance policy is supplied
(the default).

## Distinction from other probes

`mass/aquifer-equilibrium-bounds` is a necessary envelope, not a response
time; even an unresponsive model can stay within that envelope.
`mass/exchange-response` tests the direction and share of variation
explained by a declared catchment-boundary exchange, not the specific
transient rate in an isolated well-mixed river-aquifer experiment.
Recharge ordering and datum invariance ask different questions. A model
may pass all those checks yet evolve this isolated storage at the wrong rate.

The general bucket, FLEX and SAC-SMA reference models do not contain this
river-aquifer process, so the positive controls are domain-specific.
MODFLOW6.7.0 supplies an independent native physical check; local native
diagnostics are distinct from the official container archive.

## Validation

The [fixed-seed MODFLOW Docker evaluation](https://github.com/2018cx/HydroTuring/actions/runs/51701121215)
ran all 30 new cases (six arms at each of five gate seeds); all four
criteria passed. The worst normalized transient error was 0.00876968
against the 0.05 limit. The complete MODFLOW suite passed 5/5 applicable
probes; the unchanged native solver is MODFLOW 6.7.0. The run's checked
archive is appended in `models/result.csv`. Other existing model entries
without the required isolated aquifer forcing/output contract are recorded
as harness-reported N/A, not as scientific failures.
