# momentum/gravity-friction-invariance

## What this probe tests

At steady uniform flow in a prismatic rectangular channel of width $w$
(`width_m`), bed slope $S_0$ (`slope`), Manning roughness $n$ (`manning_n`),
and rigid bed elevation $z_b$ (`bed_elevation_m`), the one-dimensional
Saint-Venant momentum equation reduces to equality of gravitational driving
slope and bed-friction slope ($S_0 = S_f$):

$$A\,R_h^{2/3} = \frac{n}{\sqrt{S_0}}\,Q, \qquad d = \text{stage} - z_b, \qquad A = w\,d, \qquad R_h = \frac{A}{w + 2d}.$$

Because bed slope and roughness enter the exact finite-width rectangular
momentum balance solely through the ratio $n / \sqrt{S_0}$, simultaneously
scaling bed slope by $\lambda^2$ and roughness by $\lambda$ ($\lambda = 2$:
$4\times$ steeper bed and $2\times$ rougher bed) leaves $n / \sqrt{S_0}$ —
and therefore the entire steady depth–discharge relation — identically
invariant, with no wide-channel approximation required.

This probe tests that symmetry together with an uncompensated slope-excitation
arm so that a model ignoring channel geometry cannot pass invariance trivially.

## Experimental design

Three daily (`PT1D`) variants share byte-identical forcing (365-day low-flow
spinup followed by three 924-day constant-forcing plateaus `low`, `medium`,
`high` matching `momentum/uniform-flow-friction-consistency`) and
byte-identical catchment attributes, `width_m`, `bed_elevation_m`,
`cross_section_shape = "rectangular"`, and `reach_length_m`. Only
`(slope, manning_n)` vary around each seed's drawn `(S_0, n_0)`:

- `base`: `(S_0, n_0)`
- `compensated`: `(4 S_0, 2 n_0)` — exact gravity–friction compensation ($n / \sqrt{S_0}$ unchanged)
- `steep`: `(4 S_0, n_0)` — uncompensated slope increase

Base hydraulics are sampled from `S_0 in [2e-4, 6e-4]` and
`n_0 in [0.025, 0.038]` on wide reaches (`width_m in [90, 160]` m), ensuring
strictly subcritical flow (`Fr < 0.52`) even on the steepest smooth arm and
keeping wide-channel physical rating adapters within ~0.1% of the exact
rectangular Manning solution.

Note why this symmetry belongs at steady uniform flow rather than transient
flow: in transient full 1D Saint-Venant flow, `(4 S_0, 2 n_0)` preserves the
kinematic celerity $\mathrm{d}Q/\mathrm{d}A$ but shrinks hydraulic diffusivity
$D_h \propto 1/S_0$ by $4\times$, so only the settled steady uniform limit
has exact full Saint-Venant invariance.

## Scoring and tolerances

On each plateau's final 90 days, all three variants are checked independently
for finite positive `dis` and `depth = stage - bed_elevation_m` (via the shared
`depth_series(run)` helper) and for steadiness (`CV <= 1.5%` and
first-to-last-quarter shift `<= 1.0%` on both `dis` and `depth`). Following
the asymmetric rule of `uniform_flow_friction`, a failure on any steady plateau
stands, whereas a pass requires all three plateaus to settle in all three
variants; otherwise the seed raises `CriterionIncompatibleError` (`N/A`).

On every settled plateau, four checks are evaluated by
`gravity_friction_invariance`:

1. **Steady discharge invariance**: `|Q_v - Q_base| / Q_base <= 0.05` for
   `v in {compensated, steep}`. Changing channel geometry may alter transient
   routing and stage, not the settled catchment water balance.
2. **Gravity–friction compensation invariance**:
   `|d_compensated - d_base| <= max(0.05 * d_base, 0.005 m)`.
   The 5 mm floor protects the shallowest low-flow box corner (`d_base >= 0.046 m`)
   while remaining far below unphysical errors (`16–450 mm`).
3. **Uncompensated slope direction**: `d_steep < d_base`.
4. **Uncompensated slope-response ratio**:
   `|(d_steep / d_base) - r_pred| / r_pred <= 0.05`, where
   `r_pred = d_n(Q_base, w, 4 S_0, n_0) / d_n(Q_base, w, S_0, n_0)` is the exact
   rectangular Manning depth ratio (`0.658–0.660` across the box).

## Reference controls

- **Must pass**: `reference_bucket`, `flex_lumped`, `flex_topo`,
  `sacsma_snow17`, `reference_uniform_flow`, and `reference_saint_venant`
  (a full 1D finite-volume Saint-Venant solver with no Manning normal-depth
  lookup).
- **Must fail** (all pinned to `gravity_friction_invariance`):
  - `reference_slope_blind`: reads `manning_n` accurately but hard-codes
    `slope = 0.0004` (misses compensation by ~52% and steep by ~52%).
  - `reference_linear_slope`: reads `manning_n` accurately but drops the square
    root on `slope` (misses compensation and steep by ~34%).
  - `reference_fixed_geometry`: hard-codes both `slope` and `manning_n`; passes
    compensation identically (`0.00%`) and is caught by the `steep` arm (~52%).
  - `reference_roughness_blind`: reads `slope` accurately but hard-codes
    `manning_n = 0.035`; passes the `steep` arm (`0.01%`) and is caught by the
    `compensated` arm (~34%).
