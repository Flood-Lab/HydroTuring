# energy/soil-heat-capacity-response

## What this probe tests

`energy/soil-heat-storage-consistency` verifies single-run closure between
conductive boundary fluxes (`hfg`, `hfg_bottom`) and layer temperature change
(`tsoil_layer`) at one prescribed areal heat capacity $C_A$. As its own README
notes, single-run closure alone is satisfied identically by a trivial
zero-flux/constant-temperature model or by a capacity-blind model that
reconstructs `hfg_bottom = hfg - C_A * dT/dt`.

This paired static counterfactual perturbs only the prescribed areal heat
capacity `soil_heat_capacity_areal` ($C_A$, [J m⁻² K⁻¹]) of a warm, dry,
snow-free bare homogeneous soil layer `[0, soil_layer_depth_m]` by an exact
factor $r_C = C_{A,\text{high}} / C_{A,\text{low}} = 2.5$ across two hourly
(`PT1H`) variants (`low_cap`, `high_cap`) that share byte-identical forcing,
layer depth, initial temperature, porosity (`0.464`), and initial volumetric
water content (`0.005`).

## Parameter-free thermodynamic inertia bracket

For any passive conductive layer governed by $C_A \dot{T} = F(T, t)$, where
the net heat inflow $F = \text{hfg} - \text{hfg\_bottom}$ decreases with layer
temperature ($\partial F / \partial T \le 0$: warmer soil receives less
downward surface heat and loses more heat to deeper soil), raising $C_A$ by
$r_C > 1$ under identical radiative heating strictly enforces
$T_{\text{high}}(t) < T_{\text{low}}(t)$ and therefore
$F(T_{\text{high}}, t) \ge F(T_{\text{low}}, t)$ throughout the heating pulse.
Integrating over the 12-hour heating phase ($\tau_h = 43\,200\text{ s}$) gives
a parameter-free, two-sided bracket independent of soil thermal conductivity
and surface aerodynamic conductance:

$$\frac{1}{r_C} \le \frac{\Delta T_{\text{high}}}{\Delta T_{\text{low}}} < 1 \iff 1 \le \frac{E_{\text{high}}}{E_{\text{low}}} < r_C,$$

where $\Delta T_k = T_k(t_{\text{heat,end}}) - T_k(t_{\text{heat,start}})$ and
$E_k = C_{A,k}\,\Delta T_k$. In dark recovery, the larger heat capacity
lengthens the thermal relaxation time constant, so the retained excess
temperature fraction 12 hours into dark recovery,
$f_k = [T_k(t_{\text{heat,end}} + 12\text{ h}) - T_k(t_{\text{heat,start}})] / \Delta T_k$,
must satisfy $f_{\text{high}} > f_{\text{low}}$.

## Scoring criteria

1. **Single-run closure in both variants** (reusing `soil_heat_storage` with
   `all_variants: true`, `heating` and `recovery` scored separately):
   `mean(|r_{k,i}|) <= max(0.05 * mean(|hfg_{k,i} - hfg_bottom_{k,i}|), 1.0 W m-2)`.
2. **Paired criterion `soil_heat_capacity_response`** (bundling Checks 2–5):
   - **Heating excitation guard**: `dT_low >= 0.5 K` and
     `Q_low / tau_h >= 2.0 W m-2` (rejects zero-flux / constant-temperature
     loopholes while accommodating low-conductivity dry soils under high
     surface conductance; non-finite values fail immediately).
   - **Paired differential energy closure**:
     `|R_pair| <= max(0.05 * (|Q_low| + |Q_high|) / (2 * tau_h), 1.0 W m-2)`
     where `R_pair = [(Q_high - Q_low) - (E_high - E_low)] / tau_h`.
   - **Two-sided thermodynamic inertia bracket**:
     `E_high / E_low >= 0.95` (5% engineering margin on the exact lower limit
     1.0, i.e., `dT_high / dT_low >= 0.38` for `r_C = 2.5`) and
     `dT_high / dT_low <= 0.92` (8% damping gate).
   - **Recovery-phase thermal memory**: `f_high > f_low` at 12 hours into dark
     recovery.

## Baselines and independent physical validation

None of the four water-only catchment models (`reference_bucket`,
`flex_lumped`, `flex_topo`, `sacsma_snow17`) carries a configurable soil
thermal layer, so following `docs/writing-a-probe.md#baselines` (and matching
`energy/soil-heat-storage-consistency`), `must_pass` gates on
`reference_soil_heat`. Among packaged physical models, `noahmp` declares all
required forcing, static inputs, and outputs (`canopy_capacity_mm = 0.0`
configures bare soil and `soil_heat_capacity_areal` maps directly to `CSOIL`
through Noah-MP's mixture rule) and **passes** the probe: 5 of 5 gate seeds
(`dT_high / dT_low` in `0.442–0.464`) and 20 of 20 fresh seeds
(`8820000–8820019`, `dT_high / dT_low` in `0.440–0.565`), satisfying
`docs/writing-a-probe.md`'s physical-model check alongside the exact reference.

As an additional independent check, `tests/test_soil_heat_capacity_response.py`
tests a 4-layer implicit Fourier soil column across multiple seeds over soil
thermal conductivities `0.15–2.5 W m-1 K-1` and sensible-heat conductances
`5–40 W m-2 K-1`. In a broader 60-fresh-seed (`8820000–8820059`) × 6
conductivities (`0.15, 0.3, 0.5, 0.8, 1.5, 2.5 W m-1 K-1`) × 6 conductances
(`5, 10, 15, 25, 40, 80 W m-2 K-1`) sweep, all 1,800 of 1,800 cases up to
`40 W m-2 K-1` pass cleanly (`dT_high / dT_low` in `0.432–0.907`). At
`80 W m-2 K-1`, 7 of 360 cases fail: five thin, conductive cases (seeds
`8820020`, `8820030`, `8820054`, `soil_layer_depth_m` in `0.10–0.11 m`,
`k = 1.5` or `2.5 W m-1 K-1`) slightly exceed the `0.92` damping limit
(`dT_high / dT_low` in `0.921–0.924`), and two deep, insulating cases (seeds
`8820044`, `8820047`, `soil_layer_depth_m = 0.30 m`, `k = 0.15 W m-1 K-1`)
warm `0.46 K` and `0.49 K` against the `0.5 K` excitation floor. Whether
`80 W m-2 K-1` lies within the intended physical bare-soil scope is left to
Energy reviewers to confirm.

**Known sensitivity limit:** Because physically plausible four-layer columns
span `dT_high / dT_low` up to `0.907` (at conductances up to `40 W m-2 K-1`),
tightening the `0.92` upper bound further would reject valid columns; as a
result, a model whose internal heat capacity increases by less than the
prescribed `2.5×` (down to roughly `1.20–1.58×`) can still pass if it
synthesizes a compensating `hfg_bottom` to close `soil_heat_storage` (without
that fabricated bottom flux, every such partial-capacity model fails
`soil_heat_storage`).

Negative controls:
- `reference_capacity_blind_cheater` (`must_fail_only`): fixed internal heat
  capacity with fabricated `hfg_bottom` closing the single-run budget (`0.000`
  slack); caught by `soil_heat_capacity_response` (`dT_high / dT_low = 1.000`).
- `reference_zero_soil_response` (`must_fail_only`): zero boundary fluxes and
  constant temperature; passes `soil_heat_storage`, caught by excitation guard.
- `reference_overdamped_soil` (`must_fail_only`): scales `dT` as `1 / r_C^2`
  while closing the single-run budget; passes upper damping (`0.16 <= 0.92`),
  caught by lower thermodynamic bound (`E_high / E_low = 0.40 < 0.95`).
- `reference_capacity_blind`: fixed internal heat capacity without faking
  `hfg_bottom`; caught by both `soil_heat_storage` and
  `soil_heat_capacity_response`.
