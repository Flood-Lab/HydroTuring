# mass/rainfall-intermittency-response

## What this probe tests

Real catchment water partitioning is fundamentally nonlinear with respect to
rainfall intensity and temporal clustering: concentrating the same total
precipitation into intense storm spells saturates canopy interception,
overfills upper-soil storage, and hits the daily evaporative demand ceiling
(`evspsbl <= pet`), forcing a larger fraction of rain into runoff (`mrro`) and
leaving less water available for evaporation (`evspsbl`) during the ensuing
dry spell.

By contrast, any linear water-balance model obeys temporal superposition under
constant evaporative demand, and any sub-monthly Budyko model averaging over
45-day blocks sees identical inputs in both regimes. Both can close every mass
budget and even pass seasonal phase tests such as `mass/rain-demand-timing`
(where `pet` varies seasonally), yet remain completely blind to sub-monthly
storm concentration.

## Experimental design

Two three-year daily (`PT1D`) runs (`dispersed` and `concentrated`, preceded
by a 365-day spinup) share byte-identical catchment attributes, constant warm
snow-free air temperature (`tas in [16, 23] degC`), strictly constant daily
potential evaporation (`pet in [3.6, 4.1] mm/day`), and identical total
precipitation $P_b$ inside every repeating 45-day block (8 spinup blocks +
5 rainless tail days; 24 scored blocks + 15 rainless tail days):

- `dispersed`: each 45-day block's rainfall $P_b$ falls as 22 gentle showers
  on alternating days (`0, 2, ..., 42`, `pr = P_b / 22`), allowing canopy
  interception and topsoil evaporation between showers.
- `concentrated`: the exact same block rainfall $P_b$ falls as a 6-day storm
  spell (`0..5`, `pr = P_b / 6`), followed by 39 dry days.

Because `pet` is constant day by day and every 45-day block carries the same
total precipitation, seasonal rain–demand phase differences are identically
zero; only sub-monthly storm clustering changes.

## Scoring and tolerances

Preconditions:
- `closure` (`sinks: [evspsbl, mrro]`, `denominator: sum_pr`, `threshold: 0.05`, `all_variants: true`)
- `forcing_fidelity` (`variables: [pr]`, `rtol: 1e-6`, `all_variants: true`)
- `et_plausible` (`max_ratio_to_pet: 1.0`, checked on `concentrated` only)
- `non_degenerate` (`runoff_ratio: [0.02, 0.98]`, `min_flux_cv: 0.1`, `cv_variables: [mrro]`, checked on `concentrated` only)

Paired criterion `rainfall_intermittency_response`:
1. **Pair-integrity guard**: verifies identical `pet` and `tas` day by day and
   identical total scored `pr` within `1e-6` relative tolerance before scoring;
   non-finite values in any read flux or store fail immediately.
2. **Paired differential mass closure**: summing all reported water stores
   (`mrso`, `snw`, `canopy`, `gw`, `channel`) and including `gwex` when
   reported,
   `R_pair = (G_conc - G_disp) - (E_conc - E_disp) - (Q_conc - Q_disp) - (dS_conc - dS_disp)`
   must satisfy `|R_pair| <= max(0.05 * P, 1.0 mm)`. Across the sampling box,
   total scored precipitation `P` lies in `[3855, 5962]` mm, strictly bounded
   away from zero.
3. **Runoff increase (net of extra `gwex` import)**:
   `dQ_net = (Q_conc - Q_disp) - max(G_conc - G_disp, 0)` must satisfy
   `0.03 <= dQ_net / P <= 1.00`.
4. **Evaporation decrease**:
   `dE = E_conc - E_disp` must satisfy `dE / P <= -0.02`.

## Reference controls

- **Must pass**: `reference_bucket`, `flex_lumped`, `flex_topo`, `sacsma_snow17`.
- **Must fail**:
  - `reference_linear_reservoir` (`must_fail_only`): implicit linear storage–ET
    reservoir that closes budgets and passes `mass/rain-demand-timing`, yet
    gives `dQ_net / P ~ 0` under constant `pet`.
  - `reference_block_budyko` (`must_fail_only`): trailing 45-day Fu Budyko
    model that closes budgets and passes `mass/rain-demand-timing`, yet sees
    identical 45-day block totals here (`dQ_net / P ~ 0`).
  - `reference_intermittency_inverted` (`must_fail_only`): conservative bucket
    that routes gentle showers directly to fast runoff and heavy storms to slow
    soil storage, violating the partitioning shift in the opposite direction.
  - `reference_annual_budyko`: existing annual-total Fu Budyko model.
  - `reference_storm_leaky`: closure sanity control matching `reference_bucket`
    on `dispersed` while dropping 45% of storm-day runoff (`pr > 15 mm/day`)
    without storage accounting, tripping both `closure` and the paired
    differential budget check in `rainfall_intermittency_response`.
