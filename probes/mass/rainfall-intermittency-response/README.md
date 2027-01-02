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
- `non_degenerate` (`runoff_ratio: [0.02, 0.98]`, `min_flux_cv: 0.01`, `cv_variables: [mrro]`, `min_response: null`, checked on `concentrated` only; runoff from a slow groundwater store varies little and peaks long after the storms, and runoff at the wrong time is left to other probes such as `mass/causality`)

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

## When the probe does not apply

Concentrating the rain lowers evaporation only as far as water limits it. The 39
dry days of a block take 140 to 160 mm at `pet`. A store that carries them keeps
evaporation at or close to `pet` in both runs, and then the split of the rain has
little reason to change (Milly 1994, doi:10.1029/94WR00586). A seed is therefore
`N/A (INCOMPATIBLE)` instead of failed if the response is below a floor and the
evaporation of both runs differs from `pet` by less than 5% of `P`, summed day by
day. Only a small response is excused. These still fail:

- runoff, net of an extra import, that falls by 3% of `P` or more, or evaporation
  that rises by 2% or more;
- an extra `gwex` import of 3% of `P` or more;
- a storage difference between the runs of more than 5% of `P`, or a single or
  paired budget that is open by more than that;
- a store more than 1 mm below zero.

The seed's other results, such as a failed `et_plausible`, are dropped with it.
`mcp2` is N/A because it evaporates at `pet` on every scored day of both runs, from a
store of 400 to 700 mm.

The floors also assume a store of about the declared size, and evaporation that
reaches `pet` when water is plentiful. If one of the two is missing, a model can break
no law and still respond by less than the floors. Two simple cases:

- A bucket evaporates at `pet` down to half of its capacity and drains 1% a day.
  With twice the declared capacity it misses a floor on 35 of 60 seeds, and with
  three times on all 60.
- A bucket of the declared capacity, with its evaporation capped at 90% of `pet`,
  misses a floor on 51 of 60 seeds.

Raising the 5% limit would cover both, but would also excuse models that are blind
to the timing: a 45-day Fu curve with an exponent of 4 is only 9 to 18% of `P` away
from `pet`. No archived model fails for this reason. Check the size of a model's
store and its highest evaporation before reading a small response as a violation.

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
    on `dispersed` while dropping 60% of storm-day runoff (`pr > 15 mm/day`)
    without storage accounting, tripping both `closure` and the paired
    differential budget check in `rainfall_intermittency_response`.
