# mass/soil-capacity-response

A deeper root-zone soil column holds onto wet-season storm water that a shallow
column spills to runoff, and carries that stored water into rainless dry spells
to sustain evapotranspiration (Milly, 1994, *Water Resources Research* 30(7),
2143–2156). Single-run budget checks (`mass/catchment-closure`,
`mass/ungauged-basin-closure`) verify that a model closes its water ledger and
stays below `soil_capacity_mm` at one declared capacity, but cannot tell whether
the model actually uses `soil_capacity_mm` (a fixed 80 mm internal bucket passes
both `closure` and `0 <= mrso <= soil_capacity_mm` at 100 mm and 320 mm),
allocates the capacity change in the physically right direction, or buffers
water seasonally in `mrso` rather than shifting wet-day fluxes without storage
memory.

This probe runs byte-identical four-water-year weather (one 365-day spinup water
year plus three 365-day scored water years) twice, changing only
`static.soil_capacity_mm` from `100 mm` (`capacity_low`) to `320 mm`
(`capacity_high`, $\Delta C_{\text{soil}} = 220\text{ mm}$). Every water year
alternates 290 days of wet-season and shoulder-season storms — closed by three
`30 mm` pre-drydown recharge pulses at 15, 10, and 5 days before drydown onset
so both columns enter each drydown wetted rather than dry by chance of the
random storm draw — with a 75-day rainless warm late-summer drydown
(`_regime == "drydown"`), so each boundary follows a dry spell. The budget
includes the measured storage change.

## The residual and criteria

Write $\Delta X = X(\text{capacity\_high}) - X(\text{capacity\_low})$ integrated
to depths in mm over the 1,095-day post-spinup window, with $S = \sum_{s \in \mathcal{S}} s$
summing every physical water store the model reports (`mrso`, `snw`, `canopy`,
`gw`, `channel`). Because precipitation is byte-identical ($\Delta P \equiv 0$),
the whole-window differential water residual is:

```
R_total = Delta evspsbl + Delta mrro - Delta gwex + Delta(Delta S)      [mm]
```

And within each contiguous 75-day rainless drydown block $b = [t_{b,0}, t_{b,1})$
where $P_i \equiv 0$ in both variants, extra drydown evaporation and baseflow
must be paid out of differential catchment storage drawdown across that block:

```
R_dry,b = Delta evspsbl_b + Delta mrro_b - Delta gwex_b
          + (Delta S(t_{b,1} - 1) - Delta S(t_{b,0} - 1))               [mm]
```

With $\Delta C_{\text{soil}} = 220\text{ mm}$ and positive external import
$\Delta G_{\text{imp}} = \max\!\left(0,\;\sum \max(0, \mathrm{gwex}_{\text{high}}) - \sum \max(0, \mathrm{gwex}_{\text{low}})\right)$,
`soil_capacity_response` asserts eight conditions simultaneously:

1. `max(0, Delta mrro) / Delta C_soil <= 0.05` — a deeper root-zone capacity
   may not raise cumulative runoff;
2. `max(0, -Delta evspsbl) / Delta C_soil <= 0.05` — it may not lower
   cumulative evapotranspiration;
3. `abs(R_total) <= max(0.05 * max(abs(Delta evspsbl), abs(Delta mrro)), 1 mm)`
   — the whole-window paired differential water budget must close across all
   reported stores;
4. `(Delta evspsbl - Delta G_imp) / Delta C_soil >= 0.40` — cumulative
   evapotranspiration, net of any additional positive external exchange import
   (`max(0, gwex)`), must increase materially, rejecting models that declare
   `soil_capacity_mm` and ignore it or fund extra evaporation from external
   imports (honest reductions in deep groundwater export where `gwex <= 0`
   have $\Delta G_{\text{imp}} = 0$ and are not penalized);
5. `-Delta mrro / Delta C_soil >= 0.25` — cumulative runoff must drop by at
   least 25% of $\Delta C_{\text{soil}}$, enforcing that the deeper soil column
   actually buffers storm runoff rather than leaving `mrro` unchanged (set to
   `0.25` rather than `0.40` so CWatM keeps a `1.6x` margin even on fresh seeds
   such as `598801604` where its runoff drop dips to `0.3995`, while external
   import controls sit at `0.000`);
6. `(Delta evspsbl_dry - Delta G_imp) / Delta C_soil >= 0.05` — across the
   three rainless 75-day late-summer drydowns (`pr == 0`), carryover
   evapotranspiration net of positive external exchange import must increase by
   at least 5% of $\Delta C_{\text{soil}}$ (confirming real drydown carryover
   without penalising slow-releasing soil columns such as LISFLOOD);
7. `min(sum_b Delta mrso_onset,b, sum_b Delta S_onset,b) / Delta C_soil >= 0.12`
   and
   `min(-sum_b Delta(Delta mrso_b), -sum_b Delta(Delta S_b)) / Delta C_soil >= 0.05`
   — requiring both soil moisture (`mrso`) and total reported storage ($S$) to
   enter the drydowns holding at least 12% of $\Delta C_{\text{soil}}$
   cumulative additional water and draw down at least 5% across those
   drydowns. The `mrso` half rejects dry-day baseflow-to-ET flux repartition
   ($\Delta E_b = -\Delta Q_b$) and parking storm water outside the soil in
   `channel`, `canopy`, `snw`, or `gw`; the total-storage half rejects
   relabelling another store (such as `gw`) under `mrso` while keeping total
   catchment storage unchanged across runs;
8. `abs(R_dry,b) <= max(0.05 * max(abs(Delta evspsbl_b), abs(Delta mrro_b), abs(Delta(Delta S_b))), 1 mm)`
   on every drydown block $b$ (over all reported stores $S$) — preventing
   opposite wet-season and dry-season accounting errors from cancelling over
   the record.

## Scope note on fixed rooting depth and drydown release

The evaporation floors assume that enlarging `soil_capacity_mm` enlarges
root-accessible storage. A model whose adapter scales total column depth with
`soil_capacity_mm` while keeping its rooting depth fixed — for example
`wflow_sbm`, where `RootingDepth` stays at 387 mm while `SoilThickness` grows
from 370 mm to 1184 mm — stores the extra water below the root zone (only
`+17.35 mm` cumulative $\Delta E$, `7.9%` of $\Delta C_{\text{soil}}$, and
`-17.60 mm` runoff drop, `8.0%`) and therefore fails the cumulative
evaporation and runoff reduction floors by construction rather than by losing
water mass.

`lisflood` behaves differently and **passes**: its deeper column cuts storm
runoff, raises cumulative evaporation (`1.19–1.58` of $\Delta C_{\text{soil}}$
across seeds), closes its paired water budget, and carries extra `mrso` into
each wetted drydown, releasing that stored surplus slowly during the 75-day
rainless spells (`0.099–0.186` of $\Delta C_{\text{soil}}$ across 25 fresh
seeds). Because the probe has no physical reason to require a fast drydown
release rate, wetting both columns before each drydown and setting the drydown
carryover/drawdown floors to `0.05` lets slow-releasing columns like
`lisflood` pass reliably across seeds (`25/25` fresh seeds) while still
catching every unbuffered and fixed-storage control (which carry over `0%`).

## Why 100 -> 320 mm and water-year drydown boundaries

- **Adapter compatibility across the suite:** `100 mm` sits strictly above
  mHM's fixed 87.7 mm top tillage horizon and LISFLOOD's 50 mm surface layer,
  while `320 mm` is the suite's standard reference soil capacity
  (`mass/ungauged-basin-closure`, `mass/interception-response`). Every packaged
  model declaring `soil_capacity_mm` can represent both endpoints without
  horizon clamping.
- **Dry-season spinup boundary:** If spinup ended in wet winter, the 320 mm
  column could enter the scored window holding up to 220 mm more antecedent
  spinup water than the 100 mm column and drain that spinup surplus into
  baseflow. Ending every 365-day water year (spinup and scored) with a 75-day
  rainless warm late-summer drydown limits antecedent carryover. Across 20 gate
  seeds, the two capacities and the four baselines (including the manifest-only
  SAC-SMA variant), terminal soil moisture reached the drydown minimum at all
  320 spinup and final boundaries. It reached the annual minimum at 264/320
  within 1e-6 mm. The paired budget retains the measured storage change.

## Measured across the physical baselines

Across the first 20 deterministic `gate_seeds` (including the 5 gate seeds
`1720417732`, `79886199`, `586838313`, `1093790427`, `1600742541`) and an
extended 200-seed deterministic sweep (`gate_seeds(..., 200)`), every physical
baseline passes 200/200 seeds:

| Model (20-seed range / 200-seed min) | $\Delta \sum \mathrm{evspsbl} / \Delta C$ | $-\Delta \sum \mathrm{mrro} / \Delta C$ | $\Delta \sum \mathrm{evspsbl}_{\mathrm{dry}} / \Delta C$ | $\min(\mathrm{mrso}, S)$ onset / $\Delta C$ | $\min(\mathrm{mrso}, S)$ drawdown / $\Delta C$ | $\max |R_{\mathrm{total}}|$ / $\max |R_{\mathrm{dry},b}|$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `reference_bucket` | `0.53–1.60` (200-seed min `0.528`) | `0.53–1.59` (min `0.525`) | `0.51–1.46` (min `0.478`) | `0.88–2.28` (min `0.799`) | `0.78–2.07` (min `0.715`) | `2.1e-12` / `1.4e-13 mm` |
| `flex_lumped` | `1.19–1.78` (200-seed min `1.166`) | `1.20–1.77` (min `1.164`) | `0.95–1.38` (min `0.868`) | `1.33–1.73` (min `1.239`) | `0.93–1.20` (min `0.880`) | `2.1e-11` / `1.1e-11 mm` |
| `flex_topo` | `1.62–1.91` (200-seed min `1.534`) | `1.58–1.91` (min `1.494`) | `0.65–0.81` (min `0.605`) | `1.12–1.44` (min `1.068`) | `0.65–0.82` (min `0.615`) | `2.8e-11` / `1.1e-11 mm` |
| `sacsma_snow17` (direct adapter check) | `2.00–2.33` (200-seed min `1.953`) | `1.94–2.22` (min `1.901`) | `1.19–1.51` (min `1.162`) | `1.50–2.13` (min `1.468`) | `1.01–1.41` (min `0.995`) | `3.7e-05` / `9.7e-06 mm` |

Across the 200 deterministic seeds, the tightest physical baseline
(`reference_bucket`) stays at `1.32x` the `0.40` cumulative evaporation floor,
`2.10x` the `0.25` runoff floor, `9.56x` the `0.05` drydown evaporation floor,
`6.66x` the `0.12` onset storage floor, and `14.3x` the `0.05` drydown
drawdown floor. Every one of the eight negative controls fails `200/200` seeds.
(`sacsma_snow17` already scales `uztwm + uzfwm + lztwm` from
`soil_capacity_mm` in `models/sacsma_snow17/ht_adapter.py`, though its
`model.yaml` currently omits `soil_capacity_mm` from `uses_static`.)

## Baselines

`must_pass`: `reference_bucket`, `flex_lumped`, `flex_topo`.

`must_fail`:

| Control | Fault | Caught by |
| --- | --- | --- |
| `reference_soil_capacity_blind` | Declares `soil_capacity_mm` and ignores it, running an exact 80 mm bucket on both variants (passes single-run `closure` and `state_bounds` on both variants) | `soil_capacity_response` (`evaporation_response` / `runoff_response` / `drydown_carryover` / `storage_carryover`) |
| `reference_soil_capacity_inverted` | Exact single-run budget and valid `state_bounds`, but shrinks effective retention capacity as declared `soil_capacity_mm` grows | `soil_capacity_response` (`runoff_rise` / `evap_fall`) |
| `reference_soil_capacity_leaky` | Exact on the 100 mm control run, but leaks 2%/day of deep storage above 100 mm unreported on the 320 mm run | `soil_capacity_response` (`paired_residual` / `drydown_block_closure`) |
| `reference_soil_unbuffered` | Exact single-run and paired budgets ($R = 0$), valid bounds, $E \le \mathrm{PET}$, and $>40\%$ cumulative $\Delta E$ and $-\Delta Q$ — achieved by shifting wet-day rain directly to wet-day ET over a fixed 80 mm bucket with zero seasonal carryover into drydowns | `soil_capacity_response` (`drydown_carryover` / `storage_carryover`) |
| `reference_soil_repartition` | Exact single-run and paired budgets ($R = 0$), valid bounds, $E \le \mathrm{PET}$, $>40\%$ cumulative $\Delta E$ and $-\Delta Q$, and $>5\%$ rainless drydown $\Delta E$ — achieved over a fixed 80 mm bucket by redirecting dry-day baseflow and wet-day runoff from `mrro` to `evspsbl` ($\Delta E = -\Delta Q$) at bit-identical storage trajectories | `soil_capacity_response` (`storage_carryover` alone) |
| `reference_soil_channel_park` | Fixed 80 mm soil bucket (`mrso` bit-identical across capacities) that parks 12% of wet-day storm overflow in `channel` on the 320 mm run and evaporates it once soil drops below 10% full — passing both closures, runoff reduction, both evaporation floors, and any total-storage carryover check | `soil_capacity_response` (`mrso` half of `storage_carryover` alone) |
| `reference_soil_relabel` | Fixed 80 mm soil bucket over a groundwater store (`mrso + gw + snw + canopy` bit-identical across capacities) that on the 320 mm run reports half of `gw` under `mrso` (within `soil_capacity_mm`) and diverts up to 60% of daily runoff to evaporation within PET — passing single-run `closure`/`state_bounds`/`et_plausible`, both paired closures, all flux floors, and an `mrso`-only carryover check despite zero extra catchment storage | `soil_capacity_response` (total-storage half of `storage_carryover` alone) |
| `reference_soil_gwex_import` | Fixed 80 mm soil bucket with bit-identical runoff (`Delta mrro == 0`) that imports `gwex = 0.65 mm/day` on wet days of the 320 mm run into an auxiliary soil-tagged buffer inside `mrso` (`<= 320 mm`) and evaporates it once soil drops below 10% full — passing single-run `closure`, `state_bounds`, `et_plausible`, paired closures, raw evaporation floors, and `storage_carryover` | `soil_capacity_response` (`runoff_response` and `gwex`-import-netted evaporation floors) |

`tests/test_soil_capacity_response.py` pins which internal subcheck of
`soil_capacity_response` each negative control trips.

## Reproducing

```bash
ht validate
ht gate --probe mass/soil-capacity-response
pytest -q tests/test_soil_capacity_response.py
```
