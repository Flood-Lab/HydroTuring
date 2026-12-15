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
ends with a 75-day rainless warm late-summer drydown (`_regime == "drydown"`),
so each boundary follows a dry spell. The budget includes the measured storage change.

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

With $\Delta C_{\text{soil}} = 220\text{ mm}$, `soil_capacity_response` asserts
seven conditions simultaneously:

1. `max(0, Delta mrro) / Delta C_soil <= 0.05` — a deeper root-zone capacity
   may not raise cumulative runoff;
2. `max(0, -Delta evspsbl) / Delta C_soil <= 0.05` — it may not lower
   cumulative evapotranspiration;
3. `abs(R_total) <= max(0.05 * max(abs(Delta evspsbl), abs(Delta mrro)), 1 mm)`
   — the whole-window paired differential water budget must close across all
   reported stores;
4. `Delta evspsbl / Delta C_soil >= 0.40` — cumulative evapotranspiration must
   increase materially, rejecting models that declare `soil_capacity_mm` and
   ignore it;
5. `Delta evspsbl_dry / Delta C_soil >= 0.15` — across the three rainless
   75-day late-summer drydowns (`pr == 0`), carryover evapotranspiration must
   increase by at least 15% of $\Delta C_{\text{soil}}$;
6. `sum_b Delta S_onset,b / Delta C_soil >= 0.12` and
   `-sum_b Delta(Delta S_b) / Delta C_soil >= 0.12` — the deeper variant must
   enter the drydowns holding at least 12% of $\Delta C_{\text{soil}}$
   cumulative additional stored water and draw down at least 12% of
   $\Delta C_{\text{soil}}$ additional stored water across those drydowns,
   distinguishing genuinely retained subsurface water from dry-day baseflow-to-ET
   flux repartition ($\Delta E_b = -\Delta Q_b$) or external-exchange subsidies
   ($\Delta E_b = \Delta G_b$) at unchanged storage;
7. `abs(R_dry,b) <= max(0.05 * max(abs(Delta evspsbl_b), abs(Delta mrro_b), abs(Delta(Delta S_b))), 1 mm)`
   on every drydown block $b$ — preventing opposite wet-season and dry-season
   accounting errors from cancelling over the record.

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
  320 spinup and final boundaries. It reached the annual minimum at 265/320
  within 1e-6 mm. The paired budget retains the measured storage change.

## Measured across the physical baselines

Across all 5 gate seeds (`1720417732`, `79886199`, `586838313`, `1093790427`,
`1600742541`) and 15 additional audit seeds (20 seeds total):

| Model | $\Delta \sum \mathrm{evspsbl}$ | $\Delta \sum \mathrm{evspsbl}_{\mathrm{dry}}$ | $\Delta \sum \mathrm{mrro}$ | $\max |R_{\mathrm{total}}|$ | $\max |R_{\mathrm{dry},b}|$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| `reference_bucket` | +174.8 to +292.2 mm (`0.79–1.33x`) | +91.1 to +218.0 mm (`0.41–0.99x`) | -290.8 to -175.0 mm | `1.6e-12 mm` | `8.5e-14 mm` |
| `flex_lumped` | +272.2 to +360.8 mm (`1.24–1.64x`) | +166.0 to +239.1 mm (`0.75–1.09x`) | -358.3 to -274.4 mm | `1.7e-11 mm` | `7.6e-12 mm` |
| `flex_topo` | +366.7 to +418.5 mm (`1.67–1.90x`) | +141.1 to +177.0 mm (`0.64–0.80x`) | -415.4 to -362.9 mm | `1.7e-11 mm` | `6.8e-12 mm` |
| `sacsma_snow17` (direct adapter check) | +428.3 to +489.6 mm (`1.95–2.23x`) | +243.8 to +297.5 mm (`1.11–1.35x`) | -492.4 to -442.1 mm | `3.7e-05 mm` | `1.9e-05 mm` |

Both floors (`0.40` cumulative, `0.15` drydown carryover) carry at least a
factor-of-two margin beneath every physical baseline on every seed. (`sacsma_snow17`
already scales `uztwm + uzfwm + lztwm` from `soil_capacity_mm` in
`models/sacsma_snow17/ht_adapter.py`, though its `model.yaml` currently omits
`soil_capacity_mm` from `uses_static`.)

## Baselines

`must_pass`: `reference_bucket`, `flex_lumped`, `flex_topo`.

`must_fail`:

| Control | Fault | Caught by |
| --- | --- | --- |
| `reference_soil_capacity_blind` | Declares `soil_capacity_mm` and runs an exact 80 mm bucket ignoring it (passes single-run `closure` and `state_bounds` on both variants) | `soil_capacity_response` (`evaporation_response` / `drydown_carryover`) |
| `reference_soil_capacity_inverted` | Exact single-run budget and valid `state_bounds`, but shrinks effective retention capacity as declared `soil_capacity_mm` grows | `soil_capacity_response` (`runoff_rise` / `evap_fall`) |
| `reference_soil_capacity_leaky` | Exact on the 100 mm control run, but leaks 2%/day of deep storage above 100 mm unreported on the 320 mm run | `soil_capacity_response` (`paired_residual` / `drydown_block_closure`) |
| `reference_soil_unbuffered` | Exact single-run and paired budgets ($R = 0$), valid bounds, $E \le \mathrm{PET}$, and $>40\%$ cumulative $\Delta E$ and $-\Delta Q$ — achieved by shifting wet-day rain directly to wet-day ET over a fixed 80 mm bucket with zero seasonal carryover into drydowns | `soil_capacity_response` (`drydown_carryover` / `storage_carryover`) |
| `reference_soil_repartition` | Exact single-run and paired budgets ($R = 0$), valid bounds, $E \le \mathrm{PET}$, $>40\%$ cumulative $\Delta E$, and $>15\%$ rainless drydown $\Delta E$ — achieved over a fixed 80 mm bucket by redirecting dry-day baseflow and wet-day runoff from `mrro` to `evspsbl` ($\Delta E = -\Delta Q$) at bit-identical storage trajectories | `soil_capacity_response` (`storage_carryover` alone) |

`tests/test_soil_capacity_response.py` pins which internal subcheck of
`soil_capacity_response` each negative control trips.

## Reproducing

```bash
ht validate
ht gate --probe mass/soil-capacity-response
pytest -q tests/test_soil_capacity_response.py
```
