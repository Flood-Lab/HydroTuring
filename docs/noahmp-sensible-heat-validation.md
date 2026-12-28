# Noah-MP sensible heat validation

The complete HRLDAS/Noah-MP model (pinned upstream HRLDAS `cd96df4` and Noah-MP
v5.2.1 `17751dc`) was compiled with GNU Fortran 16.2.0 and NetCDF-Fortran 4.6.4
and run on all five official gate seeds exported from
`energy/sensible-heat-consistency`. Its native bare-ground output passed
`sensible_heat_identity` on every seed with residuals at single-precision
rounding (`<= 5.66e-4 W m-2` against a `>= 2 W m-2` allowance). Halving or
doubling the reported bulk conductance caused every seed to fail.

## Driver extension and exact invariance

Two read-only diagnostic columns were added to `models/noahmp/ht_noahmp_driver.F90`
right after `call NoahmpMain(noahmp)` using upstream's native variables from
`SurfaceEnergyFluxBareGroundMod.F90` and `ConstantDefineMod.F90`:

- `SensibleHeatConductance` (col 50): `DensityAirRefHeight * ConstHeatCapacAir / ResistanceShBareGrd` [W m⁻² K⁻¹]
- `SensibleConductanceTimesTs` (col 51): `SensibleHeatConductance * TemperatureGrdBare` [W m⁻²]

Over multi-step rows (`steps_per_row > 1`), `hold_row` averages both columns
with the same uniform weights as `HeatSensibleSfc`, and `ht_adapter.py` forms
`sensible_heat_conductance` and conductance-weighted
`ts_sensible = SensibleConductanceTimesTs / SensibleHeatConductance`. For
hourly rows (`steps_per_row == 1`), `ts_sensible` equals `TemperatureGrdBare`
directly.

Running both the unmodified 49-column driver and the extended 51-column driver
through `ht_adapter.py` on all five gate seeds produced exact equality across
all 16 original CSV output columns (`max_abs_diff = 0.0` on every seed). The
extended adapter was also verified on `mass/catchment-closure` (4,015 daily
vegetated rows), `energy/radiation-consistency` (768 hourly rows), and
`energy/soil-heat-storage-consistency` (96 hourly rows), producing finite
physical diagnostics on every step.

## Measured results across all five gate seeds

All five cases ran 120 hourly native Noah-MP steps (48 h spinup + 72 h scored)
with `canopy_capacity_mm = 0.0` (MODIS barren class 16), `soil_porosity = 0.464`,
and `soil_water_content_initial = 0.005`.

| Gate seed | All 16 original columns exact equal | Max \|residual\| [W m⁻²] | Worst slack (<= 1.0) | Min diurnal peak (> 40 W m⁻²) | Normal output | Half conductance (0.5x) | Double conductance (2.0x) | Upward / downward hours |
| --- | :---: | ---: | ---: | ---: | :---: | :---: | :---: | :---: |
| `1323832070` | yes | 0.000426 | 0.000112 | 143.48 | PASS | FAIL (20.00) | FAIL (10.00) | 27 / 39 |
| `1830784184` | yes | 0.000509 | 0.000152 | 161.57 | PASS | FAIL (20.00) | FAIL (10.00) | 27 / 42 |
| `190252651`  | yes | 0.000425 | 0.000130 | 238.89 | PASS | FAIL (20.00) | FAIL (10.00) | 33 / 39 |
| `697204765`  | yes | 0.000415 | 0.000207 | 134.35 | PASS | FAIL (20.00) | FAIL (10.00) | 27 / 45 |
| `1204156879` | yes | 0.000566 | 0.000115 | 129.60 | PASS | FAIL (20.00) | FAIL (10.00) | 30 / 40 |
