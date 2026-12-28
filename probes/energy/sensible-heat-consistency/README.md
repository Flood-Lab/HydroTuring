# `energy/sensible-heat-consistency`

Sensible heat connects surface temperature to atmospheric heat exchange. A
model can close both its surface and soil energy budgets while reporting a
bulk conductance, aerodynamic surface temperature and sensible heat flux that
come from different exchange calculations or timestamps.

This probe drives a warm, dry, snow-free bare-soil column with 120 hourly rows
(48 h spinup plus 72 h scored) of diurnal shortwave radiation, downward
longwave radiation, air temperature and varying wind. Each model retains its
own aerodynamic resistance and stability scheme and reports two native solver
diagnostics alongside `hfss`:

- `sensible_heat_conductance` [W m⁻² K⁻¹]: interval-mean native
  `rho * cp / r_ah` using the same integration weights as `hfss`.
- `ts_sensible` [K]: conductance-weighted aerodynamic surface temperature from
  the native exchange calculation.

## Criterion

For each scored interval $i$ with forcing air temperature $T_{a,i} = \mathrm{tas}_i + 273.15$,

$$
R_i = \overline{H}_i - \bar{g}_i (T_{s,g,i} - T_{a,i}),
\qquad
|R_i| \le \max\bigl(0.05\,|\bar{g}_i (T_{s,g,i} - T_{a,i})|,\; 2\ \mathrm{W\,m^{-2}}\bigr).
$$

In addition, every 24-hour diurnal cycle in the scored window must contain at
least one interval where $|\bar{g}_i (T_{s,g,i} - T_{a,i})| > 40\ \mathrm{W\,m^{-2}}$
so a constant air-temperature surface with zero sensible heat fails as
uninformative.

## Baselines

- `reference_sensible_heat` (**must pass**): bare dry slab with wind-dependent
  bulk conductance and nonlinear radiative surface solve integrated with RK4.
- `reference_half_conductance` (**must fail**): retains exact fluxes and
  temperatures while reporting half the native conductance.
- `reference_double_conductance` (**must fail**): retains exact fluxes and
  temperatures while reporting twice the native conductance.
- `reference_zero_sensible` (**must fail**): reports air temperature as
  `ts_sensible` and zero sensible heat, failing the diurnal excitation check.

Independent physical validation on compiled NCAR Noah-MP v5.2.1 (`cd96df4` /
`17751dc`) is documented in
[`docs/noahmp-sensible-heat-validation.md`](../../../docs/noahmp-sensible-heat-validation.md).
