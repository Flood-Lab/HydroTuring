# `energy/vpd-evaporative-response`

**Question.** Over a warm, snow-free bare wet surface under byte-identical
downward radiation, air temperature, pressure, and rainfall, does increasing
vapor pressure deficit (VPD) raise evaporation and latent heat flux, lower
sensible heat flux, cool the surface, and obey First-Law energy balance, and
does increasing wind speed at dry VPD further boost aerodynamic evaporation
while reducing the sum of non-latent energy sinks?

## Physics

In the coupled Penman-Monteith / surface-energy-balance equations (Penman 1948;
Monteith 1965), air at temperature $T_a$, pressure $p_s$, and specific humidity
$q_a$ carries saturation vapor pressure (Clausius-Clapeyron / Magnus-Tetens)

$$
e_s(T_a) = 610.94 \exp\!\left(\frac{17.625\,T_a}{T_a + 243.04}\right), \qquad
e_a = \frac{q_a\,p_s}{\varepsilon_w + (1 - \varepsilon_w)\,q_a}, \qquad
\mathrm{VPD} = e_s(T_a) - e_a > 0,
$$

and balances absorbed radiation against outgoing longwave, sensible, latent,
and ground heat fluxes:

$$
(1 - \alpha)\,R_{s\downarrow} + R_{l\downarrow}
= R_{l\uparrow}(T_s) + H(T_s) + \lambda E(T_s) + G(T_s),
$$

where $R_{l\uparrow} = \varepsilon \sigma T_s^4 + (1 - \varepsilon) R_{l\downarrow}$,
$H = \rho_a c_p (T_s - T_a) / r_a(u)$, and
$\lambda E = \frac{\rho_a c_p}{\gamma}\frac{e_s(T_s) - e_a}{r_a(u) + r_s}$.

Because all three variants (`humid`: RH 0.85, $u = 1.5\,\text{m s}^{-1}$;
`dry_air`: RH 0.35, $u = 1.5\,\text{m s}^{-1}$; `windy_dry`: RH 0.35,
$u = 5.0\,\text{m s}^{-1}$) receive **byte-identical** $R_{s\downarrow}$,
$R_{l\downarrow}$, $T_a$, $p_s$, and nightly rainfall:

1. **Clausius-Clapeyron & forcing positivity.** Every scored hour obeys
   $0 < e_a < e_s(T_a)$ ($\mathrm{VPD} > 0$), with
   $\overline{\mathrm{VPD}}_{\text{dry}} \ge 2.5\,\overline{\mathrm{VPD}}_{\text{humid}}$
   and $\overline{u}_{\text{windy}} \ge 2.0\,\overline{u}_{\text{dry}}$.
2. **Albedo-free differential First-Law energy balance.** Taking differences
   between any two variants cancels the unknown surface shortwave albedo
   $(1 - \alpha)\,R_{s\downarrow}$ and identical $R_{l\downarrow}$, yielding
   $$
   \overline{\Delta(\mathrm{hfls} + \mathrm{hfss} + \mathrm{hfg} + \mathrm{rlus})} \approx 0
   $$
   within `max(15% * |d_hfls|, 5 W m-2)` on both (`dry_air - humid`) and
   (`windy_dry - dry_air`).
3. **VPD evaporative cooling (`dry_air` vs `humid` at fixed wind).**
   Drier air must raise mean latent heat flux by at least `+10 W m-2` (and
   positive mean `evspsbl`), lower mean sensible heat flux by at least
   `-3 W m-2`, cool mean skin temperature `ts` by at least `-0.25 K`, and
   remain bounded above by `2.5x` the open-water Penman aerodynamic increment.
4. **Wind aerodynamic enhancement (`windy_dry` vs `dry_air` at fixed dry VPD).**
   Higher wind speed reduces aerodynamic resistance $r_a(u)$, which must raise
   mean latent heat flux by at least `+8 W m-2` (and positive mean `evspsbl`)
   while reducing the sum of non-latent surface sinks
   $\overline{\Delta(\mathrm{hfss} + \mathrm{hfg} + \mathrm{rlus})} < 0$.
   (The sign of $\Delta H$ alone depends on surface resistance $r_s$ and is
   therefore deliberately left unconstrained.)

## Process note on `must_pass`

The four bundled conceptual water-only models (`reference_bucket`,
`flex_lumped`, `flex_topo`, `sacsma_snow17`) do not emit surface energy fluxes
or skin temperature and are `N/A (INCOMPLETE)`. The probe's `must_pass`
baseline is `reference_penman_monteith` (a coupled nonlinear Newton-Raphson
Penman-Monteith + Stefan-Boltzmann + soil-slab solver), and unit tests in
`tests/test_vpd_evaporative_response.py` independently verify a multi-resistance
sweep across $r_s \in \{0, 40, 120\}\,\text{s m}^{-1}$ and bulk transfer
coefficients $C_H \in \{0.003, 0.006\}$. Among the 32 evaluated models, only
`noahmp` declares `rsds, rlds, sfcWind, huss, ps`, `eps`, and all required
energy/water outputs at `PT1H`; the remaining 31 models are archived as `N/A`.

## What this discriminates

- **VPD- and wind-blind Priestley-Taylor surface (`reference_vpd_blind`)**:
  closes water, latent-heat, and gray-body radiation budgets exactly, yet
  ignores `huss` and `sfcWind`; fails `penman_monteith_vpd_response` alone.
- **Wind-blind Penman-Monteith (`reference_wind_blind`)**: responds accurately
  to VPD (`huss`) and passes all preconditions, yet hardcodes aerodynamic wind
  speed; fails `penman_monteith_vpd_response` alone.
- **VPD-inverted surface (`reference_vpd_inverted`)**: closes every single-run
  budget exactly, yet evaporates more in humid air than dry air; fails
  `penman_monteith_vpd_response` alone.
- **Unbalanced differential energy head (`reference_pm_energy_unbalanced`)**:
  passes `closure`, `forcing_fidelity`, `flux_identity`, and
  `radiative_identity` to machine precision while keeping `hfss, hfg, rlus, ts`
  frozen across variants; fails differential First-Law energy balance in
  `penman_monteith_vpd_response` alone.
