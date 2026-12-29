# mass/runoff-convexity-response

## Physics

Under fixed evaporative demand $E_p$ and warm snow-free weather, steady
catchment water partitioning across climates obeys the Budyko water-energy
balance (Budyko 1974): as precipitation $P$ increases from the water-limited
regime ($P \ll E_p$, where nearly every millimetre of rain evaporates) through
the transition ($P \approx E_p$) into the energy-limited regime ($P > E_p$,
where evaporation approaches the demand ceiling and additional rain must run
off), actual evaporation $E(P)$ is strictly **concave** and runoff $Q(P)$ is
strictly **convex**:

$$\frac{\partial^2 Q}{\partial P^2} > 0, \qquad \frac{\partial^2 E}{\partial P^2} < 0.$$

This probe turns that convexity law into a parameter-free three-point forcing
counterfactual. After an identical 365-day spinup, three four-year daily runs
share byte-identical warm snow-free air temperature (`tas` in $[16, 22]\,^\circ\mathrm{C}$),
constant daily potential evaporation (`pet` in $[3.4, 4.0]\,\mathrm{mm\,day^{-1}}$),
catchment attributes, and storm arrival calendar, while scored daily
precipitation is scaled symmetrically:

| Variant | Precipitation scaling | Regime |
| --- | --- | --- |
| `high` | $1.75\,P_{\text{mid}}$ | Energy-limited humid ($\phi = E_p / P \approx 0.42\text{–}0.52$) |
| `mid` | $1.00\,P_{\text{mid}}$ | Transitional ($\phi \approx 0.74\text{–}0.91$) |
| `low` | $0.25\,P_{\text{mid}}$ | Water-limited semi-arid ($\phi \approx 2.96\text{–}3.64$) |

At every scored timestep, the discrete second difference of precipitation
vanishes identically:

$$\Delta^2 P(t) = P_{\text{high}}(t) - 2 P_{\text{mid}}(t) + P_{\text{low}}(t) = 0, \qquad \Delta P = P_{\text{high}} - P_{\text{mid}} = P_{\text{mid}} - P_{\text{low}} > 0.$$

## Scoring

Preconditions:

- `closure` (`all_variants: true`, 5% of `sum_pr`) and `forcing_fidelity`
  (`all_variants: true`, `pr` within `1e-6`) hold on all three variants.
- `non_degenerate` is evaluated on the wet control (`high`, `runoff_ratio: [0.0, 0.98]`,
  `min_flux_cv: 0.1`, `cv_variables: [mrro]`), without an artificial runoff
  floor or `et_plausible` ceiling that can falsely fail physical models with
  elevated canopy evaporation ratios.

Paired criterion `runoff_convexity_response`:

1. **Triplet integrity**: identical scored lengths, identical `tas` and `pet`
   within `1e-6`, equal positive forcing steps $\Delta P_+ = \Delta P_- = \Delta P$
   within `1e-6`, and finite values in every read flux, optional `gwex`, and
   reported water store (including the pre-window initial state).
2. **Second-order differential mass closure**: summing all reported water
   stores $S$ and optional external exchange $G = \sum \mathrm{gwex}$,
   $$R_{\text{curv}} = \Delta^2 P + \Delta^2 G - \Delta^2 E - \Delta^2 Q - \Delta^2(\Delta S)$$
   must satisfy $|R_{\text{curv}}| \le \max(0.05\,\Delta P,\; 1.0\,\mathrm{mm})$.
3. **Runoff convexity** (net of extra second-order external exchange import):
   $$\kappa_Q = \frac{\Delta^2 Q - \max(\Delta^2 G, 0)}{\Delta P} = \frac{Q_{\text{high}} - Q_{\text{mid}}}{\Delta P} - \frac{Q_{\text{mid}} - Q_{\text{low}}}{\Delta P} - \frac{\max(\Delta^2 G, 0)}{\Delta P} \ge 0.05.$$
4. **Evaporation concavity**:
   $$\kappa_E = \frac{\Delta^2 E}{\Delta P} = \frac{E_{\text{high}} - E_{\text{mid}}}{\Delta P} - \frac{E_{\text{mid}} - E_{\text{low}}}{\Delta P} \le -0.05.$$

No upper ceiling is imposed on $\kappa_Q$, because a tighter soil threshold or
sharper Budyko shape parameter legitimately yields stronger convexity while
conserving mass.

## Why this discriminates beyond existing probes

Monotone precipitation scaling (`mass/precipitation-counterfactual`) checks that
adding or removing rain moves both evaporation and runoff in the same direction
and closes the paired delta. A **linear** storage-ET reservoir
($dS/dt = P - (\alpha\,\mathrm{PET} + k_q)S$) closes water mass to machine
precision, passes `mass/precipitation-counterfactual`, and passes seasonal
`mass/rain-demand-timing`, yet satisfies temporal and amplitude superposition
($\kappa_Q = \kappa_E = 0$) and fails here.

Three conservative or near-closed `must_fail_only` baselines isolate each
failure mode while passing every precondition:

- `reference_linear_partition`: exact linear storage-ET reservoir ($\kappa_Q = 0, \kappa_E = 0$);
  verified to pass `mass/precipitation-counterfactual` and `mass/rain-demand-timing`.
- `reference_concave_partition`: exact conservative saturating-runoff bucket
  that routes small showers directly to runoff and infiltrates heavy storms
  into an evaporating store ($\kappa_Q < 0, \kappa_E > 0$).
- `reference_curvature_leaky`: passes 5% single-run `closure` on every variant
  and exhibits physical convexity, yet hides a mid-moisture sink that violates
  the zero-forcing second-order differential budget $|R_{\text{curv}}| \le 0.05\,\Delta P$.

Across 100 fresh seeds (`1000..1099`), all four canonical physical models
(`reference_bucket`, `flex_lumped`, `flex_topo`, `sacsma_snow17`) pass 100/100
seeds with wide margins ($\kappa_Q \in [0.207, 0.704]$, $\kappa_E \in [-0.694, -0.210]$),
while all three `must_fail_only` controls (`reference_linear_partition`,
`reference_concave_partition`, `reference_curvature_leaky`) fail 100/100 seeds
strictly on `runoff_convexity_response` alone.
