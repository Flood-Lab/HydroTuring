# momentum/flood-amplitude-celerity

## Physics

In a prismatic open channel governed by the 1D Saint-Venant equations with
Manning friction, wave celerity rises with water depth and discharge
($c = dQ/dA \propto Q^{2/5}$ in the wide-channel limit; Lighthill & Whitham
1955). Unlike steady-state base-flow scaling (`momentum/wave-celerity-bounds`)
or bed-geometry scaling (`momentum/slope-roughness-monotonicity`), this probe
holds the **entire reach geometry** $(B, S_0, n, L)$ and the **settled base
flow** $Q_0$ byte-identical across both runs and varies only the **flood-wave
amplitude** above $Q_0$:

- `small_wave`: $Q_{\text{in}}(t) = Q_0 + 0.15\,Q_0\,\phi(t)$
- `large_wave`: $Q_{\text{in}}(t) = Q_0 + 3.00\,Q_0\,\phi(t)$

where $\phi(t)$ is a smooth 49-hour Gaussian flood wave ($\sigma = 8\,\mathrm{h}$)
preceded by 20 days of constant base flow spinup so routers starting from an
empty channel settle cleanly before scoring.

Integrating 1D continuity $\partial_t A + \partial_x Q = 0$ weighted by time
$t$ over the passage of a volume-conserving flood wave yields the exact
finite-amplitude centroid travel time in the kinematic limit:

$$T_{\text{kin}}(Q_{\text{in}}) = L \cdot \frac{\int \left[A_n(Q_{\text{in}}(t)) - A_n(Q_0)\right] dt}{\int \left[Q_{\text{in}}(t) - Q_0\right] dt},$$

where $A_n(Q) = B\,h_n(Q; B, S_0, n)$ is the exact rectangular Manning normal
cross-sectional area (with full wetted perimeter $B + 2 h_n$, no wide-channel
approximation). Taking the speed ratio between the two waves cancels reach
length $L$ identically:

$$R_{\text{exp}} = \frac{T_{\text{kin}}(\text{small})}{T_{\text{kin}}(\text{large})} > 1.$$

Over the probe's sampling box ($B \in [22, 38]\,\mathrm{m}$,
$L \in [25, 40]\,\mathrm{km}$, $S_0 \in [5\times 10^{-4}, 10^{-3}]$,
$n \in [0.025, 0.040]$, $Q_0 \in [12, 24]\,\mathrm{m^3\,s^{-1}}$), peak Froude
numbers stay strictly subcritical ($Fr_{\max} < 0.45$) and $R_{\text{exp}}$
lies in $[1.22, 1.26]$ — a ~23% nonlinear speedup.

## Scoring

- **Precondition** (`pulse_volume`, `all_variants: true`): on both waves,
  pre-pulse outflow settles within 1% of $Q_0$ and total excess outflow volume
  matches total excess inflow volume within 5%.
- **Paired criterion** (`flood_amplitude_celerity`):
  1. Verifies byte-identical static geometry, identical base inflow $Q_0$,
     identical pulse centroid, and strictly larger flood volume on `large_wave`.
  2. Verifies finite `dis` and positive centroid travel time $> 0.25\,\mathrm{h}$
     on both variants.
  3. Verifies strict nonlinear speedup: $R_{\text{obs}} = T_{\text{small}} / T_{\text{large}} > 1.02$.
  4. Verifies quantitative Manning finite-amplitude scaling:
     $|R_{\text{obs}} / R_{\text{exp}} - 1| \le 0.05$.

## Discrimination

The independent 1D finite-volume Saint-Venant reference
(`reference_saint_venant`, which never evaluates or inverts Manning's formula)
passes 100/100 fresh seeds (`2000..2099`) with speed-ratio residual in
$[-0.22\%, -0.02\%]$ (more than $22\times$ inside the 5% tolerance) and
maximum volume error $0.001\%$. Four purpose-built `must_fail_only` baselines
isolate every failure mode across 100/100 fresh seeds:

- `reference_linear_celerity_router`: exact Manning base-flow celerity $c(Q_0)$
  with constant translation speed. Verified to **pass** both
  `momentum/slope-roughness-monotonicity` and `momentum/passive-reach-attenuation`,
  yet yields $R_{\text{obs}} = 1.000$ and fails `flood_amplitude_celerity` alone.
- `reference_inverted_amplitude_router`: conservative nonlinear kinematic
  router whose celerity decreases with discharge ($R_{\text{obs}} \approx 0.77 < 1$),
  failing `flood_amplitude_celerity` alone.
- `reference_linear_q_celerity`: conservative nonlinear kinematic router with
  $c(Q) \propto Q^1$ instead of Manning's $Q^{2/5}$. Gets the right speedup
  direction ($R_{\text{obs}} \approx 1.70 > 1$) yet fails the 5% Manning
  scaling bound on `flood_amplitude_celerity` alone.
- `reference_amplitude_leaky_router`: exact Manning nonlinear wave speed
  (clears `flood_amplitude_celerity`) with a silent 10% excess-volume leak,
  failing `pulse_volume` alone.

Because `requires` matches `momentum/wave-celerity-bounds`,
`momentum/slope-roughness-monotonicity`, and `momentum/passive-reach-attenuation`,
all catchment-only models are cleanly `N/A`, while the three prescribed-inflow
channel routers (`mizuroute`, `rvic`, `wflow_sbm`) are scored.
