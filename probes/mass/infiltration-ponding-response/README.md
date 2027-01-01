# `mass/infiltration-ponding-response`

**Question.** When a steady rainstorm falls onto a dry, warm soil column at a
rate and depth that exceed its wetting capacity, does the model transition from
early wetting-front infiltration to accelerating late-storm runoff, yield a
higher event runoff ratio than a sub-ponding storm of the same duration, and
conserve rainfall mass separately across every storm and recession phase?

## Physics

In the Green-Ampt infiltration law (Green & Ampt 1911), cumulative infiltration
$F(t)$ into an initially dry soil column with wetting-front suction head
$\psi_f$, moisture deficit $\Delta\theta$, and saturated hydraulic conductivity
$K_s$ obeys

$$
f_p(t) = K_s \left(1 + \frac{\psi_f \Delta\theta}{F(t)}\right), \qquad
F(t) - F_0 - \psi_f \Delta\theta \ln\!\left(\frac{F(t) + \psi_f \Delta\theta}{F_0 + \psi_f \Delta\theta}\right) = K_s (t - t_p).
$$

Before time to ponding $t_p$, all incoming rain infiltrates ($f(t) = i$,
$F(t) = i t$, surface ponding runoff $= 0$). Once cumulative wetting lowers
$f_p(t)$ below the steady rainfall intensity $i$, surface ponding begins,
infiltration rate decreases monotonically toward $K_s$, and the runoff fraction
$q(t) / i = 1 - f(t)/i$ rises through the storm. The same qualitative
wetting-to-ponding transition governs Richards infiltration, variable
infiltration capacity (VIC/HBV/FLEX), SAC-SMA tension-vs-free water, and
saturation-excess bucket hydrology:

1. **Phase-resolved rainfall mass conservation.** Over every contiguous phase
   (`pre_storm`, `early_storm`, `late_storm`, `recession`) on both variants,
   rainfall must equal runoff plus evaporation plus total reported storage
   change without opposite-sign cancellation between phases:
   $$
   R_{\text{phase}} = \sum_{t \in \text{phase}} P_t - \sum_{t \in \text{phase}} (E_t + Q_t) - \Delta S_{\text{phase}}.
   $$
2. **Cumulative wetting-front infiltration monotonicity.** During `early_storm`
   of the `ponding` variant, net infiltration $F_{\text{early}} = \Delta S_{\text{early}} + E_{\text{early}}$
   must absorb at least 15% of early rainfall, cumulative storm infiltration
   $F_{\text{early}} + F_{\text{late}}$ must not drop below early infiltration
   beyond a 5% baseflow-drainage allowance, and the late-storm infiltration
   fraction must fall strictly below the early-storm infiltration fraction.
3. **Within-storm wetting-front acceleration.** Because `early_storm` and
   `late_storm` carry identical constant rainfall intensity $i_{\text{pond}}$,
   the late-storm runoff ratio $C_{\text{late}} = Q_{\text{late}} / P_{\text{late}}$
   must exceed the early-storm runoff ratio $C_{\text{early}} = Q_{\text{early}} / P_{\text{early}}$
   by at least `0.08`.
4. **Sub-ponding to ponding threshold jump.** Over the storm plus a five-day
   routing tail (`early_storm` + `late_storm` + first 5 days of `recession`),
   the heavier `ponding` storm must produce a strictly higher event runoff
   ratio than the lighter `sub_ponding` storm by at least `0.10`:
   $$
   \Delta C_{\text{jump}} = \frac{Q_{\text{pond,win}}}{P_{\text{pond}}} - \frac{Q_{\text{sub,win}}}{P_{\text{sub}}} \ge 0.10.
   $$

## What this discriminates

- **Linear reservoir (`reference_linear_infiltrator`)**: conserves water
  exactly in every phase and even accelerates runoff within a constant-rate
  storm, yet fails `infiltration_ponding` alone because linearity forces
  $C_{\text{pond}} - C_{\text{sub}} \le 0$.
- **Constant $\phi$-share partition (`reference_constant_phi`)**: conserves
  water exactly in every phase, yet fails `infiltration_ponding` alone because
  both within-storm acceleration and the ponding intensity jump vanish.
- **Inverted ponding (`reference_ponding_inverted`)**: conserves water exactly
  in every phase, yet routes a smaller fraction of heavy rain than light rain,
  failing `infiltration_ponding` alone.
- **Phase-cancelling infiltration leak (`reference_phase_cancelling_infilt`)**:
  passes whole-record closure and `infiltration_ponding`, yet hides a 25%
  early-storm wetting loss behind an equal recession return, failing
  phase-segmented `closure` alone.

## Baselines

- **Must pass:** `reference_bucket`, `flex_lumped`, `flex_topo`,
  `sacsma_snow17`, `reference_green_ampt`.
- **Must fail only:** `reference_linear_infiltrator` (`infiltration_ponding`),
  `reference_constant_phi` (`infiltration_ponding`),
  `reference_ponding_inverted` (`infiltration_ponding`),
  `reference_phase_cancelling_infilt` (`closure`).
- **Additional must fail:** `reference_leaky` (`closure`),
  `reference_cheater` (`infiltration_ponding`).
