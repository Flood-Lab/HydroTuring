# `momentum/channel-routing-mass`

**Question.** When a prescribed flood wave passes through a single prismatic
reach, does the reach control volume close mass separately across base flow,
storage fill, and storage drainage, remain Courant-Peclet passive, obey
Little's Law between channel storage and hydrograph moments at the Manning
wave-celerity scale, and hold more water for longer when bed roughness rises?

## Physics

For a single reach with no lateral catchment inflow (`pr = 0`, `pet = 0`),
volume conservation over any phase $[t_a, t_b]$ requires

$$
\sum_{t=t_a}^{t_b} Q_{\text{in}}(t)\,\Delta t
- \sum_{t=t_a}^{t_b} Q_{\text{out}}(t)\,\Delta t
- \bigl(S_{\text{ch}}(t_b) - S_{\text{ch}}(t_a^-)\bigr) = 0,
$$

where channel storage is converted from catchment-equivalent depth via
$S_{\text{ch}} = \text{channel}_{\text{mm}} \cdot 10^3 \cdot A_{\text{km}^2}$.

Whole-record or even phase-resolved mass closure alone can still be satisfied
by a closes-by-construction adapter that sets
$S_{\text{ch}} = S_0 + \operatorname{cumsum}((Q_{\text{in}} - Q_{\text{out}})\,\Delta t)$
on an unphysical hydrograph, or by an unstable single-step Muskingum scheme
with $C_0 < 0$ whose outflow dips below base flow. The paired criterion
`channel_routing_mass` closes all three loopholes simultaneously:

1. **Phase-segmented control-volume closure (`closure`)**: verifies
   inflow-outflow-storage balance with `denominator: sum_inflow`,
   `sinks: [dis]`, `sources: []`, `states: [channel]`, and
   `segment_column: _phase` (`pre_flood`, `fill`, `drain`) within `2%` on both
   `reference` and `rough`.
2. **Passive Courant-Peclet stability**: on both reaches, `channel >= 0`,
   outflow never dips below pre-flood base flow by more than `7%` of flood
   amplitude, outlet peak never exceeds inlet peak by more than `5%` of flood
   amplitude, and channel storage never dips below pre-flood storage by more
   than `7%` of flood volume.
3. **Discrete Little's Law & Manning wave-celerity bracket**: summing exact
   continuity by parts over the flood-and-drain window $[0, K-1]$ yields the
   identity
   $$
   \sum_{k=0}^{K-1} \bigl(S_k - S_{\text{init}}\bigr)\,\Delta t
   = \sum_{k=0}^{K-1} (K - k)\,\bigl(Q_{\text{in},k} - Q_{\text{out},k}\bigr)\,\Delta t^2,
   $$
   which holds regardless of small end-of-record storage drift. The positive
   storage residence time
   $\tau_S^+ = \sum \max(S_k - S_{\text{init}}, 0)\,\Delta t / V_{\text{flood}}$
   must lie inside the Manning kinematic-wave celerity bracket
   $[0.65\,L/c(Q_{\text{peak}}),\; 1.35\,L/c(Q_0)]$, where
   $c(Q) = dQ/dA$ is evaluated from rectangular Manning hydraulics. This bracket
   accommodates both nonlinear diffusive/kinematic routers (`mizuroute`,
   `wflow_sbm`, Muskingum-Cunge, Saint-Venant) and baseflow-linearized routers
   (`rvic`).
4. **Roughness-driven storage and travel-time monotonicity**: increasing bed
   roughness by `1.8x` (Manning travel-time factor $\approx 1.8^{0.6} \approx 1.42$)
   must raise storage residence time by at least `1.15x`, strictly raise peak
   excess channel storage $\Delta S_{\max,\text{rough}} > \Delta S_{\max,\text{ref}}$,
   and not amplify the outlet peak above the smoother reach beyond `3%` of
   inflow amplitude.

## Process note on `must_pass`

The four bundled lumped physical models (`reference_bucket`, `flex_lumped`,
`flex_topo`, `sacsma_snow17`) do not consume prescribed river inflow `q_in` or
report reach storage `channel`, so they are `N/A (INCOMPATIBLE)` here. The
probe's `must_pass` baseline is therefore `reference_muskingum_cunge` (an exact
conservative sub-reached diffusive-wave / Muskingum-Cunge solver), while unit
tests in `tests/test_channel_routing_mass.py` independently verify both a
classical three-point Muskingum-Cunge scheme (`C0, C1, C2 >= 0`, `X in [0, 0.5]`)
and a baseflow-linearized Hayami impulse-response convolution router. Three
containerized evaluated models (`mizuroute`, `rvic`, `wflow_sbm`) declare
`q_in`, `dis`, `channel`, and reach geometry at `PT1H` and are eligible for the
cluster sweep; the other 29 evaluated models are archived as `N/A`.

## What this discriminates

- **Mass-leaky reach (`reference_reach_mass_leaky`)**: loses 8% of routed
  outflow; caught by `closure`.
- **Phase-cancelling channel storage bias (`reference_cancelling_channel_bias`)**:
  closes the whole record to `0.000%` and preserves Little's Law, yet biases
  channel storage at the `fill`/`drain` boundary; fails `closure` alone.
- **Unstable single-step Muskingum (`reference_unstable_muskingum`)**:
  conserves mass to machine precision (`0.000%` closure in every phase), yet
  violates Courant-Peclet passivity ($C_0 < 0$) with an unphysical pre-rise dip
  and negative storage excursion; fails `channel_routing_mass` alone.
- **Closes-by-construction storage cheat (`reference_storage_cheat_router`)**:
  reports an arbitrary one-hour-lag hydrograph and sets
  `channel = S0 + cumsum((q_in - dis) * dt)` so `closure` passes to `0.000%`,
  yet fails `channel_routing_mass` alone on the Manning wave-celerity bracket
  and roughness monotonicity.
- **Roughness-blind router (`reference_roughness_blind_router`)**: conserves
  mass exactly and obeys Manning celerity on `reference`, yet ignores
  `manning_n` on `rough`; fails `channel_routing_mass` alone.
