# Froude similarity of routed floods

[Proposal #273](https://github.com/Flood-Lab/HydroTuring/issues/273) asks
whether a conservative model can get mean travel time right and still
spread a pulse over the wrong time scale. The test compares two outlet
responses of the same model. No channel storage or reference discharge
is supplied to the criterion.

## Applicable physics

Consider a wet, prismatic rectangular open channel with Manning friction,
geometrically similar downstream boundaries, no controls and no lateral
inflow. For cross-section area A, velocity u, flow Q, depth h and hydraulic
radius R, the one-dimensional Saint-Venant equations give

    ∂t A + ∂x Q = 0
    ∂t u + u ∂x u + g ∂x h = g (S0 − Sf)
    Sf = n² u |u| / R^(4/3)

Multiply all lengths by λ, hold bed slope and gravity fixed, and multiply
time and velocity by √λ. Area scales by λ² and discharge by λ^(5/2).
Manning n scales by λ^(1/6), so the exponent in Sf is 1/3 + 1 − 4/3 = 0.
The velocity equation is unchanged. Both continuity terms acquire the
same factor λ^(3/2). This is an undistorted Froude model, with no wide
channel approximation. See the [USACE scale ratios](https://www.mvr.usace.army.mil/programs/nesp/related-documents-info/fileid/292225/#page=9).

## Two experiments

After 20 days of constant spinup each arm supplies ten days of hourly
means. Both have zero precipitation and PET. The base reach has length
80 m times an integer from 125 to 175, width 38–54 m, bed slope
0.00050–0.00085 and n of 0.029–0.036 s m⁻¹ᐟ³. A wet base Q0 of
10–14 m³/s supports one raised-cosine pulse with amplitude α Q0, where
α is 0.45–0.90. It starts after 12 h, rises for 20–30 h and falls for
36–46 h. Both durations are integral hours.

At λ = 4 the prescribed input doubles its duration and gains a factor of
32 in discharge. Repeat each base interval twice without interpolation.
The catchment area, ancillary to prescribed routing, grows by 16.
Use the first 120 base hours and all 240 scaled hours. Check the rest of
the base record for late water. Equal spinup durations establish the
settled states independently. Both pre-event plateaus must be settled.

## What is measured

Subtract each outlet's pre-event mean (12 or 24 h) from its hourly
discharge to obtain b and c, in m³/s. For 0 ≤ j < 120,

    e[j] = (c[2j] + c[2j+1]) / 64 − b[j]        [m³/s]
    D = 3600 Σ (q_in,base[j] − Q0)               [m³]
    E = 3600 Σ |e[j]| / D                       [dimensionless]

Pairwise averaging preserves interval volume. There is no fitted phase
or amplitude. Midpoint samples on each unit-amplitude raised-cosine
limb of N hours sum to N/2 by reflection. Thus D is exactly
1800 Q0 α (rise + fall) in [453600, 1723680] m³. The scaled input
volume is 64 D. A missing or malformed pulse is a case error.

* `similarity_response` requires finite nonnegative discharge and every
  pre-event sample within 1% of Q0 in its own arm. Signed event volume must
  agree with prescribed excess volume within 5%. Absolute residual volume
  over the last 12/24 matched hours and any padding must be at most 1%
  of that input volume. The signed centroid lag must be at least 0.25 h
  in each arm. This guard separates a resolved reach response from inlet
  copying. It does not establish pointwise causality.
* `froude_similarity` requires E ≤ 0.05. Absolute deviations are integrated
  before cancellation. Five percent allows for hourly sampling and numerical
  diffusion. In nine pilot pairs the largest discrepancy was 3.37% for RVIC,
  0.73% or less for mizuRoute and 0.33% or less for Wflow.sbm. A separate
  24 h pulse experiment in the hourly RVIC kernel exceeded 7%. The tolerance
  is specific to the broad single pulses above.

## Controls and limitations

The four common catchment baselines lack this prescribed reach process.
Following the [domain exception](../../../docs/writing-a-probe.md#baselines),
the gate uses `reference_saint_venant` and a submitted physical router
must also pass in the archive. The solver's 64-cell initialization precedes
a transient grid with exactly 80 m spacing in both arms (125–175 vs.
500–700 cells). Relative resolution differs. On seed 993881227 a separate
160/80/40 m spacing sweep gave E of 0.452/0.216/0.103%.

Both negative controls conserve volume and should fail only the shape test.
A fixed 1 m/s wave takes four times as long instead of twice as long.
The [two-path control](../../../models/reference_split_delay/README.md)
delays F(Q) = L A_normal(Q) / T by a fixed T = 28 h (seconds in the formula)
and bypasses the rest. Its small-signal delay T F′(Q) = L/(dQ/dA) passes
the existing [wave-speed check](../wave-celerity-bounds) while its dispersion
breaks similarity. It failed the shape test on 109 pilot pairs (8.11–17.70%).

This is a necessary symmetry. A wrong speed that scales correctly can pass.
Even a fixed delay of 0.5 or 1 h in both reaches can pass. The timing
error is small relative to the 56–76 h pulse. The same 1 h delay fails
all three [wave-speed](../wave-celerity-bounds) gate seeds because the
short and long reaches have identical outlet centroids.

Within-bin differences can average away. Review instantaneous samples,
fixed source cells (Wflow.sbm has a 100 m source cell), unscaled tailwater,
floodplains or additional time scales before attributing failures to routing.
