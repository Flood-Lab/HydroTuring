# Does reach order change a hydrograph?

## What it asserts

Renumbering rows in a routing input leaves the river unchanged. An adapter
that assigns a travel parameter by position can still close every water
budget. Compare two runs with the same forcing and model seed, matching
each reach by ID and each interval by time.

For each reach, Q is interval-mean outflow (m³/s), S is end-of-interval
channel storage (m³), and Δt is 86,400 seconds. Over the scored days compute

```
V   = max(Σ Q₁ Δt, Σ Q₂ Δt, 1 m³)
E_Q = Σ |Q₁ − Q₂| Δt / V
E_S = max |S₁ − S₂| / V
```

Both ratios must be at most **5% on every reach**. Summing absolute
differences keeps an early release from cancelling a later shortfall.
Taking the peak storage difference avoids counting the same stored water
on every day. The larger outflow volume makes the comparison symmetric.
The 1 m³ floor bounds the denominator even for a router that never releases
water. The 5% allowance follows the network closure probe's volume tolerance.
A deterministic, correctly keyed router should agree much more closely.

## The case

We reuse Jiao Wang's [network closure generator](../routing-network-closure).
Two independent headwaters feed a zero-storage junction and outlet C.
After 365 spinup days the 90 scored days contain two asymmetric pulses
and a long dry tail. Only `routing_network.reaches` changes, from
`[A, B, C]` to `[B, A, C]`. Both orders put the tributaries before C.
The headwaters and the junction's upstream list stay in A, B order to
hold the summation order fixed. The areas and the forcing attached to
each ID also stay fixed.

This comparison assumes reproducible model state and random draws for
each named reach. A stochastic adapter drawing by list position may
change which reach gets which draw even with the same seed. A failure
identifies order dependence without identifying its cause.

## Why these criteria

Both runs must echo the prescribed inputs, close every reach and junction,
drain after the pulses and keep discharge and storage nonnegative. The
reach closure check requires at least 1 mm of inflow over each contributing
area. The routing protocol requires one finite observation per reach and
forcing time, including spinup.

`reference_network_positional` stores water separately for each named
reach. Each day it releases a fraction of the previous storage plus the
incoming volume and keeps the rest. It assigns fractions 0.35, 0.80 and
0.62 by list position, so the swap exchanges the first two fractions.
It passes all five checks in both runs. Only the paired criterion fails.

`reference_network_exact` routes all inflow instantly. It passes, as it
should. This probe cannot assess lag realism or detect a consistently
wrong parameter mapping that ignores list order.

## Discrimination on the five gate seeds

The positional control changes the outlet hydrograph by 47.62–53.90%
under E_Q, even though the net outflow volumes differ by less than
0.0002% of V. The discharge error alone clears the 5% threshold on
each reach on every seed. Peak storage at C is less sensitive.

The submitted Wflow SBM adapter (1.0.4-ht.6) also passed in Docker.
Its two routing tables were byte-identical for each of the five seeds.
It checks reach membership as a set and routes a fixed Y network.
This is a positive control for this adapter and topology only.

## Reproducing a failure

```sh
ht gate --probe mass/reach-order-invariance
ht run --model wflow_sbm --probe mass/reach-order-invariance --gate-seeds  # Docker
ht run --model reference_network_positional --probe mass/reach-order-invariance --seed 1321364926 --json order.json
```

The second command deliberately returns a violation. The paired criterion's
`by_reach` diagnostics include both ratios and the reference volume in m³.
