# A fixed delay with the right small-signal travel time

This deliberately broken hourly router tests whether a probe can detect the
wrong spread of a wave whose centroid travels at the expected speed. It reads
prescribed river inflow in m³/s and emits the interval-mean outlet discharge.

For a rectangular channel of width B, invert the normal-flow Manning relation

```
Q = A R^(2/3) sqrt(S) / n,      R = A / (B + 2 A/B).
```

At every hour split the flow into an immediate bypass and a queue of duration
T = 28 h = 100,800 s. For reach length L in metres, the delayed rate is
F(Q) = min(Q, L A(Q) / T) in m³/s. Then

```
dis[i] = Q[i] - F(Q[i]) + F(Q[i-28]).
```

The queue starts in equilibrium with the first inflow. At every step,
inflow less outflow equals the change in queued volume divided by 3,600 s.
A pulse fully contained in the record therefore preserves its volume.
The cap keeps the bypass nonnegative for very slow flows. The adapter counts
capped hours in `run.json` under `routing.saturated_steps`.

Where the cap is inactive, a small pulse splits into weights 1 − F′(Q) and
F′(Q). Its mean delay T F′(Q) = L / (dQ/dA) agrees with the local kinematic
wave prediction. Under fourfold geometric scaling, the mean delay doubles,
but the second arrival remains at 28 h. The whole pulse should stretch in
time, so this is a counterexample to using the centroid alone. The regression
test runs the same adapter on both the wave-celerity and Froude-similarity
probes and checks that the cap remains inactive on their gate seeds.
