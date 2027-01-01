# EXP-HYDRO

Source: sopanpatil/exp-hydro @ b4d29bf557f6e2a1866da7b7b324806803486ef3 (MIT).

- Parameters: f=0.07, smax=200, qmax=20, ddf=2, mint=-1, maxt=1, taken from
  upstream `Run_exphydro_lumped_singlerun.py`, not tuned on probe outputs.
- Upstream `waterbalance` is called unmodified. All four RK4 stages of a row use
  that row's forcing (upstream's `round(t)` lookup can read the next day), so
  streamflow differs from upstream `simulate()`.
- Fluxes are RK4-weighted row means; stores are end-of-row values.
- `snm` = rain + melt.
- `canopy` is zero because EXP-HYDRO has no interception store; it is listed under `zero_stores`.
