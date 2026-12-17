# IHACRES (MARRMoT m_05_ihacres_7p_1s) under HydroTuring

IHACRES with the catchment moisture deficit module, in the form the MARRMoT toolbox gives it:
`m_05_ihacres_7p_1s` from [wknoben/MARRMoT](https://github.com/wknoben/MARRMoT) v2.1.2 (`a95b925`).
Proposed as [Flood-Lab/HydroTuring#222](https://github.com/Flood-Lab/HydroTuring/issues/222).

MARRMoT's authors distinguish their formulations from the models that inspired them, so this is
not the IHACRES code of Croke and Jakeman, and a result here is about MARRMoT's formulation.

GPL-3.0; the image carries the licence at `/model/LICENSE`.

## What runs

MARRMoT's own MATLAB, unmodified, under GNU Octave 6.4.0 with `optim`, in the same image recipe as
`simhyd`: `ubuntu:22.04` pinned by digest, `octave=6.4.0-2` and `octave-optim=1.6.1-2build1`
pinned by version, the MARRMoT tag checked against its commit at build time. `ihacres_run.m`
instantiates the class, sets `delta_t`, `theta`, `S0`, `solver_opts` and `input_climate`, and calls
`get_output()`. `ht_adapter.py` is the units layer, standard library only. Nothing is
reimplemented.

## What is reported

| Column | Native | Note |
| --- | --- | --- |
| `pr` | the forcing | echoed from the CSV |
| `evspsbl` | `Ea` | mm per step from MARRMoT, turned back into mm/day |
| `mrro` | `Q` = `Qt` | the flow after both unit hydrographs and the pure delay, mm/day |
| `mrso` | `soil_capacity_mm - S1` | `S1` is a moisture deficit (`StoreSigns = -1`): 0 when the soil is full, unbounded as it dries. The contract asks for absolute storage, so the deficit is measured against the case's soil capacity |
| `channel` | `cumsum(u) - cumsum(Qt)` | effective rainfall that has left the soil store but not yet the outlet, held in MARRMoT's still-to-flow vectors. Computed from MARRMoT's own fluxes; with the vectors empty at the start, this is exactly what they hold |
| `snw`, `canopy`, `gw` | none | identically zero, named under `zero_stores` in `run.json`: the model has no snow, interception or groundwater store |

Not reported: `dis` (a runoff depth, not a routed discharge), `gwex`, `abstr` (no withdrawal
process). These are named under `not_reported` in `run.json`.

## Water balance

`P - Ea - Q - d(mrso) - d(channel)` closes to rounding by construction: `dS1 = -P + Ea + u`, and
`channel` carries `u` until it leaves as `Qt`. `run.json` records the residual of the reported
columns, MARRMoT's own `check_waterbalance` (meaningful at a daily step), the solver statistics,
and the smallest and largest deficit against the capacity.

## The step

The manifest declares PT1D, as the proposal does. Every process is a rate in mm/d against
`delta_t` in days, so the step is handed over as `delta_t` and nothing is rescaled.
