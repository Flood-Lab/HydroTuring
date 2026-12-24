# HydroLSTM for basin 11473900

This adapter runs one recurrent cell from the [published HydroLSTM code](https://github.com/ldelafue/Hydro-LSTM/tree/5b753b6690d3ca4669e68e21c149087c33f4ef47).
The upstream commit is `5b753b6690d3ca4669e68e21c149087c33f4ef47`.
The checkpoint is `Results/hydro/11473900_C1_L32_hydro_models.pkl`.
The adapter uses zero-based `models[6]` alone. Of 20 members, it had the
lowest test RMSE (1.848804) in the matching upstream summary. This post-hoc
choice measures predictive skill and gives no guarantee of physical consistency.

## Inputs and state

The native step is daily (`PT1D`). Each request starts with zero hidden and
cell states. Each row supplies precipitation (`pr`) and potential evaporation
(`pet`), both in mm/day. The 66 inputs are precipitation from row t back to
t-32, then PET in the same order. Missing pre-record history is padded with
raw zeros before normalization. Spinup is supplied by the probe. Recurrence
is chronological with gates ordered forget, input, output, candidate.

Resolution probes may supply hourly or minute-scale rows. Each advances the
same recurrence once, preserving rates and timestamps without resampling or
parameter scaling. The 32 lags then cover 32 rows of the supplied duration.
Such a comparison stresses a daily network outside its training resolution.
It gives no evidence of subdaily predictive accuracy.

## Training statistics and invalid observations

The exporter reads pinned CAMELS Maurer forcing, basin latitude and USGS
streamflow. It derives PET from temperature and latitude and converts observed
flow to depth using the source catchment area. It centers each feature and the
response by its training mean and scales by its training range. The adapter
uses the 7,305 daily targets from 1980-10-01 through 2000-09-30 and the
preceding forcing needed for their lags. No statistics come from a probe.

In the pinned [importer](https://github.com/ldelafue/Hydro-LSTM/blob/5b753b6690d3ca4669e68e21c149087c33f4ef47/Codes/importing.py#L127-L132)
the flag column is dropped before unit conversion. The [dataset code](https://github.com/ldelafue/Hydro-LSTM/blob/5b753b6690d3ca4669e68e21c149087c33f4ef47/Codes/utils.py#L21-L82)
uses nonmissing Q to find the start, then derives target statistics without
an explicit mask for finite negative sentinels. The exporter stops on any
negative training observation (including -999), flag M or non-finite target.
It never drops, clips or fills these records to make the export succeed.

## Outputs and interpretation

The linear readout is converted back to `mrro` in mm/day. Requested area
affects only the derived discharge `dis = mrro * area_km2 * 1000 / 86400`
in m3/s. The denominator converts a daily rate to seconds at every row step.
Runoff and discharge retain negative predictions. The latent state has no
declared physical storage units. No evaporation or water stores are emitted.
Probes requiring missing variables return N/A. Neither agreement with the
PyTorch forward pass nor a particular probe outcome establishes water balance
for the whole model family.

## Reproduction

From a HydroTuring development checkout with Docker running, use

    python -m pytest -q tests/test_hydrolstm_build_assets.py tests/test_hydrolstm_local.py tests/test_hydrolstm_numerical.py
    ht verify-adapter --model hydrolstm --probe mass/causality
    ht run --model hydrolstm --gate-seeds --json results/hydrolstm/report.json

The tests use a synthetic PyTorch LSTMCell reference committed as JSON.
They need no checkpoint. The Docker build verifies six upstream Git blobs
plus LICENSE, then loads the pinned pickle in an offline exporter stage.
Pickle can execute code. Build only from a trusted source in isolation.
The runtime uses NumPy and verifies the NPZ digest recorded in its manifest.
The initial build needs network access. Inference runs offline.

## Attribution and use

L. A. de la Fuente, M. R. Ehsani, H. V. Gupta and L. E. Condon (2024),
[Toward interpretable LSTM-based modeling of hydrological systems](https://doi.org/10.5194/hess-28-945-2024).
The upstream code also cites the [2023 preprint](https://doi.org/10.5194/egusphere-2023-666).

The upstream MIT source notice is included at `/model/LICENSE`.
Permission to redistribute pretrained weights, derived artifacts or images
has not been established. Keep them local.
