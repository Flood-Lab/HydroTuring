# HydroLSTM: reproducible adapter verification candidate

**Status (2026-12-03):** locally verified HydroLSTM adapter candidate for [HydroTuring #211](https://github.com/Flood-Lab/HydroTuring/issues/211). The model is still assigned to `chrimerss`; coordination on PR ownership is required. The results here are local observations, not upstream-approved benchmark or Linux-CI results.

## Upstream model and attribution

- Model: HydroLSTM, de la Fuente, Ehsani, Gupta, and Condon (2024), *Toward interpretable LSTM-based modeling of hydrological systems*, HESS **28**, 945–971. DOI: <https://doi.org/10.5194/hess-28-945-2024>.
- Upstream repository: <https://github.com/ldelafue/Hydro-LSTM>, pinned Git commit `5b753b6690d3ca4669e68e21c149087c33f4ef47`.
- Checkpoint: `Results/hydro/11473900_C1_L32_hydro_models.pkl`, zero-based `models[6]` only, from a set of 20 members; no ensemble averaging. The selected member had the lowest test RMSE (1.848804) in the pinned upstream summary. This is post-hoc selection on predictive skill, **not** selection on physical validity.
- Source: upstream repository contains an MIT `LICENSE`. The upstream weights are stored in that repository, but explicit checkpoint redistribution terms / notices and data provenance should be reviewed with the maintainers before public image redistribution. Keep the original license and scientific citations with any distribution.

## What model predictions mean

- Native daily (`PT1D`) inputs: HydroTuring `pr` (precipitation, mm/day) and `pet` (potential ET, mm/day), in that order as 33 precipitation lags and 33 PET lags.
- Output: `mrro` (model-predicted runoff depth, mm/day). `dis = mrro * area_km2 * 1000 / 86400` (m³/s). Catchment `area_km2` is **only** used in this conversion; the recurrent prediction does not use it.
- **Not produced:** evaporation, soil water, snow water, canopy water, groundwater storage, or independently modeled water-budget states. Do not fabricate these: conservation probes requiring them must remain `N/A (INCOMPLETE)`.
- Fixed normalization: training-period statistics from 1980-10-01 through 2000-09-30, computed from pinned CAMELS/USGS source files; no test-period data are included in normalization.
- Chronological recurrence and determinism: one forward pass per supplied record; hidden/cell states initialized to zero at start of request; no output clipping. First 32 pre-record lags are raw-zero padded (adapter integration convention, not an upstream training claim); spin-up duration depends on the probe configuration.
- Non-native hourly (`PT1H`) requests are accepted for resolution-invariance stress testing only. Each supplied row is processed without resampling or parameter scaling. The pretrained recurrence and normalization remain unchanged. This does not establish hourly predictive validity.
- Negative predicted runoff is preserved in `mrro` and consequently `dis`, so model behavior is not silently repaired.

## How build provenance works

The experimental `Dockerfile` has a **build-time** exporter stage that retrieves six assets from the exact upstream commit, verifies each published Git blob SHA-1, loads the checkpoint *only in the disposable build stage*, reproduces the original training normalization, and exports `member6_runtime.npz` + `manifest.json` to the final NumPy-only runtime image. At **runtime**, the HydroTuring adapter cannot access the network or load the Python pickle. The exporter source file is `build_assets.py`.

Python pickle loading can execute arbitrary code. Pinning an upstream Git blob identifies the input, but is **not a security proof** of its contents. Review the publisher and build in an isolated environment.

An independent offline equivalence audit was run on separately hash-verified copies of the six upstream assets. It compared each exported NumPy tensor and normalization array against the independently validated local artifact without modifying either. The audit utility is retained outside this PR and can be supplied for review; it is not required for Docker build or runtime.

**Clean-build verification (2026-12-03, Windows Docker Desktop / Linux container):** `docker build --progress=plain -t hydrolstm-pr-candidate:local ./models/hydrolstm` completed. Build-time export verified all six upstream Git blobs. The resulting NPZ and the separately verified local NPZ have different archive SHA-256 hashes, but all 10 arrays have exactly matching names, dtypes, shapes and values (maximum elementwise difference 0). A subsequent `ht verify-adapter --model hydrolstm --probe mass/causality` returned contract OK over 1,095 rows in 3.8 s. The official runner uses its own `hydroturing/hydrolstm:<model version>` tag and rebuilds the model context; the manually named `hydrolstm-pr-candidate:local` image is used for direct tensor comparison only.

**Limitations:** a new independent clone / Linux CI run has not yet been observed. Dependency resolution is not fully locked transitively. Checkpoint licensing, notices, and publication of derived runtime image layers require maintainer review.

## Verified local experimental results — 2026-12-03

Both the original local-asset implementation and the updated clean-build candidate have been exercised locally with pinned member 6 and `window_days: full`. Earlier native-vs-adapter parity used an archived Docker run; the clean-built runtime has also been verified for model-asset equivalence, contract validity, and reproduction of the response-nonnegativity violation.

| Check | Observed result | Interpretation |
| --- | --- | --- |
| Synthetic adapter and build-input unit tests | 16 passed | 12 local adapter checks + 4 build verification checks |
| Independent native PyTorch vs Docker (official archived inputs) | 3/3 1095-day scenarios match, max abs diff 9.2091e-6 mm/day | Numerical fidelity on these inputs |
| `mass/causality` | PASS | No pre-storm response |
| `mass/area-invariance` | PASS | `mrro` unchanged as area varied |
| `mass/response-nonnegativity` | FAIL (VIOLATION), seed `1206524823` | Native worst differential runoff decrease 1.755555 mm/day after adding 120 mm rain; allowed 0.12 mm/day. Reproduced with updated Docker build. |
| `mass/dry-down` | FAIL (VIOLATION), seed `186927550` | Native minimum runoff −0.565880 mm/day and 7-day block rise 0.561917 against permitted 0.02 |

Each VIOLATION reported in the 2026-12-03 results was reproduced using native PyTorch and the **same official HydroTuring forcing**; it was not introduced by the NumPy/Docker adapter under the stated numerical tolerance. These are results for *this selected checkpoint under these synthetic scenarios*, not general statements about all HydroLSTM checkpoints or catchments. Daily impulse monotonicity is a benchmark criterion rather than a full conservation proof. The benchmark results do **not** establish physical validity or invalidity of the HydroLSTM family.

Machine-readable evidence resides outside the Git checkout under `HydroLSTM-Issue211-Preflight/evidence/` and is not included in this candidate; verified JSON can be attached in a later reviewer-approved PR without the model weights or raw hydrologic data.

## Temporal resolution compatibility verification (2026-12-23)

The original adapter rejected non-native hourly requests,
preventing scientific evaluation by the resolution-invariance probe.
The corrected adapter accepts PT1H for stress testing while retaining
PT1D as its native timestep.

### Regression and numerical verification

| Check | Observed result |
| --- | --- |
| Original adapter unit tests | 12/12 passed |
| RED regression | 12 passed, 1 expected hourly failure |
| GREEN adapter and build tests | 18/18 passed |
| Docker rebuild | Successful |
| Native upstream vs local adapter, control | 1095 rows, max abs diff 9.209065798e-6 mm/day |
| Native upstream vs local adapter, pulse | 1095 rows, max abs diff 9.209065798e-6 mm/day |

### Resolution-invariance results

| Seed | Normalized runoff deviation | Verdict |
| --- | ---: | --- |
| 1206524823 (controlled reproduction) | 39.1542% | FAIL (VIOLATION) |
| 746687816 (gate) | 29.1730% | FAIL (VIOLATION) |
| 1253639930 (gate) | 39.7066% | FAIL (VIOLATION) |
| 1760592044 (gate) | 22.8483% | FAIL (VIOLATION) |

All three official gate seeds completed without execution errors.
All exceeded the 10% resolution-invariance tolerance and passed
the non-degenerate criterion.

The observed deviation is the absolute difference in integrated
runoff between temporal resolutions, normalized by total
precipitation. It is not a general mass-conservation verdict.

These results characterize member 6 under the tested synthetic
forcing scenarios. They do not establish hourly predictive
accuracy or generalize to the full HydroLSTM ensemble.

### Final candidate verification (0.1.0-local.2)

- Adapter and build regression tests: 18/18 passed.
- HydroTuring suite validation: 40 probes and 125 models.
- Three-way numerical parity: upstream PyTorch, local NumPy adapter,
  and Docker CLI runtime.
- Control and +40 mm rainfall pulse: 1095 daily rows per scenario.
- Maximum upstream-to-Docker absolute difference:
  9.209065798e-6 mm/day in both scenarios.
- Maximum local-to-Docker runoff difference: 0.0 mm/day.
- Numerical tolerances: atol=2e-4 mm/day, rtol=1e-5.
- Timestamp alignment, output length, and discharge conversion passed.
- Docker inference executed without network access.

The final candidate reproduced all three official resolution-invariance
gate-seed criterion values from 0.1.0-local.1 exactly:

| Gate seed | Normalized runoff deviation | Verdict |
| --- | ---: | --- |
| 746687816 | 29.1730% | FAIL (VIOLATION) |
| 1253639930 | 39.7066% | FAIL (VIOLATION) |
| 1760592044 | 22.8483% | FAIL (VIOLATION) |

All three seeds completed without execution errors and passed the
non-degenerate criterion. The resolution-invariance tolerance remains 10%.

Local evidence files:

- native_docker_parity_local2.json
- resolution_gate_local2.json

These results verify native daily numerical fidelity and reproducibility
of the reported resolution-stress criterion values for member 6.
They do not establish hourly predictive validity, general mass
conservation, or ensemble-wide physical consistency.

Independent CI verification and pretrained-weight redistribution
licensing remain unresolved.

## Instructions for local reviewer

1. Ensure the build-time checkpoint redistribution/licensing interpretation is acceptable before publishing image layers.
2. Verify the complete archived test evidence and version/seed identifiers.
3. Run `python -m pytest -q tests/test_hydrolstm_local.py tests/test_hydrolstm_build_assets.py`.
4. Run the offline exporter equivalence tool on a trusted copy of upstream input files.
5. Run `ht validate`, `ht verify-adapter --model hydrolstm --probe mass/causality`, and official physics probes (without changing thresholds or output clipping).
6. Before PR, confirm with `chrimerss` whether this should be a model PR, a test-only PR, or a follow-up to the maintainer's packaging.
