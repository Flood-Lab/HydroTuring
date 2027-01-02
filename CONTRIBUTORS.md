# Contributors

Everyone who has shaped HydroTuring. Probe authors are also recorded in each
probe's `probe.yaml` and appear in every report that runs their probe.

See [CONTRIBUTING.md](CONTRIBUTING.md#credit) for how credit and authorship
work here.

The counts on the repository page (probes merged, models evaluated) are
generated from `probes/` and `models/` by `scripts/badges.py` every time
the site deploys, so this file and those badges cannot drift apart for
long.

## Probes

| Probe | Authors |
| --- | --- |
| `mass/ungauged-basin-closure` | Shunan Zhou (Dalian University of Technology, Dalian, China) |
| `mass/catchment-closure` | Zhi Li (CU Boulder) |
| `mass/resolution-invariance` | Zhi Li (CU Boulder) |
| `mass/warming-response` | Zhi Li (CU Boulder) |
| `mass/causality` | Zhi Li (CU Boulder) |
| `mass/dry-down` | Zhi Li (CU Boulder) |
| `mass/steady-state` | Zhi Li (CU Boulder) |
| `mass/spinup-cycle-invariance` | Kaihao Long (School of Geography and Planning, Sun Yat-sen University, Guangzhou 510006, China) |
| `mass/multi-decadal-drift` | Bing Li (Independent Researcher) |
| `mass/extreme-rain` | Zhi Li (CU Boulder) |
| `mass/runoff-bounds` | Zhi Li (CU Boulder) |
| `mass/groundwater-datum-invariance` | Zhenjiang Wu (Xi’an Jiaotong University) |
| `mass/aquifer-recharge-ordering` | Zhenjiang Wu (Institute of Global Environmental Change, Xi’an Jiaotong University) |
| `mass/aquifer-equilibrium-bounds` | Tommaso Cerruti (Department of Computer Science, ETH Zurich, Zurich, Switzerland) |
| `mass/aquifer-conductance-response` | Xiao Cui (University of Science and Technology of China, Hefei, China) |
| `mass/area-invariance` | Zhi Li (CU Boulder) |
| `mass/response-nonnegativity` | Zhi Li (CU Boulder) |
| `mass/antecedent-monotonicity` | Zhi Li (CU Boulder) |
| `mass/phase-counterfactual` | Zhi Li (CU Boulder) |
| `mass/time-origin-invariance` | Siavash Shams (Columbia University) |
| `mass/precipitation-counterfactual` | Qingyi Yang (Politecnico di Milano) |
| `mass/human-abstraction` | Yuanhang Liu (Independent Researcher) |
| `mass/interception-response` | Yuanhang Liu (Independent Researcher) |
| `mass/evaporative-demand-response` | Yuanhang Liu (Independent Researcher) |
| `mass/soil-capacity-response` | Junwei He (University of Chinese Academy of Sciences, Beijing, China) |
| `mass/rain-demand-timing` | Valmik Nahata (University of California San Diego) |
| `mass/snow-cooling-response` | Valmik Nahata (University of California San Diego) |
| `mass/frozen-storage-hold` | Spilios Dimakopoulos (Independent Researcher) |
| `mass/rainfall-intermittency-response` | Junhao Chen (SIGS, Tsinghua University, Shenzhen) |
| `mass/extreme-event-closure` | Taiqi Lian (Laboratory of Catchment Hydrology and Geomorphology, École Polytechnique Fédérale de Lausanne (EPFL), 1951 Sion, Switzerland) |
| `mass/snowpack-mass-closure` | Jinlong Hu (State Key Laboratory of Earth Surface Processes and Disaster Risk Reduction, Faculty of Geographical Science, Beijing Normal University, Beijing, China) |
| `mass/gw-sw-exchange-consistency` | Yaji Wang (University of Illinois Urbana-Champaign) |
| `mass/routing-network-closure` | Jiao Wang (University of California Davis) |
| `energy/pet-consistency` | Zhi Li (CU Boulder) |
| `energy/latent-heat-et-consistency` | Changming Li (SCUT) |
| `energy/evaporative-partition` | Changming Li (SCUT) |
| `energy/surface-energy-closure` | Han Wang (The Hong Kong University of Science and Technology) |
| `energy/radiation-consistency` | Xin Lan (Michigan State University) |
| `energy/soil-heat-storage-consistency` | Han Wang (The Hong Kong University of Science and Technology) |
| `energy/snowmelt-energy-water` | Siddik Barbhuiya (IIT Mandi) |
| `momentum/routing-conservation` | Zhi Li (CU Boulder), Yuanhang Liu (Independent Researcher) |
| `momentum/routing-lag-consistency` | Binlan Zhang (Institute of Mountain Hazards and Environment, Chinese Academy of Sciences, Chengdu, China) |
| `momentum/stage-discharge-monotonic` | Yuanhang Liu (Independent Researcher) |
| `mass/exchange-response` | Songkun Yan (University of Oklahoma) |
| `momentum/uniform-flow-friction-consistency` | Mofan Zhang (Department of Civil and Environmental Engineering, Stanford University, Stanford, CA, USA) |
| `momentum/froude-regime` | Yuanhang Liu (Independent Researcher) |

| `momentum/wave-celerity-bounds` | Jingzhi Chen (Department of Computer Science and Engineering, State University of New York at Buffalo, Buffalo, NY, USA) |
| `momentum/slope-roughness-monotonicity` | Yao Zhao (State Key Laboratory of Water Cycle and Water Security, China Institute of Water Resources and Hydropower Research, Beijing, China) |
| `momentum/passive-reach-attenuation` | Yao Zhao (State Key Laboratory of Water Cycle and Water Security, China Institute of Water Resources and Hydropower Research, Beijing, China), JinCheng Xie (State Key Laboratory of Water Cycle and Water Security, China Institute of Water Resources and Hydropower Research, Beijing, China) |
| `momentum/gravity-friction-invariance` | Junhao Chen (SIGS, Tsinghua University, Shenzhen) |
| `momentum/froude-similarity` | Zongzheng Zhang (Institute for AI Industry Research (AIR), Tsinghua University, Beijing, China) |

## Models

Proposed models, with who proposed them and who packaged them. These are
separate contributions and are recorded separately: deciding what belongs in
the benchmark is a different judgement from wrapping it in a container, and
five accepted proposals count as one probe towards authorship. Every
evaluation is archived in [models/result.csv](models/result.csv).

| Model | Proposed by | Packaged by |
| --- | --- | --- |
| `google_flood_forecast` | Zhi Li (CU Boulder), [#1](../../issues/1) | HydroTuring maintainers |
| `dhbv2` | Zhi Li (CU Boulder), [#2](../../issues/2) | HydroTuring maintainers |
| `wflow_sbm` | Yuanhang Liu (Independent Researcher), [#29](../../issues/29) | HydroTuring maintainers |
| `summa` | Yuanhang Liu (Independent Researcher), [#30](../../issues/30) | HydroTuring maintainers |
| `cwatm` | Yuanhang Liu (Independent Researcher), [#28](../../issues/28) | HydroTuring maintainers |
| `lisflood` | Yuanhang Liu (Independent Researcher), [#20](../../issues/20) | HydroTuring maintainers |
| `modflow6` | Yaji Wang (University of Illinois Urbana-Champaign), [#25](../../issues/25) | Yaji Wang (University of Illinois Urbana-Champaign) |
| `hymod` | Xiaoyi Dong (China IPPR International Engineering Co., Ltd., SINOMACH), [#133](../../issues/133) | HydroTuring maintainers |
| `xaj` | Xiaoyi Dong (China IPPR International Engineering Co., Ltd., SINOMACH), [#97](../../issues/97) | HydroTuring maintainers |
| `gr4j` | kawh1111, [#33](../../issues/33); Li Zeng (The Hong Kong University of Science and Technology), [#96](../../issues/96) | HydroTuring maintainers |
| `topmodel` | Yan Chen (Colorado State University), [#117](../../issues/117) | HydroTuring maintainers |
| `tank` | Jiao Wang (University of California Davis), [#124](../../issues/124) | HydroTuring maintainers |
| `topkapi` | Jiao Wang (University of California Davis), [#123](../../issues/123) | HydroTuring maintainers |
| `cfe` | Xiaoyi Dong (China IPPR International Engineering Co., Ltd., SINOMACH), [#127](../../issues/127) | HydroTuring maintainers |
| `simhyd` | Haoyang Su (Fudan University and Shanghai Innovation Institute), [#164](../../issues/164) | HydroTuring maintainers |
| `mcp1` | Yuan-Heng Wang (University of Arizona), [#89](../../issues/89) | HydroTuring maintainers |
| `mcp2` | Yuan-Heng Wang (University of Arizona), [#90](../../issues/90) | HydroTuring maintainers |
| `mcp3` | Yuan-Heng Wang (University of Arizona), [#91](../../issues/91) | HydroTuring maintainers |
| `mcp4` | Yuan-Heng Wang (University of Arizona), [#92](../../issues/92) | HydroTuring maintainers |
| `mcp5` | Yuan-Heng Wang (University of Arizona), [#93](../../issues/93) | HydroTuring maintainers |
| `hbvec_raven` | Yan Chen (Colorado State University), [#116](../../issues/116); configuration and name from [#207](../../issues/207) | HydroTuring maintainers |
| `hype` | Yan Chen (Colorado State University), [#113](../../issues/113) | HydroTuring maintainers |
| `prms` | Yan Chen (Colorado State University), [#109](../../issues/109) | HydroTuring maintainers |
| `vic` | Valmik Nahata (University of California San Diego), [#60](../../issues/60) | HydroTuring maintainers |
| `mhm` | Valmik Nahata (University of California San Diego), [#58](../../issues/58) | HydroTuring maintainers |
| `shud` | Yuanhang Liu (Independent Researcher), [#106](../../issues/106) | HydroTuring maintainers |
| `noahmp` | Valmik Nahata (University of California San Diego), [#59](../../issues/59) | HydroTuring maintainers |
| `rvic` | Jiao Wang (University of California Davis), [#119](../../issues/119) | HydroTuring maintainers |
| `mizuroute` | Yuanhang Liu (Independent Researcher), [#132](../../issues/132) | HydroTuring maintainers |

Physical reference models, which every compatible probe must pass when their
outputs support its criteria:

| Model | Author | Source |
| --- | --- | --- |
| `flex_lumped` | Zhi Li (CU Boulder) | [chrimerss/HydrologicModels](https://github.com/chrimerss/HydrologicModels), `lumped_model/` |
| `flex_topo` | Zhi Li (CU Boulder) | [chrimerss/HydrologicModels](https://github.com/chrimerss/HydrologicModels), `semi-distributed_model/` |
| `sacsma_snow17` | E. Anderson and NWS/HRL (model); Upstream Tech (packaging); HydroTuring maintainers (port) | [Upstream-Tech/SACSMA-SNOW17](https://github.com/Upstream-Tech/SACSMA-SNOW17) |

## Harness and infrastructure

- Zhi Li (CU Boulder), maintainer

## Scientific steering committee

Being formed. See [GOVERNANCE.md](GOVERNANCE.md). If you would be willing to
serve, or want to suggest someone, open an issue.

## Reviewers

Probe review is real work and is recorded here. Reviewers of merged probes
will be listed as they accumulate.
