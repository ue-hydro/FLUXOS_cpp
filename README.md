<img src="uevora_logo.png" alt="Universidade de Évora" width="350">

# FLUXOS

A 2-D shallow-water flood simulation model (C++), with optional triangular
meshes, MPI + OpenMP + CUDA parallelism, soil infiltration, and
advection–dispersion transport.

📖 **[Documentation on ReadTheDocs](https://fluxos-cpp.readthedocs.io)** · 📽 **[Slide decks in `in_a_nutshell/`](in_a_nutshell/)**

> **This is FLUXOS version 2** (branch `version_2_dev`, under development).
> Version 1 is on the branch [`version_1`](https://github.com/ue-hydro/FLUXOS_cpp/tree/version_1).
>
> | Regular mesh | Version 1 | **Version 2** |
> |---|---|---|
> | MPI | stops with an invalid-communicator error | **works**; byte-identical to a serial run |
> | GPUs | one | **one or several** (one MPI process per GPU, one or more nodes) |
> | Dry areas | every cell computed | **dry tiles skipped exactly** |
> | Load balancing | – | **MPI strips rebalanced by wet area** |
> | Output | serial | **parallel writer + MPI-IO** (92 M cells in ~1 s) |
> | Boundaries | – | **water-level (stage) boundary, Manning friction** |
> | Known defects | north/east flux bias, bank oscillation | **fixed** (so results differ from v1) |
> | Triangular mesh | – | unchanged |
>
> Measured on one GPU node: one A100 ≈ 5× all 128 CPU cores on a typical flood, ≈ 27× when the whole domain is wet.
> Details: [Version 2 vs version 1](wikipage/source/Version2.rst) · [measured timings](wikipage/source/HPC.rst).

## Table of Contents

* [Quick start](#quick-start)
* [Workflow](#workflow)
* [Repository layout](#repository-layout)
* [Introduction](#introduction)
* [Branches](#branches)
* [Reading material](#reading-material)

## Quick start

```bash
git clone -b version_2_dev https://github.com/ue-hydro/FLUXOS_cpp.git
cd FLUXOS_cpp
```

Three ways to build FLUXOS, in order of friction:

**1. Docker (zero host dependencies)** — see [`in_a_nutshell/2_How_to_Compile_and_Run_FLUXOS.html`](in_a_nutshell/2_How_to_Compile_and_Run_FLUXOS.html)

```bash
# Build the container image (installs deps, ships source)
docker compose -f containers/docker-compose.yml build
# Open a shell inside the container (the repo is bind-mounted at /work)
docker compose -f containers/docker-compose.yml run --rm fluxos
# Inside the shell — compile, then run
cd /work && mkdir -p build && cd build
cmake -DMODE_release=ON \
      -DCMAKE_RUNTIME_OUTPUT_DIRECTORY=/work/bin /work
make -j$(nproc)
cd /work && ./bin/fluxos Working_example/modset.json
```

**2. Apptainer (for HPC)** — see [`containers/fluxos_apptainer.def`](containers/fluxos_apptainer.def) (CPU+MPI+OpenMP) or [`fluxos_apptainer_cuda.def`](containers/fluxos_apptainer_cuda.def) (GPU+MPI)

```bash
apptainer build --fakeroot fluxos_cpu.sif containers/fluxos_apptainer.def
apptainer shell --bind $PWD:/src fluxos_cpu.sif
# Inside — compile + run:
cd /src && mkdir -p build && cd build
cmake -DMODE_release=ON -DUSE_MPI=ON \
      -DCMAKE_RUNTIME_OUTPUT_DIRECTORY=/src/bin /opt/fluxos
make -j$(nproc)
cd /src && ./bin/fluxos_mpi Working_example/modset.json
```

**3. Native CMake build**

```bash
mkdir build && cd build
cmake -DMODE_release=ON ..   # see the deck for all flags
make -j$(nproc)
cd .. && ./build/bin/fluxos Working_example/modset.json
```

Requires CMake ≥ 3.18, C++17, Armadillo, nlohmann/json (bundled), HDF5, OpenMP.

**Parallel modes (OpenMP, MPI, one GPU, several GPUs).** Full instructions in
[`wikipage/source/Build.rst`](wikipage/source/Build.rst) ("Build and Run: the Four
Parallel Modes"), HPC job scripts in [`HPC.rst`](wikipage/source/HPC.rst) and
[`CUDA.rst`](wikipage/source/CUDA.rst):

```bash
cmake -S . -B build         -DMODE_release=ON                  # OpenMP  -> build/bin/fluxos
cmake -S . -B build_mpi     -DMODE_release=ON -DUSE_MPI=ON     # MPI     -> build_mpi/bin/fluxos_mpi
cmake -S . -B build_gpu_mpi -DMODE_release=ON -DUSE_MPI=ON -DUSE_CUDA=ON \
      -DCMAKE_CUDA_ARCHITECTURES=80                            # GPUs    -> build_gpu_mpi/bin/fluxos_cuda
cmake --build build_mpi -j 8                                   # (same for each build dir)

OMP_NUM_THREADS=16 ./build/bin/fluxos Working_example/modset.json
OMP_NUM_THREADS=8 mpirun -np 4 ./build_mpi/bin/fluxos_mpi Working_example/modset.json
./build_gpu_mpi/bin/fluxos_cuda Working_example/modset.json                # 1 GPU
mpirun -np 4 ./build_gpu_mpi/bin/fluxos_cuda Working_example/modset.json   # 4 GPUs (1 process per GPU)
```

OpenMP and MPI runs are byte-identical; GPU runs match the CPU to ~1e-11 m on grids of 2.5 m and coarser (finer grids amplify rounding into local cm-dm differences, between any two builds; totals agree).

**Tidal / sea-level boundary (regular mesh).** An optional
`BOUNDARY_CONDITIONS.WATER_LEVEL` block in the modset imposes a time series of
water level (`t_seconds,level_m` CSV) on a domain edge or edge segment, e.g. an
estuary tide. See [`wikipage/source/Master.rst`](wikipage/source/Master.rst) and the test case in
[`Working_example/water_level_bc_test`](Working_example/water_level_bc_test). Works with OpenMP, MPI
and GPU runs; not available for the triangular mesh.

**Bed friction (regular mesh).** Add `"MANNING_N": 0.03` (s m^-1/3) to the modset to
enable Manning bed friction. Without it the regular-mesh solver has none
(`ROUGNESS_HEIGHT` is only a dry-depth threshold). See
[`Working_example/manning_friction_test`](Working_example/manning_friction_test).

## Workflow

```
 ┌─────────────────────────┐    ┌───────────────┐    ┌──────────────────────────┐
 │ 1_Model_Config template │ ─► │ FLUXOS solver │ ─► │ 2_Read_Outputs template  │
 │  (DEM + mesh + modset)  │    │  (Docker /    │    │  (stats report + viewer) │
 │                         │    │   Apptainer / │    │                          │
 │  HTML config report     │    │   native)     │    │   HTML results report    │
 └─────────────────────────┘    └───────────────┘    └──────────────────────────┘
```

* **Preprocessing** — edit and run [`supporting_scripts/1_Model_Config/model_config_template.py`](supporting_scripts/1_Model_Config/model_config_template.py).
  Handles GeoTIFF → ESRI-ASCII DEM, slope-adaptive Gmsh triangular mesh,
  `modset.json`, and an interactive HTML config report with copy-paste
  Docker commands and an embedded DEM + mesh preview map. Supports
  auto-downloading DEMs from OpenTopography / USGS 3DEP.
* **Post-processing** — edit and run [`supporting_scripts/2_Read_Outputs/read_output_template.py`](supporting_scripts/2_Read_Outputs/read_output_template.py).
  Produces an HTML results report with time-series (volume, flooded area,
  max depth, velocity), maximum-inundation map, flood-hazard
  classification (ARR-2019), depth histogram, and first-inundation map.
  The same folder also hosts [`fluxos_viewer.py`](supporting_scripts/2_Read_Outputs/output_supporting_lib/fluxos_viewer.py)
  (Google-Earth KML / MP4 / WebGL animation exporter).

## Repository layout

| Path | Purpose |
|---|---|
| `src/fluxos/` | C++ solver — regular and triangular mesh paths |
| `containers/` | Dockerfile + Apptainer recipes (CPU / GPU) |
| `supporting_scripts/1_Model_Config/` | User-editable template that builds DEM / mesh / modset.json + HTML config report |
| `supporting_scripts/2_Read_Outputs/` | User-editable template that builds the HTML results report + KML / WebGL exporters |
| `bin/` | Input examples (DEMs, meshes, forcing files, modset JSONs) |
| `in_a_nutshell/` | Interactive HTML slide decks: overview, compile guide, model setup, supporting scripts |
| `wikipage/source/` | ReadTheDocs (Sphinx) sources |
| `supporting_scripts/2_Read_Outputs/fluxos_web/` | Browser-based WebGL animation viewer (template) |
| `Working_example/` | Legacy self-contained example (pre-JSON modset format) kept for reference |

## Introduction

Source code for the FLUXOS model. The original code (named FLUXOS) was
written in Fortran and consisted of the coupling of 2dmb, +QeS2, MODFLOW
and MT3DMS.

**This C++ port**:
* Uses [Armadillo](https://arma.sourceforge.net/) for linear algebra and [nlohmann/json](https://github.com/nlohmann/json) for configuration
* Removed MODFLOW and MT3DMS (no baseflow component at present)
* Integrates the WINTRA algorithm for runoff–soil interactions and nutrient release ([paper](https://onlinelibrary.wiley.com/doi/full/10.1002/hyp.11346))
* Adds OpenMP + MPI + CUDA parallelism and triangular-mesh support via Gmsh

## Branches

* `version_2_dev` — current version: MPI and multi-GPU regular-mesh solver, dry-tile skipping, load balancing, water-level boundary, Manning friction ([what's new](wikipage/source/Version2.rst))
* `version_1` — version 1 (a frozen copy of `master`)
* `master` — the original default branch (same content as `version_1`)
* `develop`, `develop_soil` — earlier development branches

Switch an existing clone to version 2:
```
git fetch origin
git switch version_2_dev
```

## Reading material

**Theoretical background (original FLUXOS)**
* [EMS paper](https://www.sciencedirect.com/science/article/pii/S1364815216306193?via%3Dihub)
* [PhD thesis](https://scholarbank.nus.edu.sg/handle/10635/124183)

**Applications (original FLUXOS)**
* [STC paper](https://www.sciencedirect.com/science/article/pii/S0169772216300948?via%3Dihub) · [JCH paper](https://www.sciencedirect.com/science/article/pii/S0169772216300948?via%3Dihub) · [JAWRA](https://onlinelibrary.wiley.com/doi/full/10.1111/1752-1688.12316)

**FLUXOS (C++)**
* [Poster — snowmelt flooding in the Canadian Prairies](https://www.researchgate.net/publication/333324452_Hydrodynamic_modelling_of_snowmelt_flooding_events_and_nutrient_transport_in_the_Canadian_Prairies_using_the_FLUXOS_model)
