Overview
==================================

What is FLUXOS?
------------------------

FLUXOS is a high-performance, physics-based hydrodynamic and solute transport modelling tool designed for basin-scale, event-based simulations. Originally developed for Canadian Prairie hydrology, including snowmelt flooding analysis, the model has evolved into a comprehensive platform suitable for a wide range of environmental applications.

The model solves the 2D shallow water equations (Saint-Venant equations) coupled with advection-dispersion-reaction equations for solute transport, enabling integrated analysis of water flow and contaminant dynamics across complex landscapes.

Model Heritage
--------------

FLUXOS is the successor to FLUXOS, which was originally developed as an integrated surface water-groundwater model. The current version focuses on overland flow processes while maintaining the rigorous numerical foundation of its predecessor.

Key Applications
----------------

* **Variable Contributing Areas**: Analysis of dynamically changing watershed contributing areas during hydrological events
* **Snowmelt Flooding**: Event-based simulation of spring snowmelt and associated flooding patterns
* **Hydrological Connectivity**: Assessment of surface water connectivity and flow pathways
* **Solute Transport**: Tracking of dissolved substances, nutrients, and contaminants across landscapes
* **Prairie Hydrology**: Specialized capabilities for pothole-dominated Prairie landscapes
* **Wetland Dynamics**: Fill-and-spill hydrology of depressional storage systems

Key Capabilities
----------------

.. list-table::
   :widths: 30 70
   :header-rows: 1

   * - Feature
     - Description
   * - **Hydrodynamics**
     - 2D shallow water equations with wetting/drying, Roe's approximate Riemann solver
   * - **Unstructured Mesh**
     - Triangular mesh support with edge-based rotated Roe/HLL solver, MUSCL + Barth-Jespersen limiter, and hydrostatic reconstruction for well-balanced property
   * - **Solute Transport**
     - 2D Advection-Dispersion-Reaction (ADE) equation with source/sink terms (both Cartesian and edge-based formulations)
   * - **Numerical Scheme**
     - Finite volume method with MUSCL reconstruction for second-order accuracy; least-squares gradient on unstructured meshes
   * - **Time Stepping**
     - Adaptive time stepping based on CFL (Courant-Friedrichs-Lewy) condition; inradius-based CFL for triangular meshes
   * - **GPU Acceleration**
     - CUDA GPU offloading for both regular and triangular mesh solvers; one or several GPUs (one MPI process per GPU) for the regular mesh
   * - **Parallel Computing**
     - OpenMP for workstations, MPI+OpenMP for clusters, with identical results; exact dry-tile skipping and dynamic load balancing; METIS graph partitioning for unstructured mesh decomposition
   * - **Boundary Conditions**
     - Dirichlet, Neumann, and internal weir boundary conditions; tag-based boundary conditions for triangular meshes (wall, outflow)
   * - **Output Formats**
     - ASCII text output for regular mesh; VTK XML Unstructured Grid (.vtu) with ParaView time series (.pvd) for triangular mesh; KMZ export for Google Earth animation
   * - **GeoTIFF Preprocessing**
     - Editable Python template (``supporting_scripts/1_Model_Config/model_config_template.py``) that drives GeoTIFF DEM import, downscaling, slope-adaptive Gmsh mesh generation, ``modset.json`` creation, and an HTML run report in one invocation
   * - **Google Earth Export**
     - KML/KMZ exporter (``fluxos_viewer.py``) for animated time-series visualization in Google Earth (supports both regular and triangular mesh output)

Mesh Types
----------

FLUXOS supports two mesh types, selectable at runtime via the JSON configuration:

**Regular Cartesian Mesh (default)**

* Traditional structured grid with uniform cell size (``dxy``)
* Efficient row-column indexing with ``(irow, icol)``
* Input: ESRI ASCII DEM files (``.asc``), or GeoTIFF via Python preprocessing tool
* Output: ASCII text files

**Unstructured Triangular Mesh** (requires ``USE_TRIMESH`` build option)

* Arbitrary triangular elements for complex geometries
* Edge-based finite volume formulation (3 faces per cell, rotated Roe solver)
* Input: Gmsh ``.msh`` v2.2 or Triangle ``.node/.ele`` format (with optional DEM z in vertices)
* Adaptive mesh generation from GeoTIFF DEM (slope-based refinement via Python tool)
* Output: VTK XML UnstructuredGrid (``.vtu``) with ParaView time series (``.pvd``)
* Ideal for irregular domains, refined regions, and natural channel geometries

Computational Features
----------------------

FLUXOS is optimized for high-performance computing:

**CUDA GPU Acceleration**

* Full GPU offloading of the hydrodynamics; the regular-mesh CPU and GPU code
  share one solver core and agree to about 1e-11 m on grids of 2.5 m and coarser
* Regular mesh: one or several GPUs, one MPI process per GPU, ghost columns
  exchanged between GPUs every step; 1, 2 and 4 GPUs give identical results
* Triangular mesh: 1D thread indexing with 7 specialized kernels (wet/dry, gradient, limiter, edge flux, accumulate, update, Courant)
* On a node with 4 A100 GPUs, one GPU ran about 5× faster than all 128 CPU
  cores on a typical flood and about 27× faster on an all-wet domain

**Shared-Memory Parallelism (OpenMP)**

* Multi-threaded execution on multi-core workstations
* Regular mesh: 32×8 tiles; dry tiles that cannot get wet are skipped exactly
* Edge-parallel and cell-parallel loops for triangular mesh

**Distributed-Memory Parallelism (MPI)**

* Regular mesh: strips of whole columns with ghost-column exchange, strips
  rebalanced by wet area during the run, parallel MPI-IO output identical to
  a serial run
* Triangular mesh: graph-based partitioning (METIS optional, naive block fallback)
* Halo exchange for unstructured mesh neighbor cells

Choosing a Parallel Mode
------------------------

.. list-table::
   :widths: 30 30 40
   :header-rows: 1

   * - Domain
     - Mode
     - Notes
   * - Laptop or workstation, < 5 M cells
     - OpenMP (``fluxos``)
     - all cores of one machine
   * - CPU cluster
     - MPI + OpenMP (``fluxos_mpi``)
     - one MPI process per NUMA domain (about 32 cores)
   * - Any size with a GPU, up to ~20 M cells
     - CUDA, 1 GPU (``fluxos_cuda``)
     - fastest for small and medium grids
   * - > 20 M cells, or mostly wet
     - CUDA + MPI, 2–4 GPUs per node
     - one process per GPU; several nodes for bigger grids

Measured timings are in :doc:`HPC`; build and run commands in :doc:`Build`.

Target Environments
-------------------

* **Workstations**: Multi-core systems with 8-64 cores; NVIDIA GPU (Compute Capability 6.0+)
* **HPC Clusters**: SLURM, PBS, or LSF job schedulers; multi-GPU nodes
* **Cloud Computing**: AWS (P3/P4 instances), Azure (NC series), or GCP (A2 instances)

Typical Use Cases
-----------------

1. **Watershed Event Analysis**: Simulate individual storm or snowmelt events to understand flow patterns and contributing areas
2. **Nutrient Transport Studies**: Track agricultural nutrient movement across landscapes
3. **Flood Risk Assessment**: Evaluate flood extent and timing for infrastructure planning
4. **Climate Impact Studies**: Assess hydrological response to changing precipitation patterns
5. **Wetland Restoration Planning**: Model fill-and-spill dynamics for wetland design

References
----------

Costa, D., Shook, K., Spence, C., Elliott, J., Baulch, H., Wilson, H., & Pomeroy, J. W. (2020). Predicting variable contributing areas, hydrological connectivity, and solute transport pathways for a Canadian Prairie basin. Water Resources Research, 56, e2020WR027984. https://doi.org/10.1029/2020WR027984

Costa, D., Burlando, P., and Liong, S.-Y. (2016). Coupling spatially distributed river and groundwater transport models to investigate contaminant dynamics at river corridor scales. Environmental Modelling & Software, 86:91-110, https://doi.org/10.1016/j.envsoft.2016.09.009
