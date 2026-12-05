CUDA GPU Acceleration
==================================

This section describes how to build and run FLUXOS with CUDA GPU acceleration for maximum performance on large-scale simulations.

Overview
--------

FLUXOS supports CUDA GPU acceleration for both regular Cartesian and unstructured triangular mesh solvers. On a Deucalion node one A100 GPU ran a typical, mostly dry flood about 5× faster than all 128 CPU cores of the node, and an all-wet domain about 27× faster (see :doc:`HPC` for the measured table).

**Supported GPU operations:**

* Hydrodynamics solver (Roe flux, state update, wet/dry tracking)
* Courant condition (CFL time step computation)
* ADE solute transport (concentration adjustment)

Requirements
------------

* **NVIDIA GPU**: Compute Capability 6.0+ (Pascal or newer)
* **CUDA Toolkit**: Version 11.0 or later
* **GPU Driver**: Compatible with the installed CUDA Toolkit version

.. list-table:: Recommended GPUs
   :widths: 30 20 25 25
   :header-rows: 1

   * - GPU
     - Compute Capability
     - VRAM
     - Typical Domain Size
   * - GTX 1080 Ti
     - 6.1
     - 11 GB
     - Up to 2000x2000
   * - RTX 2080 Ti
     - 7.5
     - 11 GB
     - Up to 3000x3000
   * - RTX 3090
     - 8.6
     - 24 GB
     - Up to 5000x5000
   * - A100
     - 8.0
     - 40/80 GB
     - 10000x10000+
   * - H100
     - 9.0
     - 80 GB
     - 10000x10000+

Building with CUDA
------------------

.. code-block:: bash

   # One GPU  ->  build_gpu/bin/fluxos_cuda (regular and triangular mesh)
   cmake -S . -B build_gpu -DMODE_release=ON -DUSE_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES=80
   cmake --build build_gpu -j 8

   # One or several GPUs (one MPI process per GPU)  ->  build_gpu_mpi/bin/fluxos_cuda
   cmake -S . -B build_gpu_mpi -DMODE_release=ON -DUSE_CUDA=ON -DUSE_MPI=ON \
         -DCMAKE_CUDA_ARCHITECTURES=80
   cmake --build build_gpu_mpi -j 8

   # run
   ./build_gpu/bin/fluxos_cuda Working_example/modset.json
   mpirun -np 4 ./build_gpu_mpi/bin/fluxos_cuda Working_example/modset.json   # 4 GPUs

Without ``-DCMAKE_CUDA_ARCHITECTURES`` the build compiles for 70, 75, 80, 86,
89 and 90, which works everywhere but compiles slower.

Build options: ``-DFLUXOS_CUDA_FAST_MATH=ON`` enables ``--use_fast_math``
(off by default: it changes the rounding of square roots, divisions and
powers, so GPU results drift from the CPU build); ``-DFLUXOS_CUDA_FMAD=OFF``
disables fused multiply-add for verification runs. Set the GPU architecture
with ``-DCMAKE_CUDA_ARCHITECTURES`` (80 = A100, 90 = H100).

Running with GPU
----------------

No special command-line flags are needed. When built with ``USE_CUDA``, the
GPU solver is used automatically. The CUDA binary is ``fluxos_cuda`` (also
when built with MPI):

.. code-block:: bash

   # Single GPU
   ./bin/fluxos_cuda ./input/modset.json

   # Several GPUs (build with -DUSE_MPI=ON): one MPI rank per GPU
   srun -n 4 --gpus-per-task=1 ./bin/fluxos_cuda ./input/modset.json
   mpirun -np 4 ./bin/fluxos_cuda ./input/modset.json   # rank i -> GPU i

Regular Mesh GPU Architecture
-----------------------------

The GPU runs the same solver code as the CPU: every per-cell operation
(wet/dry fluxes, update, Manning friction, stage boundary, Courant
condition, rain, inflow, soil infiltration) is written once in
``solver_core.h`` and compiled for both. The GPU therefore supports the
same options as the CPU build (``MANNING_N``, ``BOUNDARY_CONDITIONS.WATER_LEVEL``,
soil infiltration, rain), and its results match the CPU build to round-off
(fused multiply-add and the GPU ``pow``/``exp`` differ in the last bits).

* **Work units**: tiles of 32 rows x 8 columns, one CUDA block per tile,
  ``threadIdx.x`` along the rows (contiguous in memory). Dry tiles with dry
  neighbours are skipped (see :doc:`HPC`, dry-tile skipping).
* **Per step**: active-tile flags -> Courant (block + grid reduction, one
  2-number copy to the host) -> forcing kernels -> depth/wet flag ->
  fluxes -> divergence, update and friction (one fused kernel).
* **Memory**: the whole state lives on the GPU for the entire run, about
  130 bytes per cell (A100 40 GB: ~250 million cells per GPU). The host
  copy is refreshed only at print steps.
* **Advection-dispersion** (``ADE_TRANSPORT``): runs on the CPU with the
  GPU's flow fields, which costs a device-to-host copy per step; use the CPU
  build for long ADE runs.

Triangular Mesh GPU Architecture
---------------------------------

The triangular mesh GPU solver uses 1D thread indexing with 7 specialized kernels:

.. code-block:: text

   Per timestep execution order:
   ┌─────────────────────────────────────┐
   │ 1. kernel_tri_wetdry     (cells)    │
   │ 2. kernel_tri_gradient   (cells)    │
   │ 3. kernel_tri_limiter    (cells)    │
   │ 4. kernel_tri_edge_flux  (edges)  ← main compute kernel
   │ 5. kernel_tri_accumulate (edges)    │
   │ 6. kernel_tri_update     (cells)    │
   └─────────────────────────────────────┘
   CFL: kernel_tri_courant    (cells)

**Thread indexing:**

* Cell kernels: 1 thread per cell, ``blockDim = 256``, ``gridDim = (ncells + 255) / 256``
* Edge kernels: 1 thread per edge, ``blockDim = 256``, ``gridDim = (nedges + 255) / 256``

**Race condition handling:**

The flux accumulation kernel (step 5) uses ``atomicAdd`` to safely add edge fluxes to the left and right cells concurrently:

.. code-block:: text

   // Each edge thread atomically adds its flux to both cells
   atomicAdd(&d_dh[left_cell],  -flux_mass * dt / cell_area[left_cell]);
   atomicAdd(&d_dh[right_cell], +flux_mass * dt / cell_area[right_cell]);

**Device memory:**

* Mesh topology (read-only): flat arrays for edge connectivity, normals, cell geometry
* Solution data (read-write): flat ``double*`` arrays indexed by cell/edge ID
* Reduction buffer for CFL computation

**CFL Reduction:**

Block-level parallel reduction computes the global minimum time step:

1. Each thread computes its local CFL candidate
2. Shared memory reduction within each block finds the block minimum
3. Block minimums written to a reduction buffer
4. Host reads and reduces across blocks

Performance Guidelines
----------------------

**Maximizing GPU performance:**

1. **Large domains benefit most**: GPU overhead is amortized over more cells
2. **Minimize host-device transfers**: Only transfer at forcing and output steps
3. **Batch chemical species**: Process all species in sequence on GPU before transferring back
4. **Use pinned memory**: For large domains, pinned (page-locked) host memory improves transfer speed

**Measured on one Deucalion node** (A100 80 GB GPUs against 128 EPYC 7742
cores, wall-clock seconds; full table in :doc:`HPC`):

.. list-table::
   :widths: 28 14 18 13 13 14
   :header-rows: 1

   * - Case
     - Cells
     - CPU 4 MPI × 32
     - 1 GPU
     - 2 GPUs
     - 4 GPUs
   * - 5 m flood, 30 min
     - 1.4 M
     - 4.7
     - **1.0**
     - 1.9
     - 2.2
   * - 1.25 m flood, 8 min
     - 23 M
     - 41.9
     - 8.0
     - –
     - **7.2**
   * - 0.625 m flood, 4 min
     - 92 M
     - 270
     - 50.0
     - –
     - **28.8**
   * - 1.25 m all-wet rain, 4 min
     - 23 M
     - 945
     - 35.3
     - 23.1
     - **15.1**

.. note::

   The speed-up depends mostly on how much of the domain is wet. Both the CPU
   and the GPU code skip dry 32×8 tiles exactly, so on a mostly dry flood the
   GPU is about 5× a full CPU node, and on an all-wet domain about 27×. Use one
   GPU below about 20 M cells: more GPUs are slower there because of the
   per-step halo exchange.

Multi-GPU with MPI
------------------

For multi-GPU execution, combine ``USE_CUDA`` with ``USE_MPI``. Each MPI rank
owns a strip of columns and one GPU; neighbouring GPUs swap one ghost column
of 6 state fields and one of 3 flux fields per time step (through pinned host
buffers, or directly with ``FLUXOS_CUDA_AWARE_MPI=1`` on a CUDA-aware MPI).
The strips have equal widths; dynamic load balancing (see :doc:`HPC`) can be
switched on with ``FLUXOS_REBALANCE_STEPS=200`` but is off by default on GPUs
because moving the strips costs more than it saves.

.. code-block:: bash

   # Build
   cmake -DMODE_release=ON -DUSE_CUDA=ON -DUSE_MPI=ON -DCMAKE_CUDA_ARCHITECTURES=80 ..
   make -j$(nproc)

   # Run on the 4 GPUs of one node
   srun -n 4 --gpus-per-task=1 ./bin/fluxos_cuda ./input/modset.json

**SLURM example (one node, 4 GPUs):**

.. code-block:: bash

   #!/bin/bash
   #SBATCH --job-name=fluxos_gpu
   #SBATCH --nodes=1
   #SBATCH --ntasks-per-node=4
   #SBATCH --cpus-per-task=8
   #SBATCH --gres=gpu:4
   #SBATCH --time=12:00:00

   module load foss/2023a CUDA/12.1.1 Armadillo/12.6.2-foss-2023a HDF5/1.14.0-gompi-2023a

   srun --gpus-per-task=1 ./build/bin/fluxos_cuda ./input/modset.json

A ready-made benchmark (CPU vs 1/2/4 GPUs on refined grids, with output
comparison) is in ``supporting_scripts/3_HPC_benchmark``.

Troubleshooting
---------------

**"CUDA error: no CUDA-capable device is detected":**

.. code-block:: bash

   # Check GPU visibility
   nvidia-smi
   echo $CUDA_VISIBLE_DEVICES

**"CUDA error: out of memory":**

* Reduce domain size or use a GPU with more VRAM
* For triangular meshes: reduce mesh cell count
* Check for memory leaks with ``cuda-memcheck``

**Poor GPU performance:**

* Ensure the GPU is not in power-saving mode: ``nvidia-smi -pm 1``
* Check GPU utilization: ``nvidia-smi dmon``
* Verify you're using a release build (debug builds are much slower on GPU)

**Build errors with nvcc:**

* Ensure CUDA Toolkit version matches your GPU driver
* Check compute capability: ``nvidia-smi --query-gpu=compute_cap --format=csv``
