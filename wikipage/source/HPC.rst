High-Performance Computing (HPC)
==================================

This section describes how to build and run FLUXOS on HPC clusters: MPI +
OpenMP on CPU nodes, and one or several GPUs on GPU nodes. The commands are
the same as in :doc:`Build` ("Build and Run: the Four Parallel Modes"); this
page adds job scripts, measured timings and the details of the domain
decomposition.

Overview
--------

FLUXOS builds three executables from one source tree:

.. list-table::
   :widths: 30 25 45
   :header-rows: 1

   * - Mode
     - Executable
     - Use
   * - OpenMP
     - ``fluxos``
     - one computer; all its cores as threads
   * - MPI + OpenMP
     - ``fluxos_mpi``
     - CPU nodes; one MPI process per NUMA domain, OpenMP threads inside it
   * - CUDA (with or without MPI)
     - ``fluxos_cuda``
     - GPU nodes; one process per GPU, one or several nodes

MPI and GPU runs give the same results as the OpenMP build (see :doc:`Build`
for the accuracy on fine grids). For the regular mesh, the grid is cut into
strips of whole columns, one per process or GPU; see `Domain Decomposition`_
below.

Building for HPC
----------------

Prerequisites
^^^^^^^^^^^^^

* MPI implementation (Open MPI, MPICH, or Intel MPI)
* C++17 compiler with OpenMP (GCC 7+, Intel C++ 18+, or Clang 8+)
* Armadillo 9.9+, HDF5, CMake 3.18+
* CUDA Toolkit 11+ for GPU builds

Build Commands
^^^^^^^^^^^^^^

Compile on a node of the type that will run the model (release builds use
``-march=native``), for example inside a short interactive job.

.. code-block:: bash

   # CPU nodes: MPI + OpenMP  ->  build_mpi/bin/fluxos_mpi
   cmake -S . -B build_mpi -DMODE_release=ON -DUSE_MPI=ON
   cmake --build build_mpi -j 16

   # GPU nodes: CUDA + MPI (runs on 1 to N GPUs)  ->  build_gpu_mpi/bin/fluxos_cuda
   # 80 = A100; use your GPU's compute capability (90 = H100, 86 = A40/RTX 30xx)
   cmake -S . -B build_gpu_mpi -DMODE_release=ON -DUSE_MPI=ON -DUSE_CUDA=ON \
         -DCMAKE_CUDA_ARCHITECTURES=80
   cmake --build build_gpu_mpi -j 16

For module-based HPC systems, load a consistent tool chain first. Names
differ between sites; on EasyBuild systems such as Deucalion:

.. code-block:: bash

   module purge
   module load foss/2023a CUDA/12.1.1 Armadillo/12.6.2-foss-2023a \
               HDF5/1.14.0-gompi-2023a CMake/3.31.8-GCCcore-12.3.0

Use the same modules in the job script that runs the model.
``supporting_scripts/3_HPC_benchmark/build_deucalion.sh`` builds both
executables this way.

Running on HPC Clusters
-----------------------

SLURM Job Script (CPU nodes)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

One MPI process per NUMA domain (about 32 cores) with OpenMP threads inside
it was the fastest layout in our tests: on a 128-core node, 4 processes × 32
threads ran 2.5–3.6× faster than 1 process × 128 threads.

.. code-block:: bash

   #!/bin/bash
   #SBATCH --job-name=fluxos_mpi
   #SBATCH --output=fluxos_%j.out
   #SBATCH --nodes=2
   #SBATCH --ntasks-per-node=4        # one per NUMA domain
   #SBATCH --cpus-per-task=32         # cores per node / tasks per node
   #SBATCH --time=24:00:00
   #SBATCH --partition=compute
   #SBATCH --account=your_account

   module purge
   module load foss/2023a Armadillo/12.6.2-foss-2023a HDF5/1.14.0-gompi-2023a

   export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}
   export OMP_PROC_BIND=close
   export OMP_PLACES=cores

   srun --cpu-bind=cores ./build_mpi/bin/fluxos_mpi Working_example/modset.json

SLURM GPU Job Script
^^^^^^^^^^^^^^^^^^^^

One MPI process per GPU. Process *i* of a node uses GPU *i* of that node
(``FLUXOS_GPU_DEVICE`` overrides it). Below about 20 M cells use one GPU
(``--ntasks-per-node=1 --gres=gpu:1``): more GPUs are slower on small grids.

.. code-block:: bash

   #!/bin/bash
   #SBATCH --job-name=fluxos_gpu
   #SBATCH --output=fluxos_%j.out
   #SBATCH --nodes=1                  # 2+ nodes for more GPUs
   #SBATCH --ntasks-per-node=4        # = GPUs per node
   #SBATCH --gres=gpu:4
   #SBATCH --cpus-per-task=8
   #SBATCH --time=04:00:00
   #SBATCH --partition=gpu
   #SBATCH --account=your_account

   module purge
   module load foss/2023a CUDA/12.1.1 Armadillo/12.6.2-foss-2023a HDF5/1.14.0-gompi-2023a

   srun --gpus-per-task=1 --cpu-bind=cores ./build_gpu_mpi/bin/fluxos_cuda Working_example/modset.json

PBS Job Script
^^^^^^^^^^^^^^

.. code-block:: bash

   #!/bin/bash
   #PBS -N fluxos_mpi
   #PBS -l select=2:ncpus=128:mpiprocs=4:ompthreads=32
   #PBS -l walltime=24:00:00
   #PBS -q batch

   cd $PBS_O_WORKDIR
   module load gcc openmpi armadillo hdf5

   export OMP_NUM_THREADS=32
   export OMP_PROC_BIND=close
   export OMP_PLACES=cores

   # 2 nodes x 4 processes
   mpirun -np 8 --map-by ppr:4:node:PE=32 ./build_mpi/bin/fluxos_mpi Working_example/modset.json

Benchmark kit
^^^^^^^^^^^^^

``supporting_scripts/3_HPC_benchmark/`` holds the scripts behind the numbers
below: ``make_cases.py`` resamples a case to finer grids, the
``bench_gpu_*.sbatch`` jobs time every mode on one GPU node, and
``compare_outputs.py`` compares two result folders. Every run ends with a
``Performance:`` line (steps, wall time, output time, cell updates per
second, active tiles).

Measured Performance and Choosing a Mode
----------------------------------------

All timings below were measured on **one Deucalion GPU node**: 128 AMD EPYC
7742 cores and 4 NVIDIA A100 80 GB GPUs (jobs 2296444 and 2296999, December
2026). The case is the Alcácer do Sal flash flood of the operational forecast,
with the 20 m DEM resampled to finer grids. Times are total wall-clock seconds,
including reading the input and writing all results.

.. list-table::
   :widths: 14 12 12 12 12 12 12
   :header-rows: 1

   * - Grid
     - Cells
     - Simulated
     - CPU 1 rank × 128 threads
     - CPU 4 MPI × 32 threads
     - 1 GPU
     - 4 GPUs
   * - 20 m
     - 0.09 M
     - 3 h
     - –
     - 4.8
     - **1.0**
     - 2.7
   * - 5 m
     - 1.4 M
     - 30 min
     - –
     - 4.7
     - **1.0**
     - 2.2
   * - 2.5 m
     - 5.8 M
     - 15 min
     - 32.9
     - 10.4
     - **2.1**
     - 3.2
   * - 1.25 m
     - 23 M
     - 8 min
     - 137
     - 41.9
     - 8.0
     - **7.2**
   * - 0.625 m
     - 92 M
     - 4 min
     - 985
     - 270 [#oldw]_
     - 50.0
     - **28.8**
   * - 1.25 m, 30 mm/h rain on every cell
     - 23 M
     - 4 min
     - > 1200
     - 945 [#oldw]_
     - 35.3
     - **15.1**

.. [#oldw] Measured with the earlier serial result writer; the parallel writer
   removes most of the 10–100 s that output took in these runs.

In the flood runs only 2–20 % of the 32×8 tiles are wet, and FLUXOS skips the
dry tiles exactly. With rain on every cell all tiles are active. The results
are identical for 1, 2 and 4 GPUs, and GPU and CPU agree to 1e-11 m on the
grids of 2.5 m and coarser (see :doc:`Build` about the finer grids).

**What the numbers say:**

* **One GPU is about 5× a full 128-core node** on a typical, mostly dry flood,
  and **about 27× on an all-wet domain** (945 s against 35 s).
* **Below about 20 M cells use one GPU.** Splitting a small grid over 2 or 4
  GPUs is slower, because every time step needs a halo exchange and there is
  little work per GPU.
* **More GPUs pay off on big or very wet domains:** 1.7× from 1 to 4 GPUs at
  92 M cells, and 2.3× on the all-wet 23 M-cell case (1, 2 and 4 GPUs: 35.3,
  23.1 and 15.1 s).
* **On CPUs use several MPI ranks per node**, about one per 32 cores (one per
  NUMA domain): 4 × 32 is 2.5–3.6× faster than 1 × 128 threads. Keep
  load balancing on (the default on CPUs): it cut the 0.625 m run from 380 s to
  270 s.
* **Cost grows about 8× each time the cell size is halved**: 4× more cells and
  2× more time steps, because the time step is proportional to the cell size.

**Choosing a mode:**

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
     - one rank per NUMA domain (e.g. 4 × 32 on a 128-core node); several nodes for very big grids
   * - Any size with a GPU, up to ~20 M cells
     - CUDA, 1 GPU (``fluxos_cuda``)
     - fastest for small and medium grids
   * - > 20 M cells, or mostly wet (rain on the whole domain)
     - CUDA + MPI, 2–4 GPUs per node
     - one rank per GPU; several nodes when one node's GPU memory is too small

**Triangular mesh considerations:**

For unstructured triangular meshes, the domain decomposition uses graph-based partitioning rather than 2D Cartesian decomposition. This provides better load balance on irregular domains but requires METIS for optimal partitioning. Without METIS, naive block partitioning is used as a fallback.

Domain Decomposition
--------------------

**Regular Mesh:**

The grid is cut into **strips of whole columns**, one strip per MPI rank (and
one GPU per rank in the CUDA build). Every rank holds its interior columns
plus one ghost column on each side. Rank 0 reads the DEM, boundary files and
restart file once, builds the initial state exactly as a serial run does, and
sends each rank its strip; the other ranks never read the DEM.

.. code-block:: text

   Global domain (NROWS x NCOLS)
   ┌──────────┬──────┬────────────────┬──────────┐
   │ rank 0   │ r. 1 │ rank 2         │ rank 3   │   strip widths follow
   │          │      │                │          │   the wet work, not the
   │ cols     │      │                │          │   number of columns
   └──────────┴──────┴────────────────┴──────────┘
        ghost column exchanged with each neighbour, twice per time step

Per time step a rank swaps one column of the state (z, h, qx, qy, us, wet
flag) after the depth update and one column of north-face fluxes after the
flux sweep. Fields are column-major, so a strip edge is a contiguous block:
no packing of strided rows.

* Results are **bit-for-bit identical** to a serial run, for any number of
  ranks (checked on the Alcácer test case, 1-8 ranks, tide + Manning).
* Every rank needs at least 2 columns.
* The time step (Courant condition) is the global minimum over all ranks.

**Dry-tile skipping:** cells are grouped in tiles of 32 rows x 8 columns. A
tile is computed only if it, or a neighbouring tile (also across a strip
edge), held water in the last two steps, or is touched by forcing (inflow
cell, stage-boundary cells; rain and soil infiltration touch every tile).
All other cells are dry with dry neighbours and already hold the all-dry
values, so skipping them leaves the results identical while the cost
follows the wet area instead of the whole grid.

**Dynamic load balancing:** because the water occupies a small, moving part
of the grid, equal-width strips leave most ranks idle. Every
``FLUXOS_REBALANCE_STEPS`` steps the ranks share the number of active tiles
per column; if a new split cuts the busiest rank's work by more than
``FLUXOS_REBALANCE_GAIN``, the strip edges move and the columns migrate to
their new owners. Values are moved, never recomputed: results stay identical.
GPU builds leave it off unless ``FLUXOS_REBALANCE_STEPS`` is set: each move
copies the whole state off and back onto the GPUs, which on the A100
benchmark cost more than the better balance saved.

Runtime switches (environment variables):

.. list-table::
   :widths: 35 15 50
   :header-rows: 1

   * - Variable
     - Default
     - Meaning
   * - ``FLUXOS_DRY_SKIP``
     - ``1``
     - ``0`` computes every cell every step (for testing)
   * - ``FLUXOS_REBALANCE_STEPS``
     - ``200`` (CPU), ``0`` (GPU)
     - steps between load-balance checks; ``0`` = equal-width strips
   * - ``FLUXOS_REBALANCE_GAIN``
     - ``0.15``
     - minimum relative cut of the busiest rank's load to move columns
   * - ``FLUXOS_REBALANCE_MAX_COLS_FACTOR``
     - ``3``
     - a strip never exceeds this x the average width (memory per rank/GPU)
   * - ``FLUXOS_CUDA_AWARE_MPI``
     - ``0``
     - ``1`` passes GPU buffers straight to MPI (CUDA-aware MPI only)
   * - ``FLUXOS_GPU_DEVICE``
     - node-local rank
     - force the GPU index of a single-process run

**Triangular Mesh Decomposition:**

For unstructured triangular meshes, domain decomposition uses graph-based partitioning:

* **METIS partitioning** (preferred): ``METIS_PartGraphKway`` on the cell adjacency graph
* **Naive block partitioning** (fallback): Sequential cell IDs divided among ranks
* **Halo cells**: Cells across partition-boundary edges are exchanged
* **Communication**: ``MPI_Isend``/``MPI_Irecv`` per neighbor rank

CUDA GPU on HPC Clusters
^^^^^^^^^^^^^^^^^^^^^^^^^

See :doc:`CUDA`. In short: build with ``-DUSE_CUDA=ON -DUSE_MPI=ON``, start
one MPI rank per GPU (``srun --gpus-per-task=1`` or ``mpirun``), and each
rank picks GPU ``node-local rank % visible GPUs``. The model state stays on
the GPU for the whole run; only the ghost columns cross between GPUs every
step, and the results are copied to the host at print steps.

Performance Optimization
------------------------

OpenMP Settings
^^^^^^^^^^^^^^^

For optimal OpenMP performance:

.. code-block:: bash

   # Bind threads to cores
   export OMP_PROC_BIND=close
   export OMP_PLACES=cores

   # Threads per MPI process: the cores of one NUMA domain (e.g. 32 on a
   # 128-core AMD EPYC node with 4 processes per node)
   export OMP_NUM_THREADS=32

MPI Settings
^^^^^^^^^^^^

For OpenMPI:

.. code-block:: bash

   # Disable InfiniBand if not available
   export OMPI_MCA_btl=^openib

   # Use shared memory for intra-node communication
   export OMPI_MCA_btl=vader,self

For Intel MPI:

.. code-block:: bash

   # Use shared memory fabric
   export I_MPI_FABRICS=shm:ofi

Memory Considerations
^^^^^^^^^^^^^^^^^^^^^

* Each MPI process allocates memory for its local subdomain plus ghost cells
* For very large domains, ensure sufficient memory per node
* Rank 0 holds the full grid while reading the inputs, so give it enough memory
* On GPUs each strip must fit in the GPU memory (the 92 M-cell test grid ran
  on a single 80 GB A100); split bigger grids over more GPUs

Parallel Output
---------------

Every rank formats the wet cells of its own strip (in parallel over its
OpenMP threads) and all ranks write their
blocks of the same ``<time>.txt`` file in parallel (MPI-IO, offsets from an
exclusive prefix sum). Strips are whole columns and the file lists cells
column by column, so the file is **identical** to the one of a serial run:
the reading and plotting scripts need no change.

Text output is large on fine grids (about 250 bytes per wet cell per print).
For street-scale runs keep ``PRINT_STEP`` coarse and ``H_MIN_TO_PRINT`` above
a few centimetres.

Troubleshooting
---------------

Common Issues
^^^^^^^^^^^^^

**MPI not found during build:**

.. code-block:: bash

   # Ensure MPI is in PATH
   which mpicc
   which mpicxx

   # Set CC and CXX if needed
   export CC=mpicc
   export CXX=mpicxx

**Poor scaling:**

* Check that ghost cell exchange is not dominating
* Check the ``Rebalance`` lines in the log and the ``active tiles`` figure
  of the ``Performance:`` line printed at the end of the run
* Verify network bandwidth (InfiniBand recommended)

**Memory errors:**

* Reduce number of MPI processes
* Increase OpenMP threads per process
* Check for memory leaks with valgrind

**Segmentation faults:**

* Ensure consistent MPI library between build and run
* Check Armadillo is compiled with same compiler
* Verify input file format

Profiling
^^^^^^^^^

For performance analysis:

.. code-block:: bash

   # With Intel VTune
   vtune -collect hotspots -- srun ./build/bin/fluxos_mpi input.json

   # With Scalasca
   scalasca -analyze srun ./build/bin/fluxos_mpi input.json

   # With ARM MAP
   map --profile srun ./build/bin/fluxos_mpi input.json

Best Practices
--------------

1. **Start small**: Test with few MPI processes before scaling up
2. **Monitor load balance**: Ensure all processes finish at similar times
3. **Use hybrid mode**: one MPI process per NUMA domain, OpenMP threads inside it; on GPU nodes one process per GPU
4. **Check I/O**: the ``output`` time in the ``Performance:`` line shows what writing costs; keep ``PRINT_STEP`` coarse on fine grids
5. **Verify results**: Compare small-domain results with serial version
6. **Use restart files**: For long simulations, implement checkpoint/restart
