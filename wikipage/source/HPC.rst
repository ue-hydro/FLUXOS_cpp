High-Performance Computing (HPC)
==================================

This section describes how to build and run FLUXOS on HPC clusters using MPI+OpenMP hybrid parallelization.

Overview
--------

FLUXOS supports five parallelization modes:

1. **OpenMP only**: For workstations and small domains
2. **MPI only**: For distributed memory systems
3. **Hybrid MPI+OpenMP**: For scalability on HPC clusters
4. **CUDA GPU**: For maximum single-node performance with NVIDIA GPUs (recommended for large domains)
5. **Hybrid MPI+OpenMP+CUDA**: For maximum scalability on GPU-equipped HPC clusters (recommended)

The hybrid approach uses MPI for communication between nodes, OpenMP for parallelism within each node, and CUDA for GPU offloading of compute-intensive kernels.

Building for HPC
----------------

Prerequisites
^^^^^^^^^^^^^

* MPI implementation (OpenMPI, MPICH, or Intel MPI)
* OpenMP-enabled compiler (GCC 7+, Intel C++ 18+, or Clang 8+)
* Armadillo 9.9+
* CMake 3.10+
* HDF5 (optional, for parallel output)

Build Commands
^^^^^^^^^^^^^^

.. code-block:: bash

   # Create build directory
   mkdir build && cd build

   # Configure with MPI support
   cmake -DMODE_release=ON -DUSE_MPI=ON ..

   # Build
   make -j8

   # The executable will be: build/bin/fluxos_mpi

**With CUDA GPU acceleration:**

.. code-block:: bash

   cmake -DMODE_release=ON -DUSE_MPI=ON -DUSE_CUDA=ON ..
   make -j8

**With triangular mesh + GPU + MPI:**

.. code-block:: bash

   cmake -DMODE_release=ON -DUSE_MPI=ON -DUSE_CUDA=ON ..
   make -j8

For module-based HPC systems:

.. code-block:: bash

   # Load required modules (adjust for your system)
   module load gcc/11.2.0
   module load openmpi/4.1.1
   module load armadillo/11.0
   module load cmake/3.20

   # Build
   mkdir build && cd build
   cmake -DMODE_release=ON -DUSE_MPI=ON ..
   make -j8

Running on HPC Clusters
-----------------------

SLURM Job Script
^^^^^^^^^^^^^^^^

Example SLURM script for running FLUXOS on a cluster:

.. code-block:: bash

   #!/bin/bash
   #SBATCH --job-name=fluxos_mpi
   #SBATCH --output=fluxos_%j.out
   #SBATCH --error=fluxos_%j.err
   #SBATCH --nodes=4
   #SBATCH --ntasks-per-node=32
   #SBATCH --cpus-per-task=2
   #SBATCH --time=24:00:00
   #SBATCH --partition=compute
   #SBATCH --account=your_account

   # Load modules
   module purge
   module load gcc/11.2.0
   module load openmpi/4.1.1
   module load armadillo/11.0

   # Set OpenMP threads per MPI task
   export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}
   export OMP_PROC_BIND=close
   export OMP_PLACES=cores

   # Run FLUXOS
   srun --mpi=pmix ./build/bin/fluxos_mpi ./input/modset.json

SLURM GPU Job Script
^^^^^^^^^^^^^^^^^^^^

Example SLURM script for GPU-accelerated runs:

.. code-block:: bash

   #!/bin/bash
   #SBATCH --job-name=fluxos_gpu
   #SBATCH --output=fluxos_%j.out
   #SBATCH --error=fluxos_%j.err
   #SBATCH --nodes=2
   #SBATCH --ntasks-per-node=4
   #SBATCH --gres=gpu:4
   #SBATCH --cpus-per-task=8
   #SBATCH --time=24:00:00
   #SBATCH --partition=gpu

   # Load modules
   module purge
   module load gcc/11.2.0
   module load cuda/11.8
   module load openmpi/4.1.1
   module load armadillo/11.0

   export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}

   # Run (each MPI rank uses one GPU; the CUDA+MPI binary is fluxos_cuda)
   srun --gpus-per-task=1 ./build/bin/fluxos_cuda ./input/modset.json

PBS Job Script
^^^^^^^^^^^^^^

Example PBS script:

.. code-block:: bash

   #!/bin/bash
   #PBS -N fluxos_mpi
   #PBS -l nodes=4:ppn=32
   #PBS -l walltime=24:00:00
   #PBS -q batch

   cd $PBS_O_WORKDIR

   # Load modules
   module load gcc openmpi armadillo

   # Set OpenMP threads
   export OMP_NUM_THREADS=2
   export OMP_PROC_BIND=close

   # Run
   mpirun -np 128 ./build/bin/fluxos_mpi ./input/modset.json

Scalability Guidelines
----------------------

Use this table to select appropriate parallelization for your domain:

.. list-table::
   :widths: 20 20 15 15 30
   :header-rows: 1

   * - Domain Size
     - Mode
     - MPI Procs
     - OMP Threads
     - Notes
   * - < 500x500
     - OpenMP or CUDA
     - 1
     - 4-8
     - Single GPU provides best speedup
   * - 500x500 - 2000x2000
     - CUDA or Hybrid
     - 1-4
     - 2-4
     - GPU recommended; MPI for multi-GPU
   * - 2000x2000 - 5000x5000
     - Hybrid+CUDA
     - 4-16
     - 2-4
     - Multi-GPU nodes recommended
   * - > 5000x5000
     - Hybrid+CUDA
     - 16-64
     - 2-4
     - Large-scale HPC with GPU nodes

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

   # Set number of threads (typically 2-4 for hybrid)
   export OMP_NUM_THREADS=2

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
* Consider using fewer MPI processes with more OpenMP threads to reduce memory overhead

Parallel Output
---------------

Every rank formats the wet cells of its own strip and all ranks write their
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
3. **Use hybrid mode**: Typically 2-4 OpenMP threads per MPI process works best
4. **Check I/O**: Parallel I/O may become a bottleneck for frequent output
5. **Verify results**: Compare small-domain results with serial version
6. **Use restart files**: For long simulations, implement checkpoint/restart
