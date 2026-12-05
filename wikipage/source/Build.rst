Building Requirements
==================================

This section describes the software dependencies and build requirements for FLUXOS.

Required Dependencies
---------------------

.. list-table::
   :widths: 25 25 50
   :header-rows: 1

   * - Dependency
     - Minimum Version
     - Description
   * - C++ Compiler
     - C++17
     - GCC 7+, Clang 8+, or Intel C++ 18+ recommended
   * - CMake
     - 3.18
     - Build system generator
   * - Armadillo
     - 9.9
     - C++ linear algebra library
   * - OpenMP
     - 4.5
     - Shared-memory parallelization (usually bundled with compiler)

Optional Dependencies
---------------------

.. list-table::
   :widths: 25 25 50
   :header-rows: 1

   * - Dependency
     - Version
     - Description
   * - MPI
     - 3.0+
     - Required for distributed computing (OpenMPI, MPICH, or Intel MPI)
   * - CUDA Toolkit
     - 11.0+
     - Required for GPU acceleration (NVIDIA GPUs, Compute Capability 6.0+)
   * - METIS
     - 5.0+
     - Optional graph partitioning for triangular mesh MPI decomposition
   * - HDF5
     - 1.10+
     - Required by the build (``find_package(HDF5 REQUIRED)``)
   * - LAPACK/BLAS
     - Any
     - High-performance linear algebra (Armadillo backend)

Build and Run: the Four Parallel Modes
--------------------------------------

One source tree builds three executables. Pick the build by the hardware you
will run on; each build directory holds one executable in ``<build>/bin/``.

.. list-table::
   :widths: 22 38 20 20
   :header-rows: 1

   * - Mode
     - CMake configure (from the repo root)
     - Executable
     - Hardware
   * - OpenMP (threads)
     - ``cmake -S . -B build -DMODE_release=ON``
     - ``build/bin/fluxos``
     - one computer, all cores
   * - MPI + OpenMP
     - ``cmake -S . -B build_mpi -DMODE_release=ON -DUSE_MPI=ON``
     - ``build_mpi/bin/fluxos_mpi``
     - one or several nodes
   * - CUDA, 1 GPU
     - ``cmake -S . -B build_gpu -DMODE_release=ON -DUSE_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES=80``
     - ``build_gpu/bin/fluxos_cuda``
     - one NVIDIA GPU
   * - CUDA + MPI, several GPUs
     - ``cmake -S . -B build_gpu_mpi -DMODE_release=ON -DUSE_CUDA=ON -DUSE_MPI=ON -DCMAKE_CUDA_ARCHITECTURES=80``
     - ``build_gpu_mpi/bin/fluxos_cuda``
     - 1 to N GPUs, one or several nodes

Then compile with ``cmake --build <build dir> -j 8``. The CUDA + MPI build
also runs on a single GPU, so on a GPU server it is the only GPU build you
need. ``CMAKE_CUDA_ARCHITECTURES`` is the GPU's compute capability without
the dot: 70 = V100, 75 = RTX 20xx / T4, 80 = A100, 86 = RTX 30xx / A40,
89 = RTX 40xx / L40, 90 = H100 (``nvidia-smi --query-gpu=compute_cap --format=csv``
prints it). Release builds use ``-march=native``: compile on the same kind
of machine (node type) that will run the model.

**Run** from the folder that the paths inside the modset are relative to
(usually the repo root). The modset JSON is the only argument.

.. code-block:: bash

   # OpenMP: one process, N threads
   OMP_NUM_THREADS=16 ./build/bin/fluxos Working_example/modset.json

   # MPI + OpenMP: 4 processes x 8 threads (workstation or inside a job)
   OMP_NUM_THREADS=8 mpirun -np 4 ./build_mpi/bin/fluxos_mpi Working_example/modset.json
   # ... the same under SLURM
   srun -n 4 -c 8 --cpu-bind=cores ./build_mpi/bin/fluxos_mpi Working_example/modset.json

   # One GPU (FLUXOS_GPU_DEVICE=1 picks another GPU of the machine)
   ./build_gpu/bin/fluxos_cuda Working_example/modset.json

   # Several GPUs: one MPI process per GPU (process i -> GPU i of its node)
   mpirun -np 4 ./build_gpu_mpi/bin/fluxos_cuda Working_example/modset.json
   srun -n 4 --gpus-per-task=1 -c 8 ./build_gpu_mpi/bin/fluxos_cuda Working_example/modset.json
   # 8 GPUs on 2 nodes of 4
   srun -N 2 --ntasks-per-node=4 --gpus-per-task=1 -c 8 ./build_gpu_mpi/bin/fluxos_cuda modset.json

What to expect (regular mesh):

* **Same results in every mode.** OpenMP and MPI runs write byte-identical
  output files for any number of threads or processes. GPU runs agree with
  the CPU to about 1e-11 m on grids of 2.5 m and coarser (the GPU fuses
  multiply-adds); 1, 2 and 4 GPUs give identical files. On finer grids
  (1.25 m and below) the model amplifies last-digit rounding differences
  into local depth differences of centimetres to decimetres: two CPU builds
  with different compilers or flags differ just as much as CPU and GPU,
  while volumes and flood extent agree (relative 1e-5). Compare runs of the
  same build, or compare totals. To check a new machine, run the same case
  twice and compare with
  ``python supporting_scripts/3_HPC_benchmark/compare_outputs.py OUT_A OUT_B``.
* The grid is cut into strips of whole columns, one per MPI process / GPU,
  and on the CPU the strips are rebalanced during the run so every process
  gets a similar share of the wet area (see :doc:`HPC`). On GPUs the
  rebalancing is off by default: moving the strips costs more than it saves. Use at most one process
  per 2 grid columns. On CPUs one process per NUMA domain (about 32 cores)
  is fastest; on GPUs use one GPU up to about 20 M cells and 2–4 GPUs above
  that or when most of the domain is wet (measured timings in :doc:`HPC`).
* At the end of the run FLUXOS prints a ``Performance:`` line (steps, wall
  time, cell updates per second, active tiles); use it to compare modes.
* Triangular meshes: use OpenMP or one GPU. They also run under MPI, but
  the decomposition and the speed-ups described here are for the regular
  mesh only.
* GPU runs with advection-dispersion (``ADE_TRANSPORT``) compute the
  transport on the CPU and are much slower than pure hydrodynamics.

Tuning switches (environment variables, all optional):

.. list-table::
   :widths: 35 15 50
   :header-rows: 1

   * - Variable
     - Default
     - Effect
   * - ``FLUXOS_DRY_SKIP``
     - 1
     - 0 = update every cell (no dry-tile skipping; same results, slower)
   * - ``FLUXOS_REBALANCE_STEPS``
     - 200 (CPU), 0 (GPU)
     - steps between load-balance checks; 0 = fixed equal strips
   * - ``FLUXOS_REBALANCE_GAIN``
     - 0.15
     - move the strips only if the busiest process gains more than this
   * - ``FLUXOS_REBALANCE_MAX_COLS_FACTOR``
     - 3
     - a strip is at most this many times the average width (GPU memory cap)
   * - ``FLUXOS_GPU_DEVICE``
     - rank
     - force the GPU index
   * - ``FLUXOS_CUDA_AWARE_MPI``
     - 0
     - 1 = pass GPU buffers straight to a CUDA-aware MPI

CMake Options
-------------

.. list-table::
   :widths: 30 15 55
   :header-rows: 1

   * - Option
     - Default
     - Description
   * - MODE_release
     - OFF
     - Optimised build (``-O3 -march=native -flto``); without it a debug build
       (``-g3``) named ``*_debug`` is produced
   * - USE_MPI
     - OFF
     - MPI domain decomposition (executable ``fluxos_mpi``, or ``fluxos_cuda`` with CUDA)
   * - USE_CUDA
     - OFF
     - NVIDIA GPU solver (executable ``fluxos_cuda``; needs the CUDA Toolkit 11+)
   * - CMAKE_CUDA_ARCHITECTURES
     - 70;75;80;86;89;90
     - GPU compute capabilities to compile for (one value builds faster)
   * - FLUXOS_CUDA_FAST_MATH
     - OFF
     - ``--use_fast_math``: faster, but GPU results drift from the CPU build
   * - FLUXOS_CUDA_FMAD
     - ON
     - fused multiply-add on the GPU; OFF only for verification runs

Triangular-mesh support is always compiled in; the modset's ``MESH_TYPE``
chooses the mesh at run time.

Compiler Optimization Flags
---------------------------

The release build includes aggressive optimization flags for maximum performance:

* ``-O3``: High-level optimization
* ``-march=native``: Optimize for the current CPU architecture
* ``-mtune=native``: Tune for the current CPU
* ``-funroll-loops``: Unroll loops for better performance
* ``-ftree-vectorize``: Enable automatic vectorization
* ``-fno-math-errno``: Disable errno for math functions (faster)
* ``-flto``: Link-time optimization

Platform-Specific Notes
-----------------------

Linux
^^^^^

Most HPC clusters run Linux. Ensure you load the appropriate modules before building:

.. code-block:: bash

   module load gcc/11.2.0
   module load cmake/3.20
   module load armadillo/11.0
   module load openmpi/4.1.1  # if using MPI

macOS
^^^^^

On macOS, install dependencies via Homebrew:

.. code-block:: bash

   brew install cmake armadillo libomp open-mpi

For Apple Silicon (M1/M2), ensure you're using native ARM builds of dependencies.

Windows
^^^^^^^

Windows builds are supported via:

* Visual Studio 2019+ with C++11 support
* MSYS2/MinGW-w64 with GCC
* Windows Subsystem for Linux (WSL) - recommended

Running the Example
-------------------

FLUXOS includes a test case in the ``Working_example/`` directory (Rosa Creek watershed, 859x618 cells at 2m resolution). The repository's ``bin/`` directory is reserved for compiled binaries.

**Regular Mesh:**

.. code-block:: bash

   mkdir -p Results
   ./build/bin/fluxos Working_example/modset.json

**Triangular Mesh:**

First generate the mesh and ``modset.json`` from the DEM by editing the ``_config`` dict (``mesh_type = "triangular"``) and running the template:

.. code-block:: bash

   cd supporting_scripts/1_Model_Config
   python model_config_template.py

Then run FLUXOS with the triangular mesh config produced by the template:

.. code-block:: bash

   cd <repo_root>
   mkdir -p Results
   ./build/bin/fluxos Working_example/modset_trimesh.json

Visualizing Results in Google Earth
-------------------------------------

Export simulation results as KMZ files for animated visualization:

.. code-block:: bash

   # Regular mesh results
   python supporting_scripts/2_Read_Outputs/output_supporting_lib/fluxos_viewer.py \
       --results-dir Results --dem Working_example/Rosa_2m.asc --utm-zone 10

   # Triangular mesh results
   python supporting_scripts/2_Read_Outputs/output_supporting_lib/fluxos_viewer.py \
       --results-dir Results --dem Working_example/Rosa_2m.asc \
       --mesh-type triangular --utm-zone 10

   # Open in Google Earth
   open fluxos_regular.kmz    # macOS
   xdg-open fluxos_regular.kmz  # Linux

Use the time slider in Google Earth to animate through simulation timesteps.

Benchmark Results
-----------------

Tested on the Rosa Creek example (859x618 grid, 5h simulation, 1h output steps) on Apple M-series:

.. list-table::
   :widths: 30 25 25 20
   :header-rows: 1

   * - Configuration
     - Mesh Type
     - Wall Time
     - Output Size
   * - OpenMP (release)
     - Regular (530K cells)
     - 4.73 s
     - 210 MB (6 x 35 MB .txt)
   * - OpenMP (release)
     - Triangular (4528 cells)
     - 0.85 s
     - 9.2 MB (6 x 1.5 MB .vtu)

.. note::

   CUDA acceleration requires an NVIDIA GPU (not available on macOS ARM).
   MPI domain decomposition is available for distributed computing on HPC clusters.

Verifying the Build
-------------------

After building, verify the executable:

.. code-block:: bash

   # Check executable exists
   ls -la build/bin/fluxos

   # Run with the example case
   ./build/bin/fluxos Working_example/modset.json

Troubleshooting
---------------

**Armadillo not found:**

Ensure Armadillo is installed and its include/library paths are accessible:

.. code-block:: bash

   # Check Armadillo installation
   find /usr -name "armadillo" 2>/dev/null

   # Set paths if needed
   cmake -DARMADILLO_INCLUDE_DIR=/path/to/include \
         -DARMADILLO_LIBRARY=/path/to/libarmadillo.so ..

**OpenMP not found:**

For GCC, OpenMP is usually included. For Clang on macOS:

.. code-block:: bash

   brew install libomp
   export OpenMP_ROOT=$(brew --prefix)/opt/libomp

**MPI not found:**

Ensure MPI is in your PATH:

.. code-block:: bash

   which mpicc mpicxx

   # If using environment modules
   module load openmpi

**Link-time optimization (LTO) errors:**

If LTO causes issues, disable it:

.. code-block:: bash

   cmake -DMODE_release=ON -DCMAKE_CXX_FLAGS="-O3 -march=native" ..

**CUDA not found:**

Ensure CUDA Toolkit is installed and ``nvcc`` is in your PATH:

.. code-block:: bash

   # Check CUDA installation
   nvcc --version
   nvidia-smi

   # Set CUDA path if needed
   export CUDA_HOME=/usr/local/cuda
   export PATH=$CUDA_HOME/bin:$PATH

**CUDA compute capability mismatch:**

If you get architecture-related errors, specify your GPU's compute capability:

.. code-block:: bash

   cmake -DMODE_release=ON -DUSE_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES=75 ..  # RTX 2080
   cmake -DMODE_release=ON -DUSE_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES=86 ..  # RTX 3090
