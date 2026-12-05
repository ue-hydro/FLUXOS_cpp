What's New in Version 2
==================================

FLUXOS version 2 lives on the ``version_2`` branch of
https://github.com/ue-hydro/FLUXOS_cpp. It makes the regular-mesh solver run
on every parallel back end (OpenMP, MPI, one GPU, several GPUs) with the same
results, and makes it fast enough for street-scale grids of tens to hundreds
of millions of cells.

Getting version 2
-----------------

.. code-block:: bash

   # new clone
   git clone -b version_2 https://github.com/ue-hydro/FLUXOS_cpp.git
   cd FLUXOS_cpp

   # existing clone
   git fetch origin
   git switch version_2

Then build and run as described in :doc:`Build` ("Build and Run: the Four
Parallel Modes").

Main changes (regular mesh)
---------------------------

**Parallel back ends**

* **MPI works.** The grid is cut into strips of whole columns, one per MPI
  process, with one ghost column on each side. Rank 0 reads the inputs once
  and sends each rank its strip. Output is written in parallel with MPI-IO,
  and the files are byte-identical to a serial run for any number of
  processes.
* **Several GPUs.** The CUDA build combined with MPI runs one process per
  GPU, on one or several nodes, and exchanges the ghost columns between GPUs
  every step. 1, 2 and 4 GPUs write identical files. A CUDA-aware MPI can be
  used with ``FLUXOS_CUDA_AWARE_MPI=1``.
* **One solver core** (``solver_core.h``) is shared by the CPU and GPU code,
  so both compute the same thing; the GPU agrees with the CPU to about
  1e-11 m on grids of 2.5 m and coarser.

**Speed**

* **Exact dry-tile skipping.** The grid is processed in 32×8 tiles and dry
  tiles that cannot get wet in the step are skipped, without changing the
  results (``FLUXOS_DRY_SKIP=0`` turns it off).
* **Dynamic load balancing** of the MPI strips by wet area, on by default on
  CPUs (``FLUXOS_REBALANCE_STEPS``), off on GPUs.
* **Parallel result writer** and a fast DEM reader: writing 92 M cells now
  takes about 1 s instead of 30 s.
* Measured on one node with 4 A100 GPUs: one GPU is about 5× faster than all
  128 CPU cores on a typical flood and about 27× faster on an all-wet domain;
  see :doc:`HPC` for the full table.

**Physics and inputs**

* Time-varying **water-level (stage) boundary** for the regular mesh.
* Optional **Manning bed friction** (``MANNING_N``).
* The real cell size is used in the fluxes.

**Fixes**

* North/east bias in the regular-mesh fluxes.
* Bank oscillation (Courant number 0.5), north-west corner bed and edge-weir
  out-of-bounds access.
* Uninitialised simulation clock and state matrices.
* GPU start-up crash (``cuda_memory`` is now compiled as host C++, because
  Armadillo's matrix layout differs under ``nvcc``).

Upgrading from version 1
------------------------

* **Requirements:** C++17 compiler and CMake 3.18 or newer.
* **Executables:** ``fluxos`` (OpenMP), ``fluxos_mpi`` (MPI + OpenMP),
  ``fluxos_cuda`` (one GPU, or several GPUs when built with MPI).
* **Inputs:** version 1 modset files run unchanged.
* **Results:** regular-mesh results differ from version 1 because of the
  fixes above (version 1 had a north/east bias and an oscillation at banks).
  Re-run reference cases instead of comparing them with version 1 output.
  Triangular-mesh results are unchanged.
* On grids of 1.25 m and finer, any change of compiler, flags or hardware
  changes local depths by centimetres to decimetres while totals agree; see
  :doc:`Build`.
