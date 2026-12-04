#!/bin/bash
# Build FLUXOS on Deucalion (x86 / A100 nodes): CPU (OpenMP + MPI) and
# GPU (CUDA + MPI, one GPU per rank) binaries.
#   bash build_deucalion.sh SRC_DIR BUILD_ROOT
# Run it on the node type that will run the model (-march=native).
set -euo pipefail
SRC=$(readlink -f "$1"); B=$(readlink -f "$2")
module purge
module load foss/2023a CUDA/12.1.1 Armadillo/12.6.2-foss-2023a \
            HDF5/1.14.0-gompi-2023a CMake/3.31.8-GCCcore-12.3.0
mkdir -p "$B"
cmake -S "$SRC" -B "$B/cpu_mpi" -DMODE_release=ON -DCMAKE_BUILD_TYPE=Release \
      -DUSE_MPI=ON > "$B/cpu_mpi.cfg.log"
cmake --build "$B/cpu_mpi" -j "${BUILD_JOBS:-32}" > "$B/cpu_mpi.build.log" 2>&1 \
  || { tail -40 "$B/cpu_mpi.build.log"; exit 1; }
cmake -S "$SRC" -B "$B/gpu_mpi" -DMODE_release=ON -DCMAKE_BUILD_TYPE=Release \
      -DUSE_MPI=ON -DUSE_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES=80 > "$B/gpu_mpi.cfg.log"
cmake --build "$B/gpu_mpi" -j "${BUILD_JOBS:-32}" > "$B/gpu_mpi.build.log" 2>&1 \
  || { tail -60 "$B/gpu_mpi.build.log"; exit 1; }
ls -l "$B"/cpu_mpi/bin "$B"/gpu_mpi/bin
