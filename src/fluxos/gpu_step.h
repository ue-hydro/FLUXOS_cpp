// Copyright 2026, Diogo Costa, diogo.costa@uevora.pt
// This file is part of the FLUXOS model.

// This program, FLUXOS, is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.

// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <http://www.gnu.org/licenses/>.

// Host side of one regular-mesh GPU time step (one GPU per MPI rank).

#ifndef GPU_STEP_H_INCLUDED
#define GPU_STEP_H_INCLUDED

#ifdef USE_CUDA

#include <fstream>
#include <vector>

#include "GlobVar.h"
#include "cuda_memory.h"
#include "soil_infiltration.h"

// Pick this rank's GPU (node-local rank % devices); call before gpu_init.
void gpu_select_device(bool verbose);

// Upload the strip, set up the dry-tile flags and boundary lists.
void gpu_init(GlobVar& ds, CudaMemoryManager& cm, std::ofstream& log);

// Active tiles + Courant condition (local values; caller reduces).
void gpu_courant(GlobVar& ds, CudaMemoryManager& cm, double& dt_min, double& h_max);

// Rain, inflow, soil, stage boundary. Returns true on error.
bool gpu_forcing(GlobVar& ds, CudaMemoryManager& cm, int nchem,
                 const SoilConfig& soil_config);

// One hydrodynamic step with halo exchanges between GPUs.
void gpu_hydro(GlobVar& ds, CudaMemoryManager& cm);

// Advection-dispersion on the CPU with the GPU's flow fields.
void gpu_ade(GlobVar& ds, CudaMemoryManager& cm, int it, int ichem);

// Steady-state check (local max |h - h0|).
double gpu_max_dh(CudaMemoryManager& cm);

// Results to the host copy before write_results.
void gpu_download_output(GlobVar& ds, CudaMemoryManager& cm);

// Load balancing: work per column from the active tiles; full state to the
// host before the strips move; rebuild the GPU arrays after.
std::vector<double> gpu_column_weights(GlobVar& ds, CudaMemoryManager& cm);
void gpu_download_all(GlobVar& ds, CudaMemoryManager& cm);
void gpu_reinit(GlobVar& ds, CudaMemoryManager& cm, std::ofstream& log);

#endif // USE_CUDA
#endif // GPU_STEP_H_INCLUDED
