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

// Launchers of the regular-mesh GPU kernels (cuda_kernels.cu). Every kernel
// applies a solver_core.h function; plain C++ declarations so that host
// files need no CUDA headers.

#ifndef CUDA_KERNELS_H_INCLUDED
#define CUDA_KERNELS_H_INCLUDED

#ifdef USE_CUDA

#include "cuda_memory.h"

// Wet flags of the first / last tile column -> d_edge_send [west | east]
void gpu_k_edge_flags(CudaGridData& g);
// Active tiles of the coming step (all = rain / soil / warm-up); with
// neighbours, d_edge_recv holds their edge-tile wet flags.
void gpu_k_tiles_begin(CudaGridData& g, bool all, bool west_nbr, bool east_nbr);

// Courant condition over the active tiles -> local min dt, max depth
void gpu_k_courant(CudaGridData& g, double& dt_min, double& h_max);

// Forcing
void gpu_k_meteo(CudaGridData& g, double meteoi);
void gpu_k_inflow(CudaGridData& g, unsigned int irow, unsigned int icol, double inflowi);
void gpu_k_water_level(CudaGridData& g, double level, bool zero_vel, bool sequential);
void gpu_k_soil(CudaGridData& g);

// Hydrodynamics sweeps over the active tiles
void gpu_k_phase1(CudaGridData& g);
void gpu_k_flux(CudaGridData& g);
void gpu_k_update(CudaGridData& g);   // also flags wet tiles; rotates history

// Halo: pack the first / last interior columns of the listed fields into
// d_halo_send [west | east]; unpack d_halo_recv into the ghost columns.
// nd double fields then nf float fields (nd + nf <= 8).
void gpu_k_halo_pack(CudaGridData& g, double* const* dfields, int nd,
                     float* const* ffields, int nf, bool both);
void gpu_k_halo_unpack(CudaGridData& g, double* const* dfields, int nd,
                       float* const* ffields, int nf, bool west, bool east);

// Steady-state check: max |h - h0| over the interior
double gpu_k_max_dh(CudaGridData& g);

// Mean fraction of active tiles over the run (statistics)
double cuda_tiles_mean_active_fraction();
// Bank the statistics of g before its arrays are rebuilt (rebalance)
void cuda_tiles_stats_flush(const CudaGridData& g);

#endif // USE_CUDA
#endif // CUDA_KERNELS_H_INCLUDED
