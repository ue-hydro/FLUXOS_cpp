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

// ---------------------------------------------------------------------------
// GPU (CUDA) state of the regular-mesh solver on one rank.
//
// The whole model state lives on the GPU for the entire run. The host copy
// (GlobVar) is refreshed only when results are written (and every step only
// when the advection-dispersion module is on). Several GPUs = several MPI
// ranks, one GPU each, exchanging one ghost column per side (gpu_step.cpp).
// ---------------------------------------------------------------------------

#ifndef CUDA_MEMORY_H_INCLUDED
#define CUDA_MEMORY_H_INCLUDED

#ifdef USE_CUDA

#include <cstddef>

class GlobVar;

struct CudaGridData {
    // ---- layout ------------------------------------------------------------
    size_t MROWS = 0, MCOLS = 0, total = 0;
    unsigned int NROWS = 0, NCOLS = 0;
    unsigned int icol_edge_w = 1, icol_edge_e = 0;

    // ---- constants (refreshed every step) ----------------------------------
    double hdry = 0, gacc = 0, nuem = 0, cvdef = 0, dtfl = 0;
    double dxy = 0, arbase = 0, manning_n = 0, cfl = 0, NODATA = 0;

    // ---- model fields (device) ---------------------------------------------
    double *d_z = nullptr, *d_zb = nullptr, *d_h = nullptr;
    double *d_qx = nullptr, *d_qy = nullptr, *d_us = nullptr, *d_ks = nullptr;
    double *d_twet = nullptr, *d_h0 = nullptr;
    double *d_fe1 = nullptr, *d_fe2 = nullptr, *d_fe3 = nullptr;
    double *d_fn1 = nullptr, *d_fn2 = nullptr, *d_fn3 = nullptr;
    float  *d_ldry = nullptr, *d_neumann = nullptr, *d_ldry_prev = nullptr;
    float  *d_wl_mask = nullptr;                 // stage-boundary cells (optional)

    // ---- soil infiltration (optional) --------------------------------------
    bool soil = false;
    double *d_soil_rate = nullptr, *d_soil_Ks = nullptr, *d_soil_f0 = nullptr;
    double *d_soil_k = nullptr, *d_soil_twet = nullptr;

    // ---- dry-tile skipping -------------------------------------------------
    unsigned int TR = 32, TC = 8, ntr = 0, ntc = 0;
    size_t ntiles = 0;
    unsigned char *d_w1 = nullptr, *d_w2 = nullptr, *d_wnew = nullptr;
    unsigned char *d_touched = nullptr, *d_act = nullptr;
    unsigned long long *d_active_count = nullptr;
    unsigned char *d_edge_send = nullptr, *d_edge_recv = nullptr;   // [west | east], ntr each
    bool tiles_enabled = true, tiles_all = false;
    unsigned long long tile_steps = 0;

    // ---- reductions --------------------------------------------------------
    double *d_blk_min = nullptr, *d_blk_max = nullptr, *d_red = nullptr;

    // ---- water-level boundary cells (this rank) ------------------------------
    unsigned int nwl = 0;
    unsigned int *d_wl_ir = nullptr, *d_wl_ic = nullptr;
    unsigned int *d_wl_irin = nullptr, *d_wl_icin = nullptr;
    double *d_wl_dv = nullptr;
    double *d_wl_vol = nullptr;                   // [vin, vout, cum] since start

    // ---- halo exchange buffers ---------------------------------------------
    size_t halo_cap = 0;                          // doubles per side
    double *d_halo_send = nullptr, *d_halo_recv = nullptr;   // [west | east]
    double *h_halo_send = nullptr, *h_halo_recv = nullptr;   // pinned host
};

class CudaMemoryManager {
public:
    CudaGridData grid;

    CudaMemoryManager() = default;
    ~CudaMemoryManager();

    // Allocate the device fields for ds (local strip) and copy everything.
    void allocate_and_upload(GlobVar& ds);
    void deallocate();

    // Fields written to the results file (+ wet flags, h0, soil rate).
    void download_output(GlobVar& ds);
    // Fields changed by the forcing modules (host forcing path, ADE runs).
    void download_forcing_fields(GlobVar& ds);
    void upload_forcing_fields(GlobVar& ds);
    // Fields read by the CPU advection-dispersion solver.
    void download_ade_fields(GlobVar& ds);
    // Every evolving field (before the strips are rebalanced).
    void download_all(GlobVar& ds);

    // Constants that change every step.
    void update_scalars(GlobVar& ds);

    size_t bytes_allocated() const { return bytes_; }

private:
    bool allocated_ = false;
    size_t bytes_ = 0;
};

// Thin wrappers so host .cpp files need no CUDA headers
void cuda_copy_d2h(void* dst, const void* src, size_t bytes);
void cuda_copy_h2d(void* dst, const void* src, size_t bytes);
void cuda_sync();
// One GPU per rank on a node: device = node-local rank % devices
// (FLUXOS_GPU_DEVICE overrides). Returns the device id used.
int cuda_select_device(int local_rank, int verbose);

#endif // USE_CUDA
#endif // CUDA_MEMORY_H_INCLUDED
