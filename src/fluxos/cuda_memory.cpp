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

// GPU memory of the regular-mesh solver: see cuda_memory.h
//
// This file holds no kernels and is compiled by the host C++ compiler, not
// nvcc, on purpose: it reads GlobVar's arma::Mat fields, and Armadillo drops
// its __aligned__ attribute on Mat::mem under nvcc (compiler_setup.hpp), so
// an nvcc-compiled object sees a different Mat layout than the .cpp files
// (the data pointer reads as null). Keep Armadillo out of every .cu file.

#ifdef USE_CUDA

#include <cuda_runtime.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

#include "cuda_memory.h"
#include "GlobVar.h"

#define CUDA_CHECK(call)                                                       \
    do {                                                                        \
        cudaError_t err_ = (call);                                              \
        if (err_ != cudaSuccess) {                                              \
            fprintf(stderr, "CUDA error at %s:%d: %s\n", __FILE__, __LINE__,    \
                    cudaGetErrorString(err_));                                  \
            exit(EXIT_FAILURE);                                                 \
        }                                                                       \
    } while (0)

void cuda_copy_d2h(void* dst, const void* src, size_t bytes) {
    CUDA_CHECK(cudaMemcpy(dst, src, bytes, cudaMemcpyDeviceToHost));
}
void cuda_copy_h2d(void* dst, const void* src, size_t bytes) {
    CUDA_CHECK(cudaMemcpy(dst, src, bytes, cudaMemcpyHostToDevice));
}
void cuda_sync() { CUDA_CHECK(cudaDeviceSynchronize()); }

int cuda_select_device(int local_rank, int verbose)
{
    int ndev = 0;
    CUDA_CHECK(cudaGetDeviceCount(&ndev));
    if (ndev < 1) {
        fprintf(stderr, "ERROR: no CUDA device visible\n");
        exit(EXIT_FAILURE);
    }
    int dev = local_rank % ndev;
    if (const char* e = getenv("FLUXOS_GPU_DEVICE")) dev = atoi(e) % ndev;
    CUDA_CHECK(cudaSetDevice(dev));
    if (verbose) {
        cudaDeviceProp p;
        CUDA_CHECK(cudaGetDeviceProperties(&p, dev));
        printf("CUDA device %d of %d: %s (%.1f GB, compute %d.%d)\n",
               dev, ndev, p.name, p.totalGlobalMem / 1e9, p.major, p.minor);
    }
    return dev;
}

namespace {
template <typename T>
void dalloc(T** p, size_t n, size_t& bytes) {
    CUDA_CHECK(cudaMalloc(reinterpret_cast<void**>(p), (n ? n : 1) * sizeof(T)));
    CUDA_CHECK(cudaMemset(*p, 0, (n ? n : 1) * sizeof(T)));
    bytes += n * sizeof(T);
}
template <typename T>
void dfree(T*& p) { if (p) { cudaFree(p); p = nullptr; } }
template <typename T>
void up_impl(T* d, const arma::Mat<T>& m, size_t n_dev, const char* what, int line) {
    if (m.n_elem != n_dev || d == nullptr || m.memptr() == nullptr) {
        fprintf(stderr, "GPU upload of %s (cuda_memory.cpp:%d): host %llu x %llu = %llu elements"
                " at %p, device %llu elements at %p\n", what, line,
                (unsigned long long)m.n_rows, (unsigned long long)m.n_cols,
                (unsigned long long)m.n_elem, (const void*)m.memptr(),
                (unsigned long long)n_dev, (void*)d);
        exit(EXIT_FAILURE);
    }
    cudaError_t err_ = cudaMemcpy(d, m.memptr(), m.n_elem * sizeof(T), cudaMemcpyHostToDevice);
    if (err_ != cudaSuccess) {
        fprintf(stderr, "CUDA error uploading %s (cuda_memory.cpp:%d, %llu elements): %s\n", what,
                line, (unsigned long long)m.n_elem, cudaGetErrorString(err_));
        exit(EXIT_FAILURE);
    }
}
template <typename T>
void down(arma::Mat<T>& m, const T* d) {
    CUDA_CHECK(cudaMemcpy(m.memptr(), d, m.n_elem * sizeof(T), cudaMemcpyDeviceToHost));
}
} // namespace

// every grid field has MROWS x MCOLS elements on both sides
#define up(d, m) up_impl((d), (m), grid.total, #m, __LINE__)

CudaMemoryManager::~CudaMemoryManager() { if (allocated_) deallocate(); }

void CudaMemoryManager::update_scalars(GlobVar& ds)
{
    CudaGridData& g = grid;
    g.NROWS = static_cast<unsigned int>(ds.NROWS);
    g.NCOLS = static_cast<unsigned int>(ds.NCOLS);
    g.icol_edge_w = ds.icol_edge_w;
    g.icol_edge_e = ds.icol_edge_e;
    g.hdry = ds.hdry;
    g.gacc = ds.gacc;
    g.nuem = ds.nuem;
    g.cvdef = ds.cvdef;
    g.dtfl = ds.dtfl;
    g.dxy = ds.dxy;
    g.arbase = ds.arbase;
    g.manning_n = ds.manning_n;
    g.cfl = ds.cfl;
    g.NODATA = ds.NODATA_VALUE;
}

void CudaMemoryManager::allocate_and_upload(GlobVar& ds)
{
    CudaGridData& g = grid;
    g.MROWS = ds.MROWS;
    g.MCOLS = ds.MCOLS;
    g.total = ds.MROWS * ds.MCOLS;
    update_scalars(ds);
    const size_t n = g.total;
    bytes_ = 0;

    dalloc(&g.d_z, n, bytes_);   dalloc(&g.d_zb, n, bytes_);  dalloc(&g.d_h, n, bytes_);
    dalloc(&g.d_qx, n, bytes_);  dalloc(&g.d_qy, n, bytes_);  dalloc(&g.d_us, n, bytes_);
    dalloc(&g.d_ks, n, bytes_);  dalloc(&g.d_twet, n, bytes_); dalloc(&g.d_h0, n, bytes_);
    dalloc(&g.d_fe1, n, bytes_); dalloc(&g.d_fe2, n, bytes_); dalloc(&g.d_fe3, n, bytes_);
    dalloc(&g.d_fn1, n, bytes_); dalloc(&g.d_fn2, n, bytes_); dalloc(&g.d_fn3, n, bytes_);
    dalloc(&g.d_ldry, n, bytes_); dalloc(&g.d_neumann, n, bytes_); dalloc(&g.d_ldry_prev, n, bytes_);

    up(g.d_z, *ds.z);   up(g.d_zb, *ds.zb);  up(g.d_h, *ds.h);
    up(g.d_qx, *ds.qx); up(g.d_qy, *ds.qy);  up(g.d_us, *ds.us);
    up(g.d_ks, *ds.ks); up(g.d_twet, *ds.twetimetracer); up(g.d_h0, *ds.h0);
    up(g.d_fe1, *ds.fe_1); up(g.d_fe2, *ds.fe_2); up(g.d_fe3, *ds.fe_3);
    up(g.d_fn1, *ds.fn_1); up(g.d_fn2, *ds.fn_2); up(g.d_fn3, *ds.fn_3);
    up(g.d_ldry, *ds.ldry); up(g.d_neumann, *ds.innerNeumannBCWeir);
    up(g.d_ldry_prev, *ds.ldry_prev);

    if (ds.wl_bc_enabled && ds.wl_bc_mask) {
        dalloc(&g.d_wl_mask, n, bytes_);
        up(g.d_wl_mask, *ds.wl_bc_mask);
        g.nwl = static_cast<unsigned int>(ds.wl_bc_irow.size());
        dalloc(&g.d_wl_ir, g.nwl, bytes_);   dalloc(&g.d_wl_ic, g.nwl, bytes_);
        dalloc(&g.d_wl_irin, g.nwl, bytes_); dalloc(&g.d_wl_icin, g.nwl, bytes_);
        dalloc(&g.d_wl_dv, 4 * (size_t)g.nwl, bytes_);   // dv, h_new, qx, qy
        if (g.nwl) {
            cuda_copy_h2d(g.d_wl_ir, ds.wl_bc_irow.data(), g.nwl * sizeof(unsigned int));
            cuda_copy_h2d(g.d_wl_ic, ds.wl_bc_icol.data(), g.nwl * sizeof(unsigned int));
            cuda_copy_h2d(g.d_wl_irin, ds.wl_bc_irow_in.data(), g.nwl * sizeof(unsigned int));
            cuda_copy_h2d(g.d_wl_icin, ds.wl_bc_icol_in.data(), g.nwl * sizeof(unsigned int));
        }
    }
    dalloc(&g.d_wl_vol, 3, bytes_);
    {
        const double v[3] = {ds.wl_bc_vol_in, ds.wl_bc_vol_out, ds.wl_bc_vol_cum};
        cuda_copy_h2d(g.d_wl_vol, v, sizeof(v));
    }

    g.soil = ds.soil_infiltration_enabled && ds.soil_Ks;
    if (g.soil) {
        dalloc(&g.d_soil_rate, n, bytes_); dalloc(&g.d_soil_Ks, n, bytes_);
        dalloc(&g.d_soil_f0, n, bytes_);   dalloc(&g.d_soil_k, n, bytes_);
        dalloc(&g.d_soil_twet, n, bytes_);
        up(g.d_soil_rate, *ds.soil_infil_rate); up(g.d_soil_Ks, *ds.soil_Ks);
        up(g.d_soil_f0, *ds.soil_f0); up(g.d_soil_k, *ds.soil_k);
        up(g.d_soil_twet, *ds.soil_wetting_time);
    }

    // tiles (flags are set by gpu_step.cpp)
    g.ntr = (g.NROWS + g.TR - 1) / g.TR;
    g.ntc = (g.NCOLS + g.TC - 1) / g.TC;
    g.ntiles = static_cast<size_t>(g.ntr) * g.ntc;
    dalloc(&g.d_w1, g.ntiles, bytes_);  dalloc(&g.d_w2, g.ntiles, bytes_);
    dalloc(&g.d_wnew, g.ntiles, bytes_); dalloc(&g.d_touched, g.ntiles, bytes_);
    dalloc(&g.d_act, g.ntiles, bytes_);
    dalloc(&g.d_edge_send, 2 * (size_t)g.ntr, bytes_);
    dalloc(&g.d_edge_recv, 2 * (size_t)g.ntr, bytes_);
    dalloc(&g.d_active_count, 1, bytes_);
    dalloc(&g.d_blk_min, g.ntiles, bytes_); dalloc(&g.d_blk_max, g.ntiles, bytes_);
    dalloc(&g.d_red, 2, bytes_);

    // halo: up to 8 fields per side
    g.halo_cap = 8 * g.MROWS;
    dalloc(&g.d_halo_send, 2 * g.halo_cap, bytes_);
    dalloc(&g.d_halo_recv, 2 * g.halo_cap, bytes_);
    CUDA_CHECK(cudaMallocHost(reinterpret_cast<void**>(&g.h_halo_send), 2 * g.halo_cap * sizeof(double)));
    CUDA_CHECK(cudaMallocHost(reinterpret_cast<void**>(&g.h_halo_recv), 2 * g.halo_cap * sizeof(double)));

    allocated_ = true;
}

void CudaMemoryManager::deallocate()
{
    if (!allocated_) return;
    CudaGridData& g = grid;
    dfree(g.d_z); dfree(g.d_zb); dfree(g.d_h); dfree(g.d_qx); dfree(g.d_qy);
    dfree(g.d_us); dfree(g.d_ks); dfree(g.d_twet); dfree(g.d_h0);
    dfree(g.d_fe1); dfree(g.d_fe2); dfree(g.d_fe3);
    dfree(g.d_fn1); dfree(g.d_fn2); dfree(g.d_fn3);
    dfree(g.d_ldry); dfree(g.d_neumann); dfree(g.d_ldry_prev); dfree(g.d_wl_mask);
    dfree(g.d_soil_rate); dfree(g.d_soil_Ks); dfree(g.d_soil_f0); dfree(g.d_soil_k); dfree(g.d_soil_twet);
    dfree(g.d_w1); dfree(g.d_w2); dfree(g.d_wnew); dfree(g.d_touched); dfree(g.d_act);
    dfree(g.d_edge_send); dfree(g.d_edge_recv);
    dfree(g.d_active_count); dfree(g.d_blk_min); dfree(g.d_blk_max); dfree(g.d_red);
    dfree(g.d_wl_ir); dfree(g.d_wl_ic); dfree(g.d_wl_irin); dfree(g.d_wl_icin);
    dfree(g.d_wl_dv); dfree(g.d_wl_vol);
    dfree(g.d_halo_send); dfree(g.d_halo_recv);
    if (g.h_halo_send) { cudaFreeHost(g.h_halo_send); g.h_halo_send = nullptr; }
    if (g.h_halo_recv) { cudaFreeHost(g.h_halo_recv); g.h_halo_recv = nullptr; }
    allocated_ = false;
}

void CudaMemoryManager::download_output(GlobVar& ds)
{
    CudaGridData& g = grid;
    down(*ds.z, g.d_z); down(*ds.h, g.d_h);
    down(*ds.qx, g.d_qx); down(*ds.qy, g.d_qy); down(*ds.us, g.d_us);
    down(*ds.twetimetracer, g.d_twet);
    down(*ds.fe_1, g.d_fe1); down(*ds.fn_1, g.d_fn1);
    down(*ds.ldry, g.d_ldry); down(*ds.h0, g.d_h0);
    if (g.soil) { down(*ds.soil_infil_rate, g.d_soil_rate); down(*ds.soil_wetting_time, g.d_soil_twet); }
    double v[3];
    cuda_copy_d2h(v, g.d_wl_vol, sizeof(v));
    ds.wl_bc_vol_in = v[0]; ds.wl_bc_vol_out = v[1]; ds.wl_bc_vol_cum = v[2];
}

void CudaMemoryManager::download_forcing_fields(GlobVar& ds)
{
    CudaGridData& g = grid;
    down(*ds.z, g.d_z); down(*ds.h, g.d_h); down(*ds.h0, g.d_h0);
    down(*ds.qx, g.d_qx); down(*ds.qy, g.d_qy); down(*ds.ldry, g.d_ldry);
    if (g.soil) { down(*ds.soil_infil_rate, g.d_soil_rate); down(*ds.soil_wetting_time, g.d_soil_twet); }
    double v[3];
    cuda_copy_d2h(v, g.d_wl_vol, sizeof(v));
    ds.wl_bc_vol_in = v[0]; ds.wl_bc_vol_out = v[1]; ds.wl_bc_vol_cum = v[2];
}

void CudaMemoryManager::upload_forcing_fields(GlobVar& ds)
{
    CudaGridData& g = grid;
    up(g.d_z, *ds.z); up(g.d_h, *ds.h); up(g.d_h0, *ds.h0);
    up(g.d_qx, *ds.qx); up(g.d_qy, *ds.qy); up(g.d_ldry, *ds.ldry);
    if (g.soil) { up(g.d_soil_rate, *ds.soil_infil_rate); up(g.d_soil_twet, *ds.soil_wetting_time); }
    const double v[3] = {ds.wl_bc_vol_in, ds.wl_bc_vol_out, ds.wl_bc_vol_cum};
    cuda_copy_h2d(g.d_wl_vol, v, sizeof(v));
}

void CudaMemoryManager::download_all(GlobVar& ds)
{
    CudaGridData& g = grid;
    download_output(ds);   // z h qx qy us twet fe1 fn1 ldry h0 soil, BC volumes
    down(*ds.fe_2, g.d_fe2); down(*ds.fe_3, g.d_fe3);
    down(*ds.fn_2, g.d_fn2); down(*ds.fn_3, g.d_fn3);
    down(*ds.ldry_prev, g.d_ldry_prev);
}

void CudaMemoryManager::download_ade_fields(GlobVar& ds)
{
    CudaGridData& g = grid;
    down(*ds.h, g.d_h); down(*ds.h0, g.d_h0); down(*ds.ldry, g.d_ldry);
    down(*ds.fe_1, g.d_fe1); down(*ds.fn_1, g.d_fn1);
}

#endif // USE_CUDA
