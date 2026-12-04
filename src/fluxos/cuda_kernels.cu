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
// Regular-mesh GPU kernels. Each kernel applies one solver_core.h function,
// so the GPU computes the same physics as the CPU build.
//
// Work is organised in tiles of TR x TC cells (32 rows x 8 columns): one
// CUDA block per tile, threadIdx.x along the rows (contiguous in memory, so
// a warp reads 32 consecutive doubles). Inactive (dry) tiles return at
// once; see the dry-tile skipping notes in hydrodynamics_calc.cpp.
// ---------------------------------------------------------------------------

#ifdef USE_CUDA

#include <cuda_runtime.h>
#include <cstdio>
#include <cstdlib>

#include "cuda_kernels.h"
#include "solver_core.h"

#define CUDA_CHECK(call)                                                       \
    do {                                                                        \
        cudaError_t err_ = (call);                                              \
        if (err_ != cudaSuccess) {                                              \
            fprintf(stderr, "CUDA error at %s:%d: %s\n", __FILE__, __LINE__,    \
                    cudaGetErrorString(err_));                                  \
            exit(EXIT_FAILURE);                                                 \
        }                                                                       \
    } while (0)
#define CUDA_LAUNCH_CHECK() CUDA_CHECK(cudaGetLastError())

namespace {

constexpr int TILE_THREADS = 256;      // TR * TC
constexpr int RED_THREADS = 1024;

// statistics for cuda_tiles_mean_active_fraction()
const CudaGridData* g_last = nullptr;

fx::Grid view(const CudaGridData& c)
{
    fx::Grid g;
    g.MROWS = c.MROWS;
    g.NROWS = c.NROWS;
    g.NCOLS = c.NCOLS;
    g.icol_edge_w = c.icol_edge_w;
    g.icol_edge_e = c.icol_edge_e;
    g.hdry = c.hdry; g.gacc = c.gacc; g.nuem = c.nuem; g.cvdef = c.cvdef;
    g.dtfl = c.dtfl; g.dxy = c.dxy; g.arbase = c.arbase; g.manning_n = c.manning_n;
    g.zb = c.d_zb; g.ks = c.d_ks; g.neumann = c.d_neumann; g.wl_mask = c.d_wl_mask;
    g.z = c.d_z; g.h = c.d_h; g.qx = c.d_qx; g.qy = c.d_qy; g.us = c.d_us;
    g.twet = c.d_twet; g.ldry = c.d_ldry;
    g.fe1 = c.d_fe1; g.fe2 = c.d_fe2; g.fe3 = c.d_fe3;
    g.fn1 = c.d_fn1; g.fn2 = c.d_fn2; g.fn3 = c.d_fn3;
    return g;
}

struct TileGeo {
    unsigned int TR, TC, ntr, NROWS, NCOLS;
};

TileGeo geo(const CudaGridData& c) { return TileGeo{c.TR, c.TC, c.ntr, c.NROWS, c.NCOLS}; }

__device__ __forceinline__ bool tile_cell(const TileGeo& t, unsigned int k,
                                          unsigned int& irow, unsigned int& icol)
{
    const unsigned int tr = k % t.ntr, tc = k / t.ntr;
    irow = 1 + tr * t.TR + threadIdx.x;
    icol = 1 + tc * t.TC + threadIdx.y;
    return irow <= t.NROWS && icol <= t.NCOLS;
}

__device__ __forceinline__ unsigned int tid2() { return threadIdx.x + threadIdx.y * blockDim.x; }

// ------------------------------------------------------------------- tiles
__global__ void k_edge_flags(const unsigned char* w1, const unsigned char* w2,
                             const unsigned char* touched, unsigned int ntr,
                             unsigned int ntc, unsigned char* out)
{
    const unsigned int r = blockIdx.x * blockDim.x + threadIdx.x;
    if (r >= ntr) return;
    const size_t kw = r, ke = r + (size_t)(ntc - 1) * ntr;
    out[r] = w1[kw] | w2[kw] | touched[kw];
    out[ntr + r] = w1[ke] | w2[ke] | touched[ke];
}

__global__ void k_tiles_begin(unsigned char* act, const unsigned char* w1,
                              const unsigned char* w2, const unsigned char* touched,
                              unsigned int ntr, unsigned int ntc, int all,
                              int west_nbr, int east_nbr, const unsigned char* edge_recv,
                              unsigned long long* active_count)
{
    const size_t k = blockIdx.x * (size_t)blockDim.x + threadIdx.x;
    const size_t nt = (size_t)ntr * ntc;
    if (k >= nt) return;
    const unsigned int tr = k % ntr, tc = k / ntr;
    unsigned char a = all ? 1 : 0;
    if (!a) {
        const unsigned int ra = tr ? tr - 1 : 0, rb = min(tr + 1, ntr - 1);
        const unsigned int ca = tc ? tc - 1 : 0, cb = min(tc + 1, ntc - 1);
        for (unsigned int c = ca; c <= cb && !a; c++)
            for (unsigned int r = ra; r <= rb; r++) {
                const size_t j = r + (size_t)c * ntr;
                if (w1[j] | w2[j] | touched[j]) { a = 1; break; }
            }
        // neighbour ranks' edge tiles (rows tr-1..tr+1)
        for (unsigned int r = ra; r <= rb && !a; r++) {
            if (tc == 0 && west_nbr && edge_recv[r]) a = 1;
            if (tc == ntc - 1 && east_nbr && edge_recv[ntr + r]) a = 1;
        }
    }
    act[k] = a;
    if (a) atomicAdd(active_count, 1ULL);
}

// ----------------------------------------------------------------- courant
__global__ void k_courant(fx::Grid g, TileGeo t, const unsigned char* act,
                          double cfl, double* h0, float* ldry_prev,
                          double* blk_min, double* blk_max)
{
    const unsigned int k = blockIdx.x;
    if (!act[k]) {
        if (tid2() == 0) { blk_min[k] = 9.e10; blk_max[k] = 0.0; }
        return;
    }
    __shared__ double smin[TILE_THREADS];
    __shared__ double smax[TILE_THREADS];
    double dt = 9.e10, hm = 0.0;
    unsigned int irow, icol;
    if (tile_cell(t, k, irow, icol))
        dt = fx::courant_cell(g, cfl, h0, ldry_prev, irow, icol, hm);
    const unsigned int tid = tid2();
    smin[tid] = dt;
    smax[tid] = hm;
    __syncthreads();
    for (unsigned int s = TILE_THREADS / 2; s > 0; s >>= 1) {
        if (tid < s) {
            smin[tid] = fmin(smin[tid], smin[tid + s]);
            smax[tid] = fmax(smax[tid], smax[tid + s]);
        }
        __syncthreads();
    }
    if (tid == 0) { blk_min[k] = smin[0]; blk_max[k] = smax[0]; }
}

__global__ void k_reduce(const double* bmin, const double* bmax, size_t n, double* out)
{
    __shared__ double smin[RED_THREADS];
    __shared__ double smax[RED_THREADS];
    double a = 9.e10, b = 0.0;
    for (size_t i = threadIdx.x; i < n; i += blockDim.x) {
        a = fmin(a, bmin[i]);
        b = fmax(b, bmax[i]);
    }
    smin[threadIdx.x] = a;
    smax[threadIdx.x] = b;
    __syncthreads();
    for (unsigned int s = blockDim.x / 2; s > 0; s >>= 1) {
        if (threadIdx.x < s) {
            smin[threadIdx.x] = fmin(smin[threadIdx.x], smin[threadIdx.x + s]);
            smax[threadIdx.x] = fmax(smax[threadIdx.x], smax[threadIdx.x + s]);
        }
        __syncthreads();
    }
    if (threadIdx.x == 0) { out[0] = smin[0]; out[1] = smax[0]; }
}

// ------------------------------------------------------------- hydro sweeps
__global__ void k_phase1(fx::Grid g, TileGeo t, const unsigned char* act)
{
    const unsigned int k = blockIdx.x;
    if (!act[k]) return;
    unsigned int irow, icol;
    if (tile_cell(t, k, irow, icol)) fx::phase1_cell(g, irow, icol);
}

__global__ void __launch_bounds__(TILE_THREADS)
k_flux(fx::Grid g, TileGeo t, const unsigned char* act)
{
    const unsigned int k = blockIdx.x;
    if (!act[k]) return;
    unsigned int irow, icol;
    if (tile_cell(t, k, irow, icol)) fx::flux_cell(g, irow, icol);
}

__global__ void k_update(fx::Grid g, TileGeo t, const unsigned char* act, unsigned char* wnew)
{
    const unsigned int k = blockIdx.x;
    if (!act[k]) {
        if (tid2() == 0) wnew[k] = 0;
        return;
    }
    unsigned int irow, icol;
    int wet = 0;
    if (tile_cell(t, k, irow, icol)) {
        fx::update_cell(g, irow, icol);
        wet = g.h[fx::at(g, irow, icol)] >= g.hdry;
    }
    const int any = __syncthreads_or(wet);
    if (tid2() == 0) wnew[k] = any ? 1 : 0;
}

// ------------------------------------------------------------------ forcing
__global__ void k_meteo(fx::Grid g, double* h0, double meteoi, double nodata)
{
    const unsigned int irow = blockIdx.x * blockDim.x + threadIdx.x + 1;
    const unsigned int icol = blockIdx.y * blockDim.y + threadIdx.y + 1;
    if (irow > g.NROWS || icol > g.NCOLS) return;
    fx::meteo_cell(g, h0, irow, icol, meteoi, nodata);
}

__global__ void k_inflow(fx::Grid g, double* h0, unsigned int irow, unsigned int icol, double inflowi)
{
    fx::inflow_cell(g, h0, irow, icol, inflowi);
}

// Water-level boundary, parallel: compute from the old state, then store
__global__ void k_wl_compute(fx::Grid g, unsigned int n, const unsigned int* ir,
                             const unsigned int* ic, const unsigned int* jr,
                             const unsigned int* jc, double level, int zero_vel, double* tmp)
{
    const unsigned int k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= n) return;
    double hn, qxn, qyn;
    tmp[k] = fx::wl_compute(g, ir[k], ic[k], jr[k], jc[k], level, zero_vel != 0, hn, qxn, qyn);
    tmp[n + k] = hn;
    tmp[2 * n + k] = qxn;
    tmp[3 * n + k] = qyn;
}

__global__ void k_wl_store(fx::Grid g, double* h0, unsigned int n, const unsigned int* ir,
                           const unsigned int* ic, const double* tmp)
{
    const unsigned int k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= n) return;
    fx::wl_store(g, h0, ir[k], ic[k], tmp[n + k], tmp[2 * n + k], tmp[3 * n + k]);
}

// Sequential version (used when a boundary cell's interior neighbour is an
// earlier boundary cell: the CPU loop then reads its updated value)
__global__ void k_wl_sequential(fx::Grid g, double* h0, unsigned int n, const unsigned int* ir,
                                const unsigned int* ic, const unsigned int* jr,
                                const unsigned int* jc, double level, int zero_vel, double* tmp)
{
    for (unsigned int k = 0; k < n; k++) {
        double hn, qxn, qyn;
        tmp[k] = fx::wl_compute(g, ir[k], ic[k], jr[k], jc[k], level, zero_vel != 0, hn, qxn, qyn);
        fx::wl_store(g, h0, ir[k], ic[k], hn, qxn, qyn);
    }
}

// Volume bookkeeping in the CPU order (bit-identical sums)
__global__ void k_wl_sum(unsigned int n, const double* dv, double* vol)
{
    double vin = 0.0, vout = 0.0;
    for (unsigned int k = 0; k < n; k++) {
        const double d = dv[k];
        if (d > 0.0) vin += d; else vout -= d;
    }
    vol[0] += vin;
    vol[1] += vout;
    vol[2] += vin - vout;
}

__global__ void k_soil(fx::Grid g, double dt, double* rate, const double* Ks,
                       const double* f0, const double* kd, double* twet_soil)
{
    const unsigned int irow = blockIdx.x * blockDim.x + threadIdx.x + 1;
    const unsigned int icol = blockIdx.y * blockDim.y + threadIdx.y + 1;
    if (irow > g.NROWS || icol > g.NCOLS) return;
    fx::soil_cell(g, irow, icol, dt, rate, Ks, f0, kd, twet_soil);
}

// --------------------------------------------------------------------- halo
struct HaloFields {
    double* d[8];
    float* f[8];
    int nd, nf;
};

__global__ void k_halo_pack(HaloFields hf, size_t MROWS, unsigned int ncols,
                            double* send, size_t cap, int both)
{
    const size_t r = blockIdx.x * (size_t)blockDim.x + threadIdx.x;
    const int fi = blockIdx.y;
    if (r >= MROWS) return;
    const size_t cw = MROWS;                     // first interior column
    const size_t ce = (size_t)ncols * MROWS;     // last interior column
    const size_t o = (size_t)fi * MROWS + r;
    if (fi < hf.nd) {
        const double* p = hf.d[fi];
        if (both) send[o] = p[cw + r];
        send[cap + o] = p[ce + r];
    } else {
        const float* p = hf.f[fi - hf.nd];
        if (both) send[o] = p[cw + r];
        send[cap + o] = p[ce + r];
    }
}

__global__ void k_halo_unpack(HaloFields hf, size_t MROWS, unsigned int ncols,
                              const double* recv, size_t cap, int west, int east)
{
    const size_t r = blockIdx.x * (size_t)blockDim.x + threadIdx.x;
    const int fi = blockIdx.y;
    if (r >= MROWS) return;
    const size_t gw = 0;                              // west ghost column
    const size_t ge = (size_t)(ncols + 1) * MROWS;    // east ghost column
    const size_t o = (size_t)fi * MROWS + r;
    if (fi < hf.nd) {
        double* p = hf.d[fi];
        if (west) p[gw + r] = recv[o];
        if (east) p[ge + r] = recv[cap + o];
    } else {
        float* p = hf.f[fi - hf.nd];
        if (west) p[gw + r] = static_cast<float>(recv[o]);
        if (east) p[ge + r] = static_cast<float>(recv[cap + o]);
    }
}

// ------------------------------------------------------------ steady state
__global__ void k_max_dh(fx::Grid g, TileGeo t, const double* h0, double* blk_max)
{
    __shared__ double smax[TILE_THREADS];
    const unsigned int k = blockIdx.x;
    unsigned int irow, icol;
    double m = 0.0;
    if (tile_cell(t, k, irow, icol)) {
        const size_t p = fx::at(g, irow, icol);
        m = fabs(g.h[p] - h0[p]);
    }
    const unsigned int tid = tid2();
    smax[tid] = m;
    __syncthreads();
    for (unsigned int s = TILE_THREADS / 2; s > 0; s >>= 1) {
        if (tid < s) smax[tid] = fmax(smax[tid], smax[tid + s]);
        __syncthreads();
    }
    if (tid == 0) blk_max[k] = smax[0];
}

dim3 tile_block(const CudaGridData& c) { return dim3(c.TR, c.TC); }
dim3 cell_grid2d(const CudaGridData& c, dim3 b) {
    return dim3((c.NROWS + b.x - 1) / b.x, (c.NCOLS + b.y - 1) / b.y);
}

} // namespace

// =========================================================================
// Launchers
// =========================================================================
void gpu_k_tiles_begin(CudaGridData& c, bool all, bool west_nbr, bool east_nbr)
{
    g_last = &c;
    const unsigned int threads = 256;
    const unsigned int blocks = static_cast<unsigned int>((c.ntiles + threads - 1) / threads);
    k_tiles_begin<<<blocks, threads>>>(c.d_act, c.d_w1, c.d_w2, c.d_touched,
                                       c.ntr, c.ntc, all ? 1 : 0,
                                       west_nbr ? 1 : 0, east_nbr ? 1 : 0, c.d_edge_recv,
                                       c.d_active_count);
    CUDA_LAUNCH_CHECK();
    c.tile_steps++;
}

void gpu_k_edge_flags(CudaGridData& c)
{
    const unsigned int b = 256, nb = (c.ntr + b - 1) / b;
    k_edge_flags<<<nb, b>>>(c.d_w1, c.d_w2, c.d_touched, c.ntr, c.ntc, c.d_edge_send);
    CUDA_LAUNCH_CHECK();
}

void gpu_k_courant(CudaGridData& c, double& dt_min, double& h_max)
{
    const fx::Grid g = view(c);
    k_courant<<<static_cast<unsigned int>(c.ntiles), tile_block(c)>>>(
        g, geo(c), c.d_act, c.cfl, c.d_h0, c.d_ldry_prev, c.d_blk_min, c.d_blk_max);
    CUDA_LAUNCH_CHECK();
    k_reduce<<<1, RED_THREADS>>>(c.d_blk_min, c.d_blk_max, c.ntiles, c.d_red);
    CUDA_LAUNCH_CHECK();
    double r[2];
    CUDA_CHECK(cudaMemcpy(r, c.d_red, sizeof(r), cudaMemcpyDeviceToHost));
    dt_min = r[0];
    h_max = r[1];
}

void gpu_k_meteo(CudaGridData& c, double meteoi)
{
    const dim3 b(32, 8);
    k_meteo<<<cell_grid2d(c, b), b>>>(view(c), c.d_h0, meteoi, c.NODATA);
    CUDA_LAUNCH_CHECK();
}

void gpu_k_inflow(CudaGridData& c, unsigned int irow, unsigned int icol, double inflowi)
{
    k_inflow<<<1, 1>>>(view(c), c.d_h0, irow, icol, inflowi);
    CUDA_LAUNCH_CHECK();
}

void gpu_k_water_level(CudaGridData& c, double level, bool zero_vel, bool sequential)
{
    if (c.nwl == 0) return;
    const fx::Grid g = view(c);
    if (sequential) {
        k_wl_sequential<<<1, 1>>>(g, c.d_h0, c.nwl, c.d_wl_ir, c.d_wl_ic, c.d_wl_irin,
                                  c.d_wl_icin, level, zero_vel ? 1 : 0, c.d_wl_dv);
        CUDA_LAUNCH_CHECK();
    } else {
        const unsigned int b = 128, nb = (c.nwl + b - 1) / b;
        k_wl_compute<<<nb, b>>>(g, c.nwl, c.d_wl_ir, c.d_wl_ic, c.d_wl_irin, c.d_wl_icin,
                                level, zero_vel ? 1 : 0, c.d_wl_dv);
        CUDA_LAUNCH_CHECK();
        k_wl_store<<<nb, b>>>(g, c.d_h0, c.nwl, c.d_wl_ir, c.d_wl_ic, c.d_wl_dv);
        CUDA_LAUNCH_CHECK();
    }
    k_wl_sum<<<1, 1>>>(c.nwl, c.d_wl_dv, c.d_wl_vol);
    CUDA_LAUNCH_CHECK();
}

void gpu_k_soil(CudaGridData& c)
{
    if (!c.soil) return;
    const dim3 b(32, 8);
    k_soil<<<cell_grid2d(c, b), b>>>(view(c), c.dtfl, c.d_soil_rate, c.d_soil_Ks,
                                     c.d_soil_f0, c.d_soil_k, c.d_soil_twet);
    CUDA_LAUNCH_CHECK();
}

void gpu_k_phase1(CudaGridData& c)
{
    k_phase1<<<static_cast<unsigned int>(c.ntiles), tile_block(c)>>>(view(c), geo(c), c.d_act);
    CUDA_LAUNCH_CHECK();
}

void gpu_k_flux(CudaGridData& c)
{
    k_flux<<<static_cast<unsigned int>(c.ntiles), tile_block(c)>>>(view(c), geo(c), c.d_act);
    CUDA_LAUNCH_CHECK();
}

void gpu_k_update(CudaGridData& c)
{
    k_update<<<static_cast<unsigned int>(c.ntiles), tile_block(c)>>>(view(c), geo(c), c.d_act, c.d_wnew);
    CUDA_LAUNCH_CHECK();
    // wet-tile history: w2 <- w1, w1 <- wnew (pointer rotation)
    unsigned char* old_w2 = c.d_w2;
    c.d_w2 = c.d_w1;
    c.d_w1 = c.d_wnew;
    c.d_wnew = old_w2;
}

void gpu_k_halo_pack(CudaGridData& c, double* const* dfields, int nd,
                     float* const* ffields, int nf, bool both)
{
    HaloFields hf{};
    for (int i = 0; i < nd; i++) hf.d[i] = dfields[i];
    for (int i = 0; i < nf; i++) hf.f[i] = ffields[i];
    hf.nd = nd; hf.nf = nf;
    const unsigned int b = 256;
    const dim3 grid(static_cast<unsigned int>((c.MROWS + b - 1) / b), nd + nf);
    k_halo_pack<<<grid, b>>>(hf, c.MROWS, c.NCOLS, c.d_halo_send, c.halo_cap, both ? 1 : 0);
    CUDA_LAUNCH_CHECK();
}

void gpu_k_halo_unpack(CudaGridData& c, double* const* dfields, int nd,
                       float* const* ffields, int nf, bool west, bool east)
{
    HaloFields hf{};
    for (int i = 0; i < nd; i++) hf.d[i] = dfields[i];
    for (int i = 0; i < nf; i++) hf.f[i] = ffields[i];
    hf.nd = nd; hf.nf = nf;
    const unsigned int b = 256;
    const dim3 grid(static_cast<unsigned int>((c.MROWS + b - 1) / b), nd + nf);
    k_halo_unpack<<<grid, b>>>(hf, c.MROWS, c.NCOLS, c.d_halo_recv, c.halo_cap,
                               west ? 1 : 0, east ? 1 : 0);
    CUDA_LAUNCH_CHECK();
}

double gpu_k_max_dh(CudaGridData& c)
{
    k_max_dh<<<static_cast<unsigned int>(c.ntiles), tile_block(c)>>>(view(c), geo(c), c.d_h0, c.d_blk_max);
    CUDA_LAUNCH_CHECK();
    // reuse the min/max reduction (min part unused)
    k_reduce<<<1, RED_THREADS>>>(c.d_blk_max, c.d_blk_max, c.ntiles, c.d_red);
    CUDA_LAUNCH_CHECK();
    double r[2];
    CUDA_CHECK(cudaMemcpy(r, c.d_red, sizeof(r), cudaMemcpyDeviceToHost));
    return r[1];
}

namespace {
double g_frac_sum = 0.0;          // banked sum of per-step active fractions
unsigned long long g_frac_steps = 0;
}

void cuda_tiles_stats_flush(const CudaGridData& c)
{
    if (c.tile_steps == 0 || c.ntiles == 0) return;
    unsigned long long n = 0;
    CUDA_CHECK(cudaMemcpy(&n, c.d_active_count, sizeof(n), cudaMemcpyDeviceToHost));
    g_frac_sum += static_cast<double>(n) / static_cast<double>(c.ntiles);
    g_frac_steps += c.tile_steps;
}

double cuda_tiles_mean_active_fraction()
{
    double sum = g_frac_sum;
    unsigned long long steps = g_frac_steps;
    if (g_last && g_last->tile_steps && g_last->ntiles) {
        unsigned long long n = 0;
        CUDA_CHECK(cudaMemcpy(&n, g_last->d_active_count, sizeof(n), cudaMemcpyDeviceToHost));
        sum += static_cast<double>(n) / static_cast<double>(g_last->ntiles);
        steps += g_last->tile_steps;
    }
    return steps ? sum / static_cast<double>(steps) : 1.0;
}

#endif // USE_CUDA
