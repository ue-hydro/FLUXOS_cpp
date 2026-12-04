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
// Host side of a regular-mesh GPU time step.
//
// Multi-GPU = several MPI ranks, one GPU each, every rank owning a strip of
// columns (mpi_domain.h). Per step the ranks swap one column of 6 state
// fields (after the depth update) and one column of 3 flux fields (after the
// flux sweep). The columns are packed on the GPU, copied through pinned host
// buffers and sent with MPI; with FLUXOS_CUDA_AWARE_MPI=1 the device buffers
// are given to MPI directly (needs a CUDA-aware MPI library).
// ---------------------------------------------------------------------------

#ifdef USE_CUDA

#include "gpu_step.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "ADEsolver_calc.h"
#include "common.h"
#include "cuda_kernels.h"
#include "mpi_domain.h"
#include "water_level_bc.h"
#include "rebalance.h"

namespace {

bool g_wl_sequential = false;
bool g_cuda_aware = false;

void halo(CudaMemoryManager& cm, std::vector<double*> d, std::vector<float*> f, bool both)
{
    MPIDomain& m = mpi_domain;
    if (m.size == 1) return;
    CudaGridData& g = cm.grid;
    const int nd = static_cast<int>(d.size()), nf = static_cast<int>(f.size());
    const size_t count = static_cast<size_t>(nd + nf) * g.MROWS;
    gpu_k_halo_pack(g, d.data(), nd, f.data(), nf, both);
    const MPIDomain::Mode mode = both ? MPIDomain::BOTH : MPIDomain::FROM_WEST;
    if (g_cuda_aware) {
        cuda_sync();
        m.exchange_buffers(g.d_halo_send, g.d_halo_send + g.halo_cap,
                           g.d_halo_recv, g.d_halo_recv + g.halo_cap, count, mode);
    } else {
        if (both) cuda_copy_d2h(g.h_halo_send, g.d_halo_send, count * sizeof(double));
        cuda_copy_d2h(g.h_halo_send + g.halo_cap, g.d_halo_send + g.halo_cap, count * sizeof(double));
        m.exchange_buffers(g.h_halo_send, g.h_halo_send + g.halo_cap,
                           g.h_halo_recv, g.h_halo_recv + g.halo_cap, count, mode);
        if (m.west >= 0)
            cuda_copy_h2d(g.d_halo_recv, g.h_halo_recv, count * sizeof(double));
        if (both && m.east >= 0)
            cuda_copy_h2d(g.d_halo_recv + g.halo_cap, g.h_halo_recv + g.halo_cap, count * sizeof(double));
    }
    gpu_k_halo_unpack(g, d.data(), nd, f.data(), nf, m.west >= 0, both && m.east >= 0);
}

// Forcing-series row at time tim (same search as add_meteo / add_inflow)
unsigned int forcing_row(const arma::Mat<float>& m, double tim)
{
    unsigned int row = 0;
    for (unsigned int a = 0; a <= m.col(0).n_elem; a++) {
        row = a;
        if (m.at(a, 0) > tim) break;
    }
    return row;
}

} // namespace

void gpu_select_device(bool verbose)
{
    int local_rank = 0;
#ifdef USE_MPI
    MPI_Comm node;
    MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &node);
    MPI_Comm_rank(node, &local_rank);
    MPI_Comm_free(&node);
#endif
    cuda_select_device(local_rank, verbose ? 1 : 0);
}

void gpu_init(GlobVar& ds, CudaMemoryManager& cm, std::ofstream& log)
{
    cm.allocate_and_upload(ds);
    CudaGridData& g = cm.grid;

    if (const char* e = std::getenv("FLUXOS_CUDA_AWARE_MPI")) g_cuda_aware = std::string(e) == "1";
    if (const char* e = std::getenv("FLUXOS_DRY_SKIP")) g.tiles_enabled = std::string(e) != "0";
    g.tiles_all = !ds.meteo_file.empty() || ds.soil_infiltration_enabled;

    // Tiles touched by forcing and initially wet tiles
    auto tile_of = [&](unsigned int irow, unsigned int icol) -> size_t {
        const unsigned int tr = (irow >= 1) ? std::min((irow - 1) / g.TR, g.ntr - 1) : 0;
        const unsigned int tc = (icol >= 1) ? std::min((icol - 1) / g.TC, g.ntc - 1) : 0;
        return tr + static_cast<size_t>(tc) * g.ntr;
    };
    std::vector<unsigned char> touched(g.ntiles, 0), wet(g.ntiles, 0);
    if (!ds.inflow_file.empty() && ds.owns_inflow)
        touched[tile_of(static_cast<unsigned int>(ds.inflow_nrow),
                        static_cast<unsigned int>(ds.inflow_ncol))] = 1;
    if (ds.wl_bc_enabled)
        for (size_t k = 0; k < ds.wl_bc_irow.size(); k++)
            touched[tile_of(ds.wl_bc_irow[k], ds.wl_bc_icol[k])] = 1;
    for (unsigned int icol = 1; icol <= ds.NCOLS; icol++)
        for (unsigned int irow = 1; irow <= ds.NROWS; irow++)
            if ((*ds.h)(irow, icol) >= ds.hdry) wet[tile_of(irow, icol)] = 1;
    cuda_copy_h2d(g.d_touched, touched.data(), g.ntiles);
    cuda_copy_h2d(g.d_w1, wet.data(), g.ntiles);
    cuda_copy_h2d(g.d_w2, wet.data(), g.ntiles);

    // Stage boundary: if a boundary cell's interior neighbour is an earlier
    // boundary cell, the CPU loop reads its new value -> run sequentially.
    g_wl_sequential = false;
    if (ds.wl_bc_enabled) {
        std::set<std::pair<unsigned int, unsigned int>> seen;
        for (size_t k = 0; k < ds.wl_bc_irow.size(); k++) {
            if (seen.count({ds.wl_bc_irow_in[k], ds.wl_bc_icol_in[k]})) g_wl_sequential = true;
            seen.insert({ds.wl_bc_irow[k], ds.wl_bc_icol[k]});
        }
    }

    if (mpi_domain.is_root()) {
        char buf[300];
        std::snprintf(buf, sizeof(buf),
                      "GPU: %.2f GB on rank 0 for %zu x %zu cells (%.0f bytes/cell), "
                      "%zu tiles, dry-tile skipping %s%s",
                      cm.bytes_allocated() / 1e9, ds.MROWS, ds.MCOLS,
                      double(cm.bytes_allocated()) / double(ds.MROWS * ds.MCOLS), g.ntiles,
                      g.tiles_enabled ? (g.tiles_all ? "on (rain/soil: all tiles)" : "on") : "off",
                      g_cuda_aware ? ", CUDA-aware MPI" : "");
        std::cout << buf << std::endl;
        log << buf << "\n";
    }
}

void gpu_courant(GlobVar& ds, CudaMemoryManager& cm, double& dt_min, double& h_max)
{
    cm.update_scalars(ds);
    CudaGridData& g = cm.grid;
    const bool all = !g.tiles_enabled || g.tiles_all || g.tile_steps < 2;
    if (!all && mpi_domain.size > 1) {
        // neighbour ranks' edge-tile wet flags (a few hundred bytes)
        std::vector<unsigned char> snd(2 * (size_t)g.ntr), rcv(2 * (size_t)g.ntr, 0);
        gpu_k_edge_flags(g);
        cuda_copy_d2h(snd.data(), g.d_edge_send, snd.size());
        mpi_domain.exchange_bytes(snd.data(), snd.data() + g.ntr,
                                  rcv.data(), rcv.data() + g.ntr, g.ntr);
        cuda_copy_h2d(g.d_edge_recv, rcv.data(), rcv.size());
    }
    gpu_k_tiles_begin(g, all, mpi_domain.west >= 0, mpi_domain.east >= 0);
    gpu_k_courant(g, dt_min, h_max);
}

bool gpu_forcing(GlobVar& ds, CudaMemoryManager& cm, int nchem, const SoilConfig& soil_config)
{
    cm.update_scalars(ds);
    CudaGridData& g = cm.grid;

    if (ds.ade_solver) {
        // Concentrations live on the host: run the forcing there.
        cm.download_forcing_fields(ds);
        bool err = add_meteo(ds, nchem);
        err = err || add_inflow(ds, nchem);
        if (!err && soil_config.enabled) apply_soil_infiltration(ds, soil_config);
        if (!err) apply_water_level_bc(ds, nchem);
        cm.upload_forcing_fields(ds);
        return err;
    }

    if (!ds.meteo_file.empty()) {
        const unsigned int row = forcing_row(*ds.meteo, ds.tim);
        const double meteoi = (*ds.meteo).at(row, 1) / (1000. * 3600. * 24.) * ds.dtfl;
        gpu_k_meteo(g, meteoi);
    }
    if (!ds.inflow_file.empty() && ds.owns_inflow) {
        const unsigned int row = forcing_row(*ds.inflow, ds.tim);
        const unsigned int irow = static_cast<unsigned int>(ds.inflow_nrow);
        const unsigned int icol = static_cast<unsigned int>(ds.inflow_ncol);
        if ((*ds.zb).at(irow, icol) == ds.NODATA_VALUE) {
            std::cout << "inflow ix,iy in NODATA_VALUE cell" << std::endl;
            return true;
        }
        const double inflowi = (*ds.inflow).at(row, 1) * ds.dtfl / (std::pow(ds.dxy, 2));
        gpu_k_inflow(g, irow, icol, inflowi);
    }
    if (soil_config.enabled) gpu_k_soil(g);
    if (ds.wl_bc_enabled) {
        const double level = water_level_at(ds, ds.tim);
        ds.wl_bc_level_now = level;
        gpu_k_water_level(g, level, ds.wl_bc_zero_velocity, g_wl_sequential);
    }
    return false;
}

void gpu_hydro(GlobVar& ds, CudaMemoryManager& cm)
{
    cm.update_scalars(ds);
    CudaGridData& g = cm.grid;
    gpu_k_phase1(g);
    halo(cm, {g.d_z, g.d_h, g.d_qx, g.d_qy, g.d_us}, {g.d_ldry}, true);
    gpu_k_flux(g);
    halo(cm, {g.d_fn1, g.d_fn2, g.d_fn3}, {}, false);
    gpu_k_update(g);
}

void gpu_ade(GlobVar& ds, CudaMemoryManager& cm, int it, int ichem)
{
    cm.download_ade_fields(ds);
    adesolver_calc(ds, it, ichem);
}

double gpu_max_dh(CudaMemoryManager& cm)
{
    return gpu_k_max_dh(cm.grid);
}

void gpu_download_output(GlobVar& ds, CudaMemoryManager& cm)
{
    cm.download_output(ds);
}

std::vector<double> gpu_column_weights(GlobVar& ds, CudaMemoryManager& cm)
{
    CudaGridData& g = cm.grid;
    std::vector<unsigned char> act(g.ntiles);
    cuda_copy_d2h(act.data(), g.d_act, g.ntiles);
    return column_weights_from_tiles(act.data(), g.ntr, g.ntc, g.TC,
                                     static_cast<unsigned int>(ds.NCOLS));
}

void gpu_download_all(GlobVar& ds, CudaMemoryManager& cm)
{
    cm.download_all(ds);
}

void gpu_reinit(GlobVar& ds, CudaMemoryManager& cm, std::ofstream& log)
{
    cuda_tiles_stats_flush(cm.grid);
    cm.deallocate();
    cm.grid = CudaGridData();
    std::ofstream quiet;
    gpu_init(ds, cm, quiet);
    (void)log;
}

#endif // USE_CUDA
