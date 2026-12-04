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

// Start-up of a decomposed regular-mesh run: see domain_setup.h

#include "domain_setup.h"

#include <cstring>
#include <iostream>
#include <memory>
#include <vector>

#include "initiate.h"
#include "mpi_domain.h"
#include "read_functions.h"
#include "water_level_bc.h"

void setup_serial_domain(GlobVar& ds)
{
    ds.NCOLS_global = ds.NCOLS;
    ds.col_offset = 0;
    ds.icol_edge_w = 1;
    ds.icol_edge_e = static_cast<unsigned int>(ds.NCOLS);
    ds.owns_inflow = true;
}

void apply_strip_layout(GlobVar& ds)
{
    const MPIDomain& d = mpi_domain;
    const size_t off = d.offset();
    const unsigned int nloc = d.ncols();
    ds.NCOLS = nloc;
    ds.MCOLS = nloc + 2;
    ds.col_offset = static_cast<unsigned int>(off);
    ds.icol_edge_w = (d.west < 0) ? 1u : 0u;
    ds.icol_edge_e = (d.east < 0) ? nloc : 0u;

    // Inflow cell: owned by the rank whose strip holds it (rank 0 also takes
    // column 0 and the last rank column NCOLS + 1, as the serial code would).
    const unsigned long lo = (d.west < 0) ? 0 : off + 1;
    const unsigned long hi = (d.east < 0) ? off + nloc + 1 : off + nloc;
    ds.owns_inflow = ds.inflow_ncol_global >= lo && ds.inflow_ncol_global <= hi;
    ds.inflow_ncol = ds.owns_inflow ? ds.inflow_ncol_global - off : 0;

    // Stage-boundary cells of this strip
    ds.wl_bc_irow.clear(); ds.wl_bc_icol.clear();
    ds.wl_bc_irow_in.clear(); ds.wl_bc_icol_in.clear();
    for (size_t k = 0; k < ds.wl_g_icol.size(); k++) {
        const unsigned int ic = ds.wl_g_icol[k], icin = ds.wl_g_icol_in[k];
        if (ic < off + 1 || ic > off + nloc) continue;
        if (icin < off + 1 || icin > off + nloc) {
            if (d.is_root())
                std::cerr << "ERROR: water-level boundary cell and its interior neighbour "
                             "fall on different MPI ranks; use fewer ranks" << std::endl;
            d.abort(EXIT_FAILURE);
        }
        ds.wl_bc_irow.push_back(ds.wl_g_irow[k]);
        ds.wl_bc_icol.push_back(static_cast<unsigned int>(ic - off));
        ds.wl_bc_irow_in.push_back(ds.wl_g_irow_in[k]);
        ds.wl_bc_icol_in.push_back(static_cast<unsigned int>(icin - off));
    }
}

#ifdef USE_MPI

namespace {

template <typename T> MPI_Datatype mpi_type();
template <> MPI_Datatype mpi_type<double>() { return MPI_DOUBLE; }
template <> MPI_Datatype mpi_type<float>() { return MPI_FLOAT; }
template <> MPI_Datatype mpi_type<unsigned int>() { return MPI_UNSIGNED; }

constexpr size_t CHUNK = size_t(1) << 28;   // elements per message (< INT_MAX)

template <typename T>
void send_big(const T* p, size_t n, int dest)
{
    for (size_t k = 0; k < n; k += CHUNK) {
        const int c = static_cast<int>(std::min(CHUNK, n - k));
        MPI_Send(p + k, c, mpi_type<T>(), dest, 201, MPI_COMM_WORLD);
    }
}

template <typename T>
void recv_big(T* p, size_t n, int src)
{
    for (size_t k = 0; k < n; k += CHUNK) {
        const int c = static_cast<int>(std::min(CHUNK, n - k));
        MPI_Recv(p + k, c, mpi_type<T>(), src, 201, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    }
}

// Root holds the global matrix G (MROWS x NCOLS_global + 2); every rank
// receives the columns [offset, offset + ncols + 1] (interior + 2 ghosts).
template <typename T>
void scatter_field(const arma::Mat<T>* G, arma::Mat<T>& L)
{
    const MPIDomain& d = mpi_domain;
    const size_t MROWS = L.n_rows;
    if (d.is_root()) {
        for (int r = d.size - 1; r >= 0; r--) {
            const size_t off = d.offset_of[r];
            const size_t n = (size_t)(d.ncols_of[r] + 2) * MROWS;
            const T* src = G->memptr() + off * MROWS;
            if (r == 0) std::memcpy(L.memptr(), src, n * sizeof(T));
            else send_big(src, n, r);
        }
    } else {
        recv_big(L.memptr(), (size_t)L.n_rows * L.n_cols, 0);
    }
}

template <typename T>
void bcast_vec(std::vector<T>& v)
{
    unsigned long long n = v.size();
    MPI_Bcast(&n, 1, MPI_UNSIGNED_LONG_LONG, 0, MPI_COMM_WORLD);
    v.resize(n);
    if (n) MPI_Bcast(v.data(), static_cast<int>(n), mpi_type<T>(), 0, MPI_COMM_WORLD);
}

void bcast_str(std::string& s)
{
    std::vector<char> b(s.begin(), s.end());
    unsigned long long n = b.size();
    MPI_Bcast(&n, 1, MPI_UNSIGNED_LONG_LONG, 0, MPI_COMM_WORLD);
    b.resize(n);
    if (n) MPI_Bcast(b.data(), static_cast<int>(n), MPI_CHAR, 0, MPI_COMM_WORLD);
    s.assign(b.begin(), b.end());
}

} // namespace

unsigned int setup_decomposed_domain(
    GlobVar& ds,
    const std::string& modset_flname,
    double ks_input,
    const SoilConfig& soil_config,
    int nchem,
    std::ofstream& logFLUXOSfile)
{
    MPIDomain& d = mpi_domain;
    const size_t off = d.offset();
    const unsigned int nloc = d.ncols();

    // ---- rank 0: the full model, built exactly like a serial run -----------
    std::unique_ptr<GlobVar> G;
    int errflag = 0;
    unsigned int timstart = 0;
    if (d.is_root()) {
        G.reset(new GlobVar(ds.MROWS, d.ncols_global + 2));
        G->master_MODSET = ds.master_MODSET;
        std::ofstream nolog;   // settings were logged by the rank's own read_modset
        double ks_dummy = 0.0;
        errflag |= read_modset(*G, modset_flname, &ks_dummy, nolog) ? 1 : 0;
        G->NROWS = G->MROWS - 2;
        G->NCOLS = G->MCOLS - 2;
        G->soil_infiltration_enabled = ds.soil_infiltration_enabled;
        if (!errflag) errflag |= read_geo(*G, ks_input, logFLUXOSfile) ? 1 : 0;
        G->arbase = G->dxy * G->dxy;
        if (!errflag) errflag |= read_water_level_bc(*G, logFLUXOSfile) ? 1 : 0;
        if (!errflag && soil_config.enabled)
            errflag |= read_soil_map_regular(*G, soil_config, logFLUXOSfile) ? 1 : 0;
        if (!errflag) {
            timstart = initiation(*G, nchem, logFLUXOSfile);
            G->hdry = (*G->ks).at(1, 1);
            G->tim = static_cast<double>(timstart);
            apply_water_level_bc(*G, nchem);
        }
    }
    MPI_Bcast(&errflag, 1, MPI_INT, 0, MPI_COMM_WORLD);
    if (errflag) d.abort(EXIT_FAILURE);

    // ---- scalars -------------------------------------------------------------
    double sc[12] = {0};
    if (d.is_root()) {
        sc[0] = G->XLLCORNER; sc[1] = G->YLLCORNER; sc[2] = G->dxy;
        sc[3] = G->NODATA_VALUE; sc[4] = G->arbase; sc[5] = G->hdry;
        sc[6] = static_cast<double>(G->inflow_nrow);
        sc[7] = static_cast<double>(G->inflow_ncol);
        sc[8] = static_cast<double>(timstart);
        sc[9] = G->wl_bc_enabled ? 1.0 : 0.0;
        sc[10] = G->wl_bc_zero_velocity ? 1.0 : 0.0;
        sc[11] = G->wl_bc_level_now;
    }
    MPI_Bcast(sc, 12, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    ds.XLLCORNER = sc[0]; ds.YLLCORNER = sc[1]; ds.dxy = sc[2];
    ds.NODATA_VALUE = sc[3]; ds.arbase = sc[4]; ds.hdry = sc[5];
    ds.inflow_nrow = static_cast<unsigned long>(sc[6]);
    const unsigned long inflow_ncol_global = static_cast<unsigned long>(sc[7]);
    timstart = static_cast<unsigned int>(sc[8]);
    ds.wl_bc_enabled = sc[9] != 0.0;
    ds.wl_bc_zero_velocity = sc[10] != 0.0;
    ds.wl_bc_level_now = sc[11];
    if (d.is_root()) ds.output_folder = G->output_folder;   // restart appends '/'
    bcast_str(ds.output_folder);

    ds.NCOLS_global = d.ncols_global;
    ds.inflow_ncol_global = inflow_ncol_global;

    // ---- water-level (stage) boundary: series + this rank's cells -------------
    if (ds.wl_bc_enabled) {
        std::vector<double> t, lev;
        std::vector<unsigned int> ir, ic, irin, icin;
        if (d.is_root()) {
            t = G->wl_bc_t; lev = G->wl_bc_level;
            ir = G->wl_bc_irow; ic = G->wl_bc_icol;
            irin = G->wl_bc_irow_in; icin = G->wl_bc_icol_in;
            ds.wl_bc_file = G->wl_bc_file;
            // the initial fill volumes are counted once, on rank 0
            ds.wl_bc_vol_in = G->wl_bc_vol_in;
            ds.wl_bc_vol_out = G->wl_bc_vol_out;
            ds.wl_bc_vol_cum = G->wl_bc_vol_cum;
        }
        bcast_vec(t); bcast_vec(lev);
        bcast_vec(ir); bcast_vec(ic); bcast_vec(irin); bcast_vec(icin);
        bcast_str(ds.wl_bc_file);
        ds.wl_bc_t = t;
        ds.wl_bc_level = lev;
        ds.wl_g_irow = ir; ds.wl_g_icol = ic;
        ds.wl_g_irow_in = irin; ds.wl_g_icol_in = icin;
        ds.wl_bc_mask.reset(new arma::fmat(ds.MROWS, ds.MCOLS, arma::fill::zeros));
    }
    apply_strip_layout(ds);

    // ---- fields ----------------------------------------------------------------
    if (ds.soil_infiltration_enabled) ds.allocate_soil();
    ds.conc_SW->clear();
    for (int ichem = 0; ichem < nchem; ichem++)
        ds.conc_SW->push_back(arma::mat(ds.MROWS, ds.MCOLS, arma::fill::zeros));

    auto gd = [&](std::unique_ptr<arma::Mat<double>> GlobVar::*m) -> const arma::Mat<double>* {
        return d.is_root() ? (G.get()->*m).get() : nullptr;
    };
    auto gf = [&](std::unique_ptr<arma::Mat<float>> GlobVar::*m) -> const arma::Mat<float>* {
        return d.is_root() ? (G.get()->*m).get() : nullptr;
    };
    std::unique_ptr<arma::Mat<double>> GlobVar::* dfields[] = {
        &GlobVar::z, &GlobVar::zb, &GlobVar::h, &GlobVar::ux, &GlobVar::uy,
        &GlobVar::qx, &GlobVar::qy, &GlobVar::us, &GlobVar::ks,
        &GlobVar::fe_1, &GlobVar::fe_2, &GlobVar::fe_3,
        &GlobVar::fn_1, &GlobVar::fn_2, &GlobVar::fn_3,
        &GlobVar::twetimetracer, &GlobVar::h0};
    for (auto m : dfields) scatter_field(gd(m), *(ds.*m));
    std::unique_ptr<arma::Mat<float>> GlobVar::* ffields[] = {
        &GlobVar::ldry, &GlobVar::innerNeumannBCWeir, &GlobVar::ldry_prev};
    for (auto m : ffields) scatter_field(gf(m), *(ds.*m));
    if (ds.wl_bc_enabled) scatter_field(gf(&GlobVar::wl_bc_mask), *ds.wl_bc_mask);
    if (ds.soil_infiltration_enabled) {
        std::unique_ptr<arma::Mat<double>> GlobVar::* sfields[] = {
            &GlobVar::soil_infil_rate, &GlobVar::soil_Ks, &GlobVar::soil_f0,
            &GlobVar::soil_k, &GlobVar::soil_wetting_time, &GlobVar::soil_type};
        for (auto m : sfields) scatter_field(gd(m), *(ds.*m));
    }
    for (int ichem = 0; ichem < nchem; ichem++)
        scatter_field(d.is_root() ? &(*G->conc_SW)[ichem] : nullptr, (*ds.conc_SW)[ichem]);

    if (d.is_root()) {
        std::string msg = "MPI domain decomposition: " + std::to_string(d.size) +
                          " ranks, column strips of " + std::to_string(d.ncols_of.front()) +
                          ".." + std::to_string(d.ncols_of.back()) + " columns (x " +
                          std::to_string(ds.NROWS) + " rows)";
        std::cout << msg << std::endl;
        logFLUXOSfile << msg << "\n";
    }
    return timstart;
}

#else  // !USE_MPI

unsigned int setup_decomposed_domain(GlobVar&, const std::string&, double,
                                     const SoilConfig&, int, std::ofstream&)
{
    std::cerr << "setup_decomposed_domain needs an MPI build" << std::endl;
    std::exit(EXIT_FAILURE);
}

#endif
