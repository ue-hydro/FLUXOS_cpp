// Copyright 1992: Cornel Beffa and Roland Faeh
// Copyright 2013: Kashif Shaad and Diogo Costa
// Copyright 2019, 2026: Diogo Costa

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

#include <algorithm>
#include <armadillo>
#include <cmath>
#include <cstdlib>
#include <memory>
#include <string>
#include <vector>

#include "GlobVar.h"
#include "hydrodynamics_calc.h"
#include "mpi_domain.h"
#include "solver_core.h"
#include "rebalance.h"

// Raw-pointer view of the regular-mesh state for the shared solver core.
fx::Grid make_grid(GlobVar& ds)
{
    fx::Grid g;
    g.MROWS = ds.MROWS;
    g.NROWS = static_cast<unsigned int>(ds.NROWS);
    g.NCOLS = static_cast<unsigned int>(ds.NCOLS);
    g.icol_edge_w = ds.icol_edge_w;
    g.icol_edge_e = ds.icol_edge_e;
    g.hdry = ds.hdry;
    g.gacc = ds.gacc;            // float -> double, as in the former solver
    g.nuem = ds.nuem;
    g.cvdef = ds.cvdef;
    g.dtfl = ds.dtfl;
    g.dxy = ds.dxy;
    g.arbase = ds.arbase;
    g.manning_n = ds.manning_n;
    g.zb = ds.zb->memptr();
    g.ks = ds.ks->memptr();
    g.neumann = ds.innerNeumannBCWeir->memptr();
    g.wl_mask = (ds.wl_bc_enabled && ds.wl_bc_mask) ? ds.wl_bc_mask->memptr() : nullptr;
    g.z = ds.z->memptr();
    g.h = ds.h->memptr();
    g.qx = ds.qx->memptr();
    g.qy = ds.qy->memptr();
    g.us = ds.us->memptr();
    g.twet = ds.twetimetracer->memptr();
    g.ldry = ds.ldry->memptr();
    g.fe1 = ds.fe_1->memptr(); g.fe2 = ds.fe_2->memptr(); g.fe3 = ds.fe_3->memptr();
    g.fn1 = ds.fn_1->memptr(); g.fn2 = ds.fn_2->memptr(); g.fn3 = ds.fn_3->memptr();
    return g;
}

// ---------------------------------------------------------------------------
// Dry-tile skipping (exact).
//
// The grid is cut into tiles of TR rows x TC columns. A tile is processed in
// a step only if it, or one of its 8 neighbour tiles, held water (h >= hdry)
// at the end of either of the two previous steps, or is touched by forcing
// (inflow cell, stage-boundary cells; rain or soil infiltration touch every
// tile). Across a strip edge the neighbour rank's edge tiles count as
// neighbours (their wet flags are exchanged every step). Every other cell is dry, has dry neighbours and already holds the
// all-dry values (zero fluxes, zero discharge, unchanged surface), so
// computing it again would rewrite the same numbers: skipping it leaves the
// results bit-for-bit identical while the cost follows the wet area instead
// of the whole grid. FLUXOS_DRY_SKIP=0 turns the skipping off.
// ---------------------------------------------------------------------------
namespace {

struct TileSet {
    bool ready = false;
    bool enabled = true;
    bool all = false;                 // forcing touches every cell
    unsigned int TR = 32, TC = 8;
    unsigned int ntr = 0, ntc = 0;
    unsigned int NROWS = 0, NCOLS = 0;
    std::vector<unsigned char> w1, w2, wnew, touched, act;
    std::vector<unsigned int> list;
    unsigned long long steps = 0;     // steps since the last (re)build
    unsigned long long stat_steps = 0;
    double active_sum = 0.0;          // sum of active fractions (statistics)
};
TileSet T;

inline unsigned int tile_of(unsigned int irow, unsigned int icol) {
    const unsigned int tr = (irow >= 1) ? std::min((irow - 1) / T.TR, T.ntr - 1) : 0;
    const unsigned int tc = (icol >= 1) ? std::min((icol - 1) / T.TC, T.ntc - 1) : 0;
    return tr + tc * T.ntr;
}

// Apply op(irow, icol) to every cell of tile k (column-major order)
template <class Op>
inline void for_tile(unsigned int k, Op op) {
    const unsigned int tr = k % T.ntr, tc = k / T.ntr;
    const unsigned int r0 = 1 + tr * T.TR, r1 = std::min(T.NROWS, (tr + 1) * T.TR);
    const unsigned int c0 = 1 + tc * T.TC, c1 = std::min(T.NCOLS, (tc + 1) * T.TC);
    for (unsigned int icol = c0; icol <= c1; icol++)
        for (unsigned int irow = r0; irow <= r1; irow++)
            op(irow, icol);
}

} // namespace

void tiles_prepare(GlobVar& ds)
{
    const unsigned long long keep_steps = T.stat_steps;
    const double keep_sum = T.active_sum;
    T = TileSet();
    T.NROWS = static_cast<unsigned int>(ds.NROWS);
    T.NCOLS = static_cast<unsigned int>(ds.NCOLS);
    T.ntr = (T.NROWS + T.TR - 1) / T.TR;
    T.ntc = (T.NCOLS + T.TC - 1) / T.TC;
    const size_t nt = static_cast<size_t>(T.ntr) * T.ntc;
    if (const char* e = std::getenv("FLUXOS_DRY_SKIP"))
        T.enabled = std::string(e) != "0";
    T.all = !ds.meteo_file.empty() || ds.soil_infiltration_enabled;
    T.w1.assign(nt, 0); T.w2.assign(nt, 0); T.wnew.assign(nt, 0);
    T.touched.assign(nt, 0); T.act.assign(nt, 1);
    if (!ds.inflow_file.empty() && ds.owns_inflow)
        T.touched[tile_of(static_cast<unsigned int>(ds.inflow_nrow),
                          static_cast<unsigned int>(ds.inflow_ncol))] = 1;
    if (ds.wl_bc_enabled)
        for (size_t k = 0; k < ds.wl_bc_irow.size(); k++)
            T.touched[tile_of(ds.wl_bc_irow[k], ds.wl_bc_icol[k])] = 1;
    const arma::Mat<double>& h = *ds.h;
    for (unsigned int icol = 1; icol <= T.NCOLS; icol++)
        for (unsigned int irow = 1; irow <= T.NROWS; irow++)
            if (h(irow, icol) >= ds.hdry) T.w1[tile_of(irow, icol)] = 1;
    T.w2 = T.w1;
    T.list.resize(nt);
    for (size_t k = 0; k < nt; k++) T.list[k] = static_cast<unsigned int>(k);
    T.ready = true;
    // statistics continue across a rebalance; all tiles active for 2 steps
    T.stat_steps = keep_steps;
    T.active_sum = keep_sum;
}

void tiles_begin_step(GlobVar& ds)
{
    if (!T.ready) tiles_prepare(ds);
    const size_t nt = static_cast<size_t>(T.ntr) * T.ntc;
    std::fill(T.wnew.begin(), T.wnew.end(), 0);
    if (!T.enabled || T.all || T.steps < 2) {
        std::fill(T.act.begin(), T.act.end(), 1);
    } else {
        std::fill(T.act.begin(), T.act.end(), 0);
        // Water in the neighbour ranks' edge tiles (west / east of the strip)
        std::vector<unsigned char> sw(T.ntr), se(T.ntr), rw(T.ntr, 0), re(T.ntr, 0);
        for (unsigned int r = 0; r < T.ntr; r++) {
            const size_t kw = r, ke = r + static_cast<size_t>(T.ntc - 1) * T.ntr;
            sw[r] = T.w1[kw] | T.w2[kw] | T.touched[kw];
            se[r] = T.w1[ke] | T.w2[ke] | T.touched[ke];
        }
        mpi_domain.exchange_bytes(sw.data(), se.data(), rw.data(), re.data(), T.ntr);
        for (unsigned int r = 0; r < T.ntr; r++) {
            const unsigned int ra = r ? r - 1 : 0, rb = std::min(r + 1, T.ntr - 1);
            for (unsigned int q = ra; q <= rb; q++) {
                if (rw[r]) T.act[q] = 1;
                if (re[r]) T.act[q + static_cast<size_t>(T.ntc - 1) * T.ntr] = 1;
            }
        }
        for (unsigned int tc = 0; tc < T.ntc; tc++) {
            for (unsigned int tr = 0; tr < T.ntr; tr++) {
                const size_t k = tr + static_cast<size_t>(tc) * T.ntr;
                if (!(T.w1[k] | T.w2[k] | T.touched[k])) continue;
                const unsigned int ra = tr ? tr - 1 : 0, rb = std::min(tr + 1, T.ntr - 1);
                const unsigned int ca = tc ? tc - 1 : 0, cb = std::min(tc + 1, T.ntc - 1);
                for (unsigned int c = ca; c <= cb; c++)
                    for (unsigned int r = ra; r <= rb; r++)
                        T.act[r + static_cast<size_t>(c) * T.ntr] = 1;
            }
        }
    }
    T.list.clear();
    for (size_t k = 0; k < nt; k++)
        if (T.act[k]) T.list.push_back(static_cast<unsigned int>(k));
    T.active_sum += static_cast<double>(T.list.size()) / static_cast<double>(nt);
    T.steps++;
    T.stat_steps++;
}

std::vector<double> tiles_column_weights_cpu(unsigned int ncols)
{
    return column_weights_from_tiles(T.act.data(), T.ntr, T.ntc, T.TC, ncols);
}

double tiles_mean_active_fraction()
{
    return T.stat_steps ? T.active_sum / static_cast<double>(T.stat_steps) : 1.0;
}

// ---------------------------------------------------------------------------
// Courant condition (CPU). Local minimum time step and maximum depth; the
// caller reduces them across ranks.
// ---------------------------------------------------------------------------
void courant_calc(GlobVar& ds, double& dtfl_local, double& hpall_local)
{
    if (!T.ready) tiles_prepare(ds);
    const fx::Grid g = make_grid(ds);
    const double cfl = ds.cfl;
    double* h0 = ds.h0->memptr();
    float* ldry_prev = ds.ldry_prev->memptr();
    double dtmin = dtfl_local, hmax = hpall_local;
    const long nl = static_cast<long>(T.list.size());

    #pragma omp parallel for reduction(min:dtmin) reduction(max:hmax) schedule(dynamic, 4)
    for (long i = 0; i < nl; i++) {
        for_tile(T.list[i], [&](unsigned int irow, unsigned int icol) {
            const double dt = fx::courant_cell(g, cfl, h0, ldry_prev, irow, icol, hmax);
            dtmin = std::fmin(dt, dtmin);
        });
    }
    dtfl_local = dtmin;
    hpall_local = hmax;
}

void hydrodynamics_calc(GlobVar& ds)
{
//-----------------------------------------------------------------------
// One time step of the shallow-water solver (Ritter / Roe, see
// solver_core.h). Three sweeps over the active tiles of this rank:
//   1. depth + wet/dry flag            -> halo: state (both sides)
//   2. face fluxes (wet / dry solver)  -> halo: north-face fluxes (from west)
//   3. divergence + update + friction
//-----------------------------------------------------------------------
    if (!T.ready) tiles_prepare(ds);
    const fx::Grid g = make_grid(ds);
    const unsigned int NCOLS = g.NCOLS;
    const long nl = static_cast<long>(T.list.size());
    const double hdry = g.hdry;

    #pragma omp parallel for schedule(dynamic, 4)
    for (long i = 0; i < nl; i++)
        for_tile(T.list[i], [&](unsigned int irow, unsigned int icol) {
            fx::phase1_cell(g, irow, icol);
        });

    mpi_domain.exchange({g.z, g.h, g.qx, g.qy, g.us}, {g.ldry},
                        g.MROWS, NCOLS, MPIDomain::BOTH);

    #pragma omp parallel for schedule(dynamic, 4)
    for (long i = 0; i < nl; i++)
        for_tile(T.list[i], [&](unsigned int irow, unsigned int icol) {
            fx::flux_cell(g, irow, icol);
        });

    mpi_domain.exchange({g.fn1, g.fn2, g.fn3}, {},
                        g.MROWS, NCOLS, MPIDomain::FROM_WEST);

    #pragma omp parallel for schedule(dynamic, 4)
    for (long i = 0; i < nl; i++) {
        const unsigned int k = T.list[i];
        unsigned char wet = 0;
        for_tile(k, [&](unsigned int irow, unsigned int icol) {
            fx::update_cell(g, irow, icol);
            if (g.h[fx::at(g, irow, icol)] >= hdry) wet = 1;
        });
        T.wnew[k] = wet;
    }

    // wet-tile history for the next step's active set
    T.w2.swap(T.w1);
    T.w1.swap(T.wnew);
}
