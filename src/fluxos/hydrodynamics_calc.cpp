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

#include <armadillo>
#include <cmath>
#include <memory>

#include "GlobVar.h"
#include "hydrodynamics_calc.h"
#include "mpi_domain.h"
#include "solver_core.h"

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
// Courant condition (CPU). Local minimum time step and maximum depth; the
// caller reduces them across ranks.
// ---------------------------------------------------------------------------
void courant_calc(GlobVar& ds, double& dtfl_local, double& hpall_local)
{
    const fx::Grid g = make_grid(ds);
    const double cfl = ds.cfl;
    double* h0 = ds.h0->memptr();
    float* ldry_prev = ds.ldry_prev->memptr();
    const unsigned int NCOLS = g.NCOLS, NROWS = g.NROWS;
    double dtmin = dtfl_local, hmax = hpall_local;

    #pragma omp parallel for collapse(2) reduction(min:dtmin) reduction(max:hmax) schedule(static)
    for (unsigned int icol = 1; icol <= NCOLS; icol++) {
        for (unsigned int irow = 1; irow <= NROWS; irow++) {
            const double dt = fx::courant_cell(g, cfl, h0, ldry_prev, irow, icol, hmax);
            dtmin = std::fmin(dt, dtmin);
        }
    }
    dtfl_local = dtmin;
    hpall_local = hmax;
}

void hydrodynamics_calc(GlobVar& ds)
{
//-----------------------------------------------------------------------
// One time step of the shallow-water solver (Ritter / Roe, see
// solver_core.h). Three sweeps over the cells of this rank:
//   1. depth + wet/dry flag            -> halo: state (both sides)
//   2. face fluxes (wet / dry solver)  -> halo: north-face fluxes (from west)
//   3. divergence + update + friction
//-----------------------------------------------------------------------
    const fx::Grid g = make_grid(ds);
    const unsigned int NCOLS = g.NCOLS;
    const unsigned int NROWS = g.NROWS;

    #pragma omp parallel for schedule(static) collapse(2)
    for (unsigned int icol = 1; icol <= NCOLS; icol++)
        for (unsigned int irow = 1; irow <= NROWS; irow++)
            fx::phase1_cell(g, irow, icol);

    mpi_domain.exchange({g.z, g.h, g.qx, g.qy, g.us}, {g.ldry},
                        g.MROWS, NCOLS, MPIDomain::BOTH);

    #pragma omp parallel for schedule(static) collapse(2)
    for (unsigned int icol = 1; icol <= NCOLS; icol++)
        for (unsigned int irow = 1; irow <= NROWS; irow++)
            fx::flux_cell(g, irow, icol);

    mpi_domain.exchange({g.fn1, g.fn2, g.fn3}, {},
                        g.MROWS, NCOLS, MPIDomain::FROM_WEST);

    #pragma omp parallel for schedule(static) collapse(2)
    for (unsigned int icol = 1; icol <= NCOLS; icol++)
        for (unsigned int irow = 1; irow <= NROWS; irow++)
            fx::update_cell(g, irow, icol);
}
