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


// Copyright 1992: Cornel Beffa and Roland Faeh
// Copyright 2013: Kashif Shaad and Diogo Costa
// Copyright 2019, Diogo Costa

// This program, FLUXOS, is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) aNCOLS later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.

// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <http://www.gnu.org/licenses/>.

#ifndef HYDRODYNAMICS_CALCH_INCLUDED
#define HYDRODYNAMICS_CALCH_INCLUDED

#include "GlobVar.h"

#include "solver_core.h"
#include <vector>

// Raw-pointer view of the regular-mesh state for the shared solver core
fx::Grid make_grid(GlobVar& ds);

// Dry-tile skipping: active set of the coming step (call before Courant)
void tiles_prepare(GlobVar& ds);
void tiles_begin_step(GlobVar& ds);
double tiles_mean_active_fraction();
// Work per interior column from this step's active tiles (load balancing)
std::vector<double> tiles_column_weights_cpu(unsigned int ncols);

// Courant condition on this rank (caller reduces across ranks)
void courant_calc(GlobVar& ds, double& dtfl_local, double& hpall_local);

// One time step of the hydrodynamic solver (CPU / OpenMP / MPI)
void hydrodynamics_calc(
    GlobVar& ds);

#endif // !SOLVER_DRYDOMAINH_INCLUDED
