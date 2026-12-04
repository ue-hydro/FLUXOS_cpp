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

// Start-up of a decomposed (MPI) regular-mesh run.
//
// Rank 0 builds the full model exactly as a serial run does (DEM, NODATA
// walls, stage boundary, soil map, restart file, initiation), then sends
// every rank its strip of columns plus the two ghost columns. The other
// ranks never read the DEM. Small inputs (modset, inflow and meteo series)
// are read by every rank.

#ifndef DOMAIN_SETUP_H_INCLUDED
#define DOMAIN_SETUP_H_INCLUDED

#include <fstream>
#include <string>

#include "GlobVar.h"
#include "soil_infiltration.h"

// ds: this rank's GlobVar, sized MROWS x (local ncols + 2), with the modset
// already read. Returns the start time (timstart); aborts on input errors.
unsigned int setup_decomposed_domain(
    GlobVar& ds,
    const std::string& modset_flname,
    double ks_input,
    const SoilConfig& soil_config,
    int nchem,
    std::ofstream& logFLUXOSfile);

// Serial runs: fill the decomposition fields for one rank owning everything.
void setup_serial_domain(GlobVar& ds);

// Derive this rank's strip quantities (offset, domain edges, inflow cell,
// local stage-boundary cells) from mpi_domain and the global lists.
void apply_strip_layout(GlobVar& ds);

#endif // DOMAIN_SETUP_H_INCLUDED
