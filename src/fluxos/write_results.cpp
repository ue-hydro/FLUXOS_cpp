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
// Copyright 2019: Diogo Costa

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

#include <iostream>
#include <armadillo>
#include <memory> 
#include <chrono>
#include <ctime> 
#include <cstdio>
#include <fstream>
#include <sstream>

#include "GlobVar.h"
#include "write_results.h"
#include "mpi_domain.h"

// ---------------------------------------------------------------------------
// Regular-mesh results: one CSV per print step with the wet cells.
//
// Each rank formats its own cells (same Armadillo number format as before).
// Strips are whole columns and the file lists cells column by column, so
// the ranks' blocks concatenated in rank order give exactly the file of a
// serial run; with MPI they are written in parallel with MPI-IO at
// precomputed offsets. irow / icol / X are global indices and coordinates.
// ---------------------------------------------------------------------------
bool write_results(
    GlobVar& ds, 
    int print_tag, 
    std::chrono::duration<double> elapsed_seconds)
{
    (void)elapsed_seconds;
    const unsigned int NCOLS = ds.NCOLS, NROWS = ds.NROWS;

    std::string tprint = ds.output_folder + "/" + std::to_string(print_tag); 
    std::string filext(".txt");
    tprint += filext;

    // Determine number of output columns (extra 1 if soil infiltration enabled)
    int ncols_out = 15;
    if (ds.soil_infiltration_enabled) ncols_out = 16;

    const arma::Mat<double>& zb = *ds.zb;
    const arma::Mat<double>& h = *ds.h;

    // Count first: allocate only the printed rows (the full NROWS x NCOLS
    // table cost 120 bytes per cell at every print).
    size_t nwet = 0;
    for (unsigned int icol = 1; icol <= NCOLS; icol++)
        for (unsigned int irow = 1; irow <= NROWS; irow++)
            if ((zb(irow,icol) != 0.0f) && (h.at(irow,icol) > ds.h_min_print)) nwet++;

    arma::mat filedata(nwet, ncols_out);
    size_t a = 0;
    for (unsigned int icol = 1; icol <= NCOLS; icol++)
    {
        const unsigned int gcol = icol + ds.col_offset;   // global column
        for (unsigned int irow = 1; irow <= NROWS; irow++)
        {
            if ((zb(irow,icol) != 0.0f) && (h.at(irow,icol) > ds.h_min_print))
            {
                filedata(a,0) = irow;
                filedata(a,1) = gcol;

                filedata(a,2) = gcol * (ds.dxy) + (ds.XLLCORNER);
                filedata(a,3) = irow * (ds.dxy) + (ds.YLLCORNER);

                filedata(a,4) = (*ds.z).at(irow,icol);
                filedata(a,5) = (*ds.z).at(irow,icol) - zb(irow,icol);
                filedata(a,6) = (*ds.ux).at(irow,icol);
                filedata(a,7) = (*ds.uy).at(irow,icol);
                filedata(a,8) = (*ds.qx).at(irow,icol)*ds.dxy;
                filedata(a,9) = (*ds.qy).at(irow,icol)*ds.dxy;
                filedata(a,10) = (*ds.us).at(irow,icol);
                // Only prints conc_SW[0]
                filedata(a,11) = (*ds.conc_SW)[0].at(irow,icol); // adesolver
                filedata(a,12) = (*ds.fe_1).at(irow,icol);
                filedata(a,13) = (*ds.fn_1).at(irow,icol);
                filedata(a,14) = (*ds.twetimetracer).at(irow,icol);

                if (ds.soil_infiltration_enabled) {
                    filedata(a,15) = (*ds.soil_infil_rate).at(irow,icol);
                }
                a = a + 1;
            }
        }
    }

    // Header line (Armadillo csv_name format)
    std::vector<std::string> header = {
        "irow [-]", "icol [-]", "Xcoord", "Ycoord", "z [m]", "h [m]",
        "ux [m/s]", "uy [m/s]", "qx * dxy [m3/sec]", "qy * dxy [m3/sec]",
        "us [m/s]", "conc_SW [mg/l]", "fe_1 [m2/s]", "fn_1 [m2/s]",
        "twetimetracer [sec]"};
    if (ds.soil_infiltration_enabled) header.push_back("soil_infil_rate [m/s]");
    std::string head;
    for (size_t i = 0; i < header.size(); i++) {
        head += header[i];
        if (i + 1 < header.size()) head += ',';
    }
    head += '\n';

    // A run with no wet cell at all keeps the legacy single row of zeros.
    const double total_rows = mpi_domain.global_sum(static_cast<double>(nwet));
    std::ostringstream body;
    if (nwet > 0) {
        filedata.save(body, arma::csv_ascii);
    } else if (total_rows == 0.0 && mpi_domain.is_root()) {
        arma::mat zero_row(1, ncols_out, arma::fill::zeros);
        zero_row.save(body, arma::csv_ascii);
    }
    std::string text = body.str();
    if (mpi_domain.is_root()) text.insert(0, head);

#ifdef USE_MPI
    if (mpi_domain.parallel()) {
        unsigned long long mine = text.size(), before = 0;
        MPI_Exscan(&mine, &before, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
        if (mpi_domain.is_root()) before = 0;
        MPI_File fh;
        int rc = MPI_File_open(MPI_COMM_WORLD, tprint.c_str(),
                               MPI_MODE_CREATE | MPI_MODE_WRONLY, MPI_INFO_NULL, &fh);
        int ok = (rc == MPI_SUCCESS) ? 1 : 0;
        if (ok) {
            MPI_File_set_size(fh, 0);   // truncate an older file of the same name
            const size_t CH = size_t(1) << 30;
            for (size_t k = 0; k < text.size(); k += CH) {
                const int n = static_cast<int>(std::min(CH, text.size() - k));
                if (MPI_File_write_at(fh, static_cast<MPI_Offset>(before + k),
                                      text.data() + k, n, MPI_CHAR,
                                      MPI_STATUS_IGNORE) != MPI_SUCCESS) ok = 0;
            }
            MPI_File_close(&fh);
        }
        int all_ok = 0;
        MPI_Allreduce(&ok, &all_ok, 1, MPI_INT, MPI_LAND, MPI_COMM_WORLD);
        return all_ok != 0;
    }
#endif

    std::ofstream f(tprint, std::ios::binary | std::ios::trunc);
    if (!f.is_open()) return false;
    f.write(text.data(), static_cast<std::streamsize>(text.size()));
    return f.good();
}
