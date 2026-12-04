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
#include <cmath>
#include <string>
#include <vector>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif

#include "GlobVar.h"
#include "write_results.h"
#include "mpi_domain.h"

// ---------------------------------------------------------------------------
// Regular-mesh results: one CSV per print step with the wet cells.
//
// Number format (independent of the Armadillo version): a value that is a
// whole number in (-2^31, 2^31) is printed as an integer, any other finite
// value as %.16e, non-finite values as inf / -inf / nan. This is what
// Armadillo >= 14 writes with csv_ascii (older versions printed integers as
// %.16e too).
//
// The cells are listed column by column. The columns are cut into blocks
// of similar wet-cell counts that OpenMP threads format in parallel; the
// blocks are written in order (MPI-IO at precomputed offsets when the grid
// is split over ranks), so the file is byte-identical for any number of
// threads and ranks. irow / icol / X are global indices and coordinates.
// ---------------------------------------------------------------------------
namespace {

inline char* put_num(char* p, double v)
{
    if (std::isfinite(v)) {
        if (v > -2147483648.0 && v < 2147483647.0 && static_cast<double>(static_cast<int>(v)) == v)
            return p + std::snprintf(p, 24, "%d", static_cast<int>(v));
        return p + std::snprintf(p, 32, "%.16e", v);
    }
    const char* t = std::isinf(v) ? (v <= 0.0 ? "-inf" : "inf") : "nan";
    while (*t) *p++ = *t++;
    return p;
}

} // namespace

bool write_results(
    GlobVar& ds, 
    int print_tag, 
    std::chrono::duration<double> elapsed_seconds)
{
    (void)elapsed_seconds;
    const unsigned int NCOLS = ds.NCOLS, NROWS = ds.NROWS;

    std::string tprint = ds.output_folder + "/" + std::to_string(print_tag) + ".txt";

    const bool soil = ds.soil_infiltration_enabled;
    const int ncols_out = soil ? 16 : 15;

    const arma::Mat<double>& zb = *ds.zb;
    const arma::Mat<double>& h = *ds.h;
    auto printed = [&](unsigned int irow, unsigned int icol) {
        return (zb(irow, icol) != 0.0f) && (h.at(irow, icol) > ds.h_min_print);
    };

    // wet cells per column
    std::vector<size_t> cnt(NCOLS + 2, 0);
#pragma omp parallel for schedule(static)
    for (long icol = 1; icol <= static_cast<long>(NCOLS); icol++) {
        size_t n = 0;
        for (unsigned int irow = 1; irow <= NROWS; irow++)
            if (printed(irow, static_cast<unsigned int>(icol))) n++;
        cnt[icol] = n;
    }
    size_t nwet = 0;
    for (unsigned int icol = 1; icol <= NCOLS; icol++) nwet += cnt[icol];

    // blocks of whole columns with about the same number of rows
    int nthreads = 1;
#ifdef _OPENMP
    nthreads = omp_get_max_threads();
#endif
    const size_t nparts_target = std::max<size_t>(1, std::min<size_t>(4 * nthreads, NCOLS));
    std::vector<unsigned int> cut{1};
    {
        const size_t per = std::max<size_t>(1, (nwet + nparts_target - 1) / nparts_target);
        size_t acc = 0;
        for (unsigned int icol = 1; icol <= NCOLS; icol++) {
            acc += cnt[icol];
            if (acc >= per && icol < NCOLS) { cut.push_back(icol + 1); acc = 0; }
        }
        cut.push_back(NCOLS + 1);
    }
    const size_t nparts = cut.size() - 1;

    std::vector<std::string> parts(nparts);
    const arma::Mat<double>& conc0 = (*ds.conc_SW)[0];
#pragma omp parallel for schedule(dynamic, 1)
    for (long ip = 0; ip < static_cast<long>(nparts); ip++) {
        size_t rows = 0;
        for (unsigned int icol = cut[ip]; icol < cut[ip + 1]; icol++) rows += cnt[icol];
        std::string& out = parts[ip];
        out.reserve(rows * (ncols_out * 18 + 8));
        char line[1024];
        double v[16];
        for (unsigned int icol = cut[ip]; icol < cut[ip + 1]; icol++) {
            if (!cnt[icol]) continue;
            const unsigned int gcol = icol + ds.col_offset;   // global column
            for (unsigned int irow = 1; irow <= NROWS; irow++) {
                if (!printed(irow, icol)) continue;
                v[0] = irow;
                v[1] = gcol;
                v[2] = gcol * (ds.dxy) + (ds.XLLCORNER);
                v[3] = irow * (ds.dxy) + (ds.YLLCORNER);
                v[4] = (*ds.z).at(irow, icol);
                v[5] = (*ds.z).at(irow, icol) - zb(irow, icol);
                v[6] = (*ds.ux).at(irow, icol);
                v[7] = (*ds.uy).at(irow, icol);
                v[8] = (*ds.qx).at(irow, icol) * ds.dxy;
                v[9] = (*ds.qy).at(irow, icol) * ds.dxy;
                v[10] = (*ds.us).at(irow, icol);
                v[11] = conc0.at(irow, icol);                 // only conc_SW[0] is printed
                v[12] = (*ds.fe_1).at(irow, icol);
                v[13] = (*ds.fn_1).at(irow, icol);
                v[14] = (*ds.twetimetracer).at(irow, icol);
                if (soil) v[15] = (*ds.soil_infil_rate).at(irow, icol);
                char* p = line;
                for (int k = 0; k < ncols_out; k++) {
                    p = put_num(p, v[k]);
                    *p++ = (k + 1 < ncols_out) ? ',' : '\n';
                }
                out.append(line, static_cast<size_t>(p - line));
            }
        }
    }

    // Header line (Armadillo csv_name format)
    std::vector<std::string> header = {
        "irow [-]", "icol [-]", "Xcoord", "Ycoord", "z [m]", "h [m]",
        "ux [m/s]", "uy [m/s]", "qx * dxy [m3/sec]", "qy * dxy [m3/sec]",
        "us [m/s]", "conc_SW [mg/l]", "fe_1 [m2/s]", "fn_1 [m2/s]",
        "twetimetracer [sec]"};
    if (soil) header.push_back("soil_infil_rate [m/s]");
    std::string head;
    for (size_t i = 0; i < header.size(); i++) {
        head += header[i];
        if (i + 1 < header.size()) head += ',';
    }
    head += '\n';

    // A run with no wet cell at all keeps the legacy single row of zeros.
    const double total_rows = mpi_domain.global_sum(static_cast<double>(nwet));
    if (mpi_domain.is_root()) {
        if (total_rows == 0.0) {
            for (int k = 0; k < ncols_out; k++) head += (k + 1 < ncols_out) ? "0," : "0\n";
        }
    } else {
        head.clear();
    }

#ifdef USE_MPI
    if (mpi_domain.parallel()) {
        unsigned long long mine = head.size(), before = 0;
        for (const auto& t : parts) mine += t.size();
        MPI_Exscan(&mine, &before, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
        if (mpi_domain.is_root()) before = 0;
        MPI_File fh;
        int rc = MPI_File_open(MPI_COMM_WORLD, tprint.c_str(),
                               MPI_MODE_CREATE | MPI_MODE_WRONLY, MPI_INFO_NULL, &fh);
        int ok = (rc == MPI_SUCCESS) ? 1 : 0;
        if (ok) {
            MPI_File_set_size(fh, 0);   // truncate an older file of the same name
            unsigned long long off = before;
            auto put = [&](const std::string& t) {
                const size_t CH = size_t(1) << 30;
                for (size_t k = 0; k < t.size(); k += CH) {
                    const int n = static_cast<int>(std::min(CH, t.size() - k));
                    if (MPI_File_write_at(fh, static_cast<MPI_Offset>(off + k), t.data() + k, n,
                                          MPI_CHAR, MPI_STATUS_IGNORE) != MPI_SUCCESS) ok = 0;
                }
                off += t.size();
            };
            put(head);
            for (const auto& t : parts) put(t);
            MPI_File_close(&fh);
        }
        int all_ok = 0;
        MPI_Allreduce(&ok, &all_ok, 1, MPI_INT, MPI_LAND, MPI_COMM_WORLD);
        return all_ok != 0;
    }
#endif

    std::ofstream f(tprint, std::ios::binary | std::ios::trunc);
    if (!f.is_open()) return false;
    f.write(head.data(), static_cast<std::streamsize>(head.size()));
    for (const auto& t : parts) f.write(t.data(), static_cast<std::streamsize>(t.size()));
    return f.good();
}
