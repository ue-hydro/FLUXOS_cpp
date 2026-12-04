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
// Regular-mesh domain decomposition (MPI, and one GPU per MPI rank).
//
// The grid is cut into strips of whole columns (icol). Armadillo and the GPU
// arrays are column-major, so a strip boundary is one contiguous column per
// field: the halo exchange is a straight copy, no packing of strided rows.
// Each rank holds MROWS x (ncols + 2) values: its interior columns plus one
// ghost column on each side, refreshed by exchange() during the time step.
//
// Without USE_MPI the same object describes one rank owning everything, so
// the serial build runs through the identical code path.
// ---------------------------------------------------------------------------

#ifndef MPI_DOMAIN_H_INCLUDED
#define MPI_DOMAIN_H_INCLUDED

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <armadillo>
#include <cstddef>
#include <vector>

class MPIDomain {
public:
    int rank = 0;              // rank in MPI_COMM_WORLD
    int size = 1;              // number of column strips (= ranks when decomposed)
    int west = -1;             // neighbour owning the columns to the west (-1 = none)
    int east = -1;             // neighbour owning the columns to the east (-1 = none)

    size_t ncols_global = 0;
    std::vector<unsigned int> ncols_of;    // interior columns per rank
    std::vector<unsigned int> offset_of;   // global icol = local icol + offset

    // Halo modes: BOTH refreshes both ghost columns; FROM_WEST only the west
    // ghost column (column 0) from the west neighbour's last interior column.
    enum Mode { BOTH = 0, FROM_WEST = 1 };

    // After MPI_Init: read rank / size.
    void init();

    // Split ncols_global columns into contiguous strips, as even as possible
    // (column weights optional: e.g. expected work per column).
    // Returns false if a rank would get fewer than 2 columns.
    bool partition(size_t ncols_global_, const std::vector<double>& weights = {});

    // Weighted strip boundaries for `nranks` ranks: every strip gets at least
    // 2 and at most max_cols columns (memory cap). Pure function.
    static void weighted_partition(size_t ncols, int nranks, const std::vector<double>& w,
                                   size_t max_cols, std::vector<unsigned int>& ncols_out,
                                   std::vector<unsigned int>& offset_out);

    // One strip holding all columns (serial build, or a triangular-mesh run
    // where the regular grid is not decomposed).
    void single(size_t ncols_global_);

    bool parallel() const { return size > 1; }
    bool is_root() const { return rank == 0; }
    unsigned int ncols() const { return ncols_of.empty() ? 0 : ncols_of[part()]; }
    unsigned int offset() const { return offset_of.empty() ? 0 : offset_of[part()]; }

    // Host halo exchange for column-major fields of MROWS x (ncols + 2).
    void exchange(const std::vector<double*>& dfields,
                  const std::vector<float*>& ffields,
                  size_t MROWS, unsigned int ncols, Mode mode);

    // Exchange of already packed boundary buffers (count doubles each side).
    // send_w = data for the west neighbour, send_e = for the east neighbour;
    // recv_w / recv_e are filled from the west / east neighbour. Sides
    // without a neighbour are left untouched.
    void exchange_buffers(const double* send_w, const double* send_e,
                          double* recv_w, double* recv_e,
                          size_t count, Mode mode);

    // Exchange of small byte arrays with both neighbours (n bytes each way).
    void exchange_bytes(const unsigned char* send_w, const unsigned char* send_e,
                        unsigned char* recv_w, unsigned char* recv_e, size_t n);

    double global_min(double v) const;
    double global_max(double v) const;
    double global_sum(double v) const;
    bool any(bool v) const;           // logical OR across ranks

    void barrier() const;
    [[noreturn]] void abort(int code) const;

private:
    int part() const { return size == 1 ? 0 : rank; }
    std::vector<double> sbw_, sbe_, rbw_, rbe_;   // host staging buffers
};

// Global decomposition object (regular mesh)
extern MPIDomain mpi_domain;

#endif // MPI_DOMAIN_H_INCLUDED
