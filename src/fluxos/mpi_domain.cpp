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

// Regular-mesh domain decomposition: see mpi_domain.h

#include "mpi_domain.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <numeric>

MPIDomain mpi_domain;

void MPIDomain::init()
{
#ifdef USE_MPI
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
#else
    rank = 0;
    size = 1;
#endif
}

void MPIDomain::single(size_t ncols_global_)
{
    size = 1;
    ncols_global = ncols_global_;
    ncols_of.assign(1, static_cast<unsigned int>(ncols_global_));
    offset_of.assign(1, 0);
    west = east = -1;
}

void MPIDomain::weighted_partition(size_t ncols, int nranks, const std::vector<double>& w,
                                   size_t max_cols, std::vector<unsigned int>& n_out,
                                   std::vector<unsigned int>& off_out)
{
    n_out.assign(nranks, 0);
    off_out.assign(nranks, 0);
    std::vector<double> cum(ncols + 1, 0.0);           // cum[c] = weight of columns [0, c)
    for (size_t c = 0; c < ncols; c++) cum[c + 1] = cum[c] + w[c];
    const double total = cum[ncols];
    size_t c = 0;
    for (int r = 0; r < nranks; r++) {
        off_out[r] = static_cast<unsigned int>(c);
        const size_t R = static_cast<size_t>(nranks - r - 1);   // ranks after this one
        size_t end;
        if (R == 0) {
            end = ncols;
        } else {
            const size_t lo = std::max(c + 2, ncols > max_cols * R ? ncols - max_cols * R : 0);
            const size_t hi = std::min(c + max_cols, ncols - 2 * R);
            const double target = total * (r + 1) / nranks;
            end = static_cast<size_t>(std::lower_bound(cum.begin(), cum.end(), target) - cum.begin());
            if (end > 0 && end <= ncols && std::fabs(cum[end - 1] - target) < std::fabs(cum[end] - target))
                end--;
            end = std::min(std::max(end, lo), hi);
        }
        n_out[r] = static_cast<unsigned int>(end - c);
        c = end;
    }
}

bool MPIDomain::partition(size_t ncols_global_, const std::vector<double>& weights)
{
    ncols_global = ncols_global_;
    if (weights.size() == ncols_global && size > 1) {
        weighted_partition(ncols_global, size, weights, ncols_global, ncols_of, offset_of);
    } else {
        ncols_of.assign(size, 0);
        offset_of.assign(size, 0);
        const size_t base = ncols_global / size;
        const size_t extra = ncols_global % size;
        size_t c = 0;
        for (int r = 0; r < size; r++) {
            const size_t n = base + (static_cast<size_t>(r) < extra ? 1 : 0);
            offset_of[r] = static_cast<unsigned int>(c);
            ncols_of[r] = static_cast<unsigned int>(n);
            c += n;
        }
    }

    west = (rank > 0) ? rank - 1 : -1;
    east = (rank < size - 1) ? rank + 1 : -1;

    for (int r = 0; r < size; r++)
        if (ncols_of[r] < 2) return false;
    return true;
}

void MPIDomain::exchange_buffers(const double* send_w, const double* send_e,
                                 double* recv_w, double* recv_e,
                                 size_t count, Mode mode)
{
#ifdef USE_MPI
    if (size == 1) return;
    const int n = static_cast<int>(count);
    const int to_e = (east >= 0) ? east : MPI_PROC_NULL;
    const int to_w = (west >= 0) ? west : MPI_PROC_NULL;
    // Eastward shift: my last interior column -> east neighbour's ghost 0.
    MPI_Sendrecv(send_e, n, MPI_DOUBLE, to_e, 101,
                 recv_w, n, MPI_DOUBLE, to_w, 101,
                 MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    if (mode == BOTH) {
        // Westward shift: my first interior column -> west neighbour's ghost.
        MPI_Sendrecv(send_w, n, MPI_DOUBLE, to_w, 102,
                     recv_e, n, MPI_DOUBLE, to_e, 102,
                     MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    }
#else
    (void)send_w; (void)send_e; (void)recv_w; (void)recv_e; (void)count; (void)mode;
#endif
}

void MPIDomain::exchange(const std::vector<double*>& dfields,
                         const std::vector<float*>& ffields,
                         size_t MROWS, unsigned int ncols, Mode mode)
{
    if (size == 1) return;
    const size_t nf = dfields.size() + ffields.size();
    const size_t count = nf * MROWS;
    if (sbw_.size() < count) {
        sbw_.resize(count); sbe_.resize(count);
        rbw_.resize(count); rbe_.resize(count);
    }
    const size_t c_first = 1 * MROWS;              // first interior column
    const size_t c_last = (size_t)ncols * MROWS;    // last interior column
    const size_t c_gw = 0;                          // west ghost
    const size_t c_ge = (size_t)(ncols + 1) * MROWS; // east ghost

    // Pack (floats are carried exactly as doubles)
    size_t k = 0;
    for (double* f : dfields) {
        if (mode == BOTH) std::memcpy(&sbw_[k * MROWS], f + c_first, MROWS * sizeof(double));
        std::memcpy(&sbe_[k * MROWS], f + c_last, MROWS * sizeof(double));
        k++;
    }
    for (float* f : ffields) {
        for (size_t r = 0; r < MROWS; r++) {
            if (mode == BOTH) sbw_[k * MROWS + r] = f[c_first + r];
            sbe_[k * MROWS + r] = f[c_last + r];
        }
        k++;
    }

    exchange_buffers(sbw_.data(), sbe_.data(), rbw_.data(), rbe_.data(), count, mode);

    // Unpack into the ghost columns that have a neighbour
    k = 0;
    for (double* f : dfields) {
        if (west >= 0) std::memcpy(f + c_gw, &rbw_[k * MROWS], MROWS * sizeof(double));
        if (mode == BOTH && east >= 0) std::memcpy(f + c_ge, &rbe_[k * MROWS], MROWS * sizeof(double));
        k++;
    }
    for (float* f : ffields) {
        for (size_t r = 0; r < MROWS; r++) {
            if (west >= 0) f[c_gw + r] = static_cast<float>(rbw_[k * MROWS + r]);
            if (mode == BOTH && east >= 0) f[c_ge + r] = static_cast<float>(rbe_[k * MROWS + r]);
        }
        k++;
    }
}

void MPIDomain::exchange_bytes(const unsigned char* send_w, const unsigned char* send_e,
                               unsigned char* recv_w, unsigned char* recv_e, size_t n)
{
#ifdef USE_MPI
    if (size == 1) return;
    const int c = static_cast<int>(n);
    const int to_e = (east >= 0) ? east : MPI_PROC_NULL;
    const int to_w = (west >= 0) ? west : MPI_PROC_NULL;
    MPI_Sendrecv(send_e, c, MPI_UNSIGNED_CHAR, to_e, 103,
                 recv_w, c, MPI_UNSIGNED_CHAR, to_w, 103, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    MPI_Sendrecv(send_w, c, MPI_UNSIGNED_CHAR, to_w, 104,
                 recv_e, c, MPI_UNSIGNED_CHAR, to_e, 104, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
#else
    (void)send_w; (void)send_e; (void)recv_w; (void)recv_e; (void)n;
#endif
}

double MPIDomain::global_min(double v) const
{
#ifdef USE_MPI
    if (size > 1) {
        double g;
        MPI_Allreduce(&v, &g, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
        return g;
    }
#endif
    return v;
}

double MPIDomain::global_max(double v) const
{
#ifdef USE_MPI
    if (size > 1) {
        double g;
        MPI_Allreduce(&v, &g, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        return g;
    }
#endif
    return v;
}

double MPIDomain::global_sum(double v) const
{
#ifdef USE_MPI
    if (size > 1) {
        double g;
        MPI_Allreduce(&v, &g, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        return g;
    }
#endif
    return v;
}

bool MPIDomain::any(bool v) const
{
#ifdef USE_MPI
    if (size > 1) {
        int l = v ? 1 : 0, g = 0;
        MPI_Allreduce(&l, &g, 1, MPI_INT, MPI_LOR, MPI_COMM_WORLD);
        return g != 0;
    }
#endif
    return v;
}

void MPIDomain::barrier() const
{
#ifdef USE_MPI
    if (size > 1) MPI_Barrier(MPI_COMM_WORLD);
#endif
}

void MPIDomain::abort(int code) const
{
#ifdef USE_MPI
    if (size > 1) MPI_Abort(MPI_COMM_WORLD, code);
#endif
    std::exit(code);
}
