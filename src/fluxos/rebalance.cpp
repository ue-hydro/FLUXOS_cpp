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

// Dynamic load balancing of the column strips: see rebalance.h

#include "rebalance.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <string>

#include "domain_setup.h"
#include "mpi_domain.h"

RebalanceConfig RebalanceConfig::from_env(bool gpu)
{
    RebalanceConfig c;
    if (gpu) c.every = 0;
    if (const char* e = std::getenv("FLUXOS_REBALANCE_STEPS")) c.every = std::strtoull(e, nullptr, 10);
    if (const char* e = std::getenv("FLUXOS_REBALANCE_GAIN")) c.gain = std::atof(e);
    if (const char* e = std::getenv("FLUXOS_REBALANCE_MAX_COLS_FACTOR")) c.max_cols_factor = std::atof(e);
    return c;
}

std::vector<double> column_weights_from_tiles(const unsigned char* act, unsigned int ntr,
                                              unsigned int ntc, unsigned int TC,
                                              unsigned int ncols)
{
    std::vector<double> w(ncols, 0.0);
    for (unsigned int tc = 0; tc < ntc; tc++) {
        double n = 0.0;
        for (unsigned int tr = 0; tr < ntr; tr++) n += act[tr + static_cast<size_t>(tc) * ntr];
        const unsigned int c0 = tc * TC, c1 = std::min(ncols, (tc + 1) * TC);
        for (unsigned int c = c0; c < c1; c++) w[c] = n / TC;
    }
    return w;
}

#ifdef USE_MPI

namespace {

template <typename T> MPI_Datatype mpi_t();
template <> MPI_Datatype mpi_t<double>() { return MPI_DOUBLE; }
template <> MPI_Datatype mpi_t<float>() { return MPI_FLOAT; }

// Move one column-major field from the old strips to the new strips.
// Global interior column g (1-based) sits at local index g - offset.
template <typename T>
void migrate(arma::Mat<T>& M, int tag,
             const std::vector<unsigned int>& n_old, const std::vector<unsigned int>& o_old,
             const std::vector<unsigned int>& n_new, const std::vector<unsigned int>& o_new)
{
    const MPIDomain& d = mpi_domain;
    const int me = d.rank, P = d.size;
    const size_t R = M.n_rows;
    arma::Mat<T> N(R, n_new[me] + 2, arma::fill::zeros);
    // global edge ghost columns stay with the first / last rank
    if (me == 0) std::copy(M.colptr(0), M.colptr(0) + R, N.colptr(0));
    if (me == P - 1)
        std::copy(M.colptr(n_old[me] + 1), M.colptr(n_old[me] + 1) + R, N.colptr(n_new[me] + 1));

    const size_t max_cols_msg = std::max<size_t>(1, (size_t(1) << 28) / std::max<size_t>(R, 1));
    std::vector<MPI_Request> req;
    auto blocks = [&](size_t lo, size_t hi, auto fn) {        // [lo, hi] global cols
        for (size_t g = lo; g <= hi; g += max_cols_msg)
            fn(g, std::min(hi, g + max_cols_msg - 1));
    };
    // receive the new range from its old owners
    const size_t nlo = o_new[me] + 1, nhi = o_new[me] + n_new[me];
    for (int s = 0; s < P; s++) {
        const size_t lo = std::max(nlo, (size_t)o_old[s] + 1);
        const size_t hi = std::min(nhi, (size_t)o_old[s] + n_old[s]);
        if (lo > hi) continue;
        blocks(lo, hi, [&](size_t a, size_t b) {
            T* dst = N.colptr(a - o_new[me]);
            const size_t cnt = (b - a + 1) * R;
            if (s == me) {
                const T* src = M.colptr(a - o_old[me]);
                std::copy(src, src + cnt, dst);
            } else {
                req.emplace_back();
                MPI_Irecv(dst, static_cast<int>(cnt), mpi_t<T>(), s, tag, MPI_COMM_WORLD, &req.back());
            }
        });
    }
    // send my old range to its new owners
    const size_t olo = o_old[me] + 1, ohi = o_old[me] + n_old[me];
    for (int s = 0; s < P; s++) {
        if (s == me) continue;
        const size_t lo = std::max(olo, (size_t)o_new[s] + 1);
        const size_t hi = std::min(ohi, (size_t)o_new[s] + n_new[s]);
        if (lo > hi) continue;
        blocks(lo, hi, [&](size_t a, size_t b) {
            req.emplace_back();
            MPI_Isend(M.colptr(a - o_old[me]), static_cast<int>((b - a + 1) * R), mpi_t<T>(),
                      s, tag, MPI_COMM_WORLD, &req.back());
        });
    }
    if (!req.empty()) MPI_Waitall(static_cast<int>(req.size()), req.data(), MPI_STATUSES_IGNORE);
    M = std::move(N);
}

} // namespace

bool rebalance_strips(GlobVar& ds, const std::vector<double>& local_weights,
                      const RebalanceConfig& cfg, std::ofstream& log,
                      const std::function<void()>& before_move)
{
    MPIDomain& d = mpi_domain;
    if (d.size < 2) return false;
    const size_t NC = d.ncols_global;

    // ---- global per-column work ------------------------------------------------
    std::vector<int> cnt(d.size), dsp(d.size);
    for (int r = 0; r < d.size; r++) { cnt[r] = d.ncols_of[r]; dsp[r] = d.offset_of[r]; }
    std::vector<double> W(NC, 0.0);
    MPI_Allgatherv(local_weights.data(), static_cast<int>(local_weights.size()), MPI_DOUBLE,
                   W.data(), cnt.data(), dsp.data(), MPI_DOUBLE, MPI_COMM_WORLD);
    // every column costs a little (ghost exchange, phase-1 of active tiles ...)
    double mean = 0.0;
    for (double v : W) mean += v;
    mean /= static_cast<double>(NC);
    if (mean <= 0.0) return false;
    for (double& v : W) v += 0.02 * mean;

    auto loads = [&](const std::vector<unsigned int>& n, const std::vector<unsigned int>& o) {
        double mx = 0.0;
        for (int r = 0; r < d.size; r++) {
            double l = 0.0;
            for (size_t c = o[r]; c < o[r] + n[r]; c++) l += W[c];
            mx = std::max(mx, l);
        }
        return mx;
    };
    const size_t max_cols = std::max<size_t>(2, static_cast<size_t>(
        std::ceil(cfg.max_cols_factor * static_cast<double>(NC) / d.size)));
    std::vector<unsigned int> n_new, o_new;
    MPIDomain::weighted_partition(NC, d.size, W, max_cols, n_new, o_new);
    const double cur = loads(d.ncols_of, d.offset_of), nxt = loads(n_new, o_new);
    if (!(nxt < (1.0 - cfg.gain) * cur)) return false;   // same decision on every rank

    before_move();

    const std::vector<unsigned int> n_old = d.ncols_of, o_old = d.offset_of;
    int tag = 300;
    std::unique_ptr<arma::Mat<double>> GlobVar::* dfields[] = {
        &GlobVar::z, &GlobVar::zb, &GlobVar::h, &GlobVar::ux, &GlobVar::uy,
        &GlobVar::qx, &GlobVar::qy, &GlobVar::us, &GlobVar::ks,
        &GlobVar::fe_1, &GlobVar::fe_2, &GlobVar::fe_3,
        &GlobVar::fn_1, &GlobVar::fn_2, &GlobVar::fn_3,
        &GlobVar::twetimetracer, &GlobVar::h0,
        &GlobVar::soil_infil_rate, &GlobVar::soil_Ks, &GlobVar::soil_f0,
        &GlobVar::soil_k, &GlobVar::soil_wetting_time, &GlobVar::soil_type};
    for (auto m : dfields)
        if (ds.*m) migrate(*(ds.*m), tag++, n_old, o_old, n_new, o_new);
    for (auto& c : *ds.conc_SW) migrate(c, tag++, n_old, o_old, n_new, o_new);
    std::unique_ptr<arma::Mat<float>> GlobVar::* ffields[] = {
        &GlobVar::ldry, &GlobVar::innerNeumannBCWeir, &GlobVar::ldry_prev, &GlobVar::wl_bc_mask};
    for (auto m : ffields)
        if (ds.*m) migrate(*(ds.*m), tag++, n_old, o_old, n_new, o_new);

    d.ncols_of = n_new;
    d.offset_of = o_new;
    apply_strip_layout(ds);

    // Ghost columns between strips: refresh every field once
    std::vector<double*> dp;
    std::vector<float*> fp;
    for (auto m : dfields) if (ds.*m) dp.push_back((ds.*m)->memptr());
    for (auto& c : *ds.conc_SW) dp.push_back(c.memptr());
    for (auto m : ffields) if (ds.*m) fp.push_back((ds.*m)->memptr());
    d.exchange(dp, fp, ds.MROWS, ds.NCOLS, MPIDomain::BOTH);

    if (d.is_root()) {
        char buf[200];
        std::snprintf(buf, sizeof(buf),
                      "Rebalance at t=%.1f s: busiest strip load %.0f -> %.0f (strips %u..%u columns)",
                      ds.tim, cur, nxt,
                      *std::min_element(n_new.begin(), n_new.end()),
                      *std::max_element(n_new.begin(), n_new.end()));
        std::cout << buf << std::endl;
        log << buf << "\n";
    }
    return true;
}

#else

bool rebalance_strips(GlobVar&, const std::vector<double>&, const RebalanceConfig&,
                      std::ofstream&, const std::function<void()>&)
{
    return false;
}

#endif
