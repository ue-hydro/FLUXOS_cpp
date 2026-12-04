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
// Regular-mesh solver core, shared by the CPU (OpenMP / MPI) and the GPU
// (CUDA) builds.
//
// Every per-cell operation of one time step lives here ONCE, as an inline
// function on raw column-major arrays. hydrodynamics_calc.cpp loops over it
// with OpenMP; cuda_kernels.cu wraps the same functions in CUDA kernels. The
// GPU therefore always runs exactly the physics of the CPU solver (Manning,
// water-level boundary, hydrostatic reconstruction, edge weirs ...), instead
// of a separately maintained copy that drifts behind.
//
// Domain decomposition: a rank (CPU process or GPU) owns a strip of columns.
// Its arrays hold MROWS x (NCOLS + 2) values: the interior columns 1..NCOLS
// plus one ghost column on each side. The global domain edges are identified
// by icol_edge_w / icol_edge_e (the local column of the global icol == 1 /
// icol == NCOLS_global, or 0 when that edge belongs to another rank), so the
// edge-weir and stage-boundary rules fire on the true domain edge only.
//
// The expressions are transcriptions of the former solver_wetdomain.cpp,
// solver_drydomain.cpp and hydrodynamics_calc.cpp, kept in the same order so
// that the CPU results are bit-for-bit unchanged.
// ---------------------------------------------------------------------------

#ifndef FLUXOS_SOLVER_CORE_H_INCLUDED
#define FLUXOS_SOLVER_CORE_H_INCLUDED

#include <cmath>
#include <cstddef>

#if defined(__CUDACC__)
#define FX_HD __host__ __device__ __forceinline__
#else
#define FX_HD inline
#endif

namespace fx {

struct Grid {
    // ---- layout ----------------------------------------------------------
    size_t MROWS;                 // leading dimension (NROWS + 2)
    unsigned int NROWS, NCOLS;    // interior size on this rank
    unsigned int icol_edge_w;     // local icol of the global west edge, 0 = not here
    unsigned int icol_edge_e;     // local icol of the global east edge, 0 = not here

    // ---- constants -------------------------------------------------------
    double hdry, gacc, nuem, cvdef, dtfl, dxy, arbase, manning_n;

    // ---- static fields ---------------------------------------------------
    const double* zb;
    const double* ks;
    const float*  neumann;        // innerNeumannBCWeir (1 = wall / NODATA)
    const float*  wl_mask;        // water-level BC cells, nullptr if disabled

    // ---- state -----------------------------------------------------------
    double* z;
    double* h;
    double* qx;
    double* qy;
    double* us;
    double* twet;                 // twetimetracer [h]
    float*  ldry;

    // ---- face fluxes (written by flux_cell) --------------------------------
    double* fe1; double* fe2; double* fe3;
    double* fn1; double* fn2; double* fn3;
};

FX_HD size_t at(const Grid& g, unsigned int r, unsigned int c) {
    return (size_t)r + (size_t)c * g.MROWS;
}

// Kurganov-Petrova (2007) velocity desingularisation (see solver notes):
// ~1/h for h >> h_reg, -> 2h/h_reg^2 for h << h_reg.
FX_HD double desing_inv(double h, double h_reg) {
    const double h2 = h * h;
    const double hr2 = h_reg * h_reg;
    return 2.0 * h / (h2 + fmax(h2, hr2));
}

// ===========================================================================
// Phase 1: depth and wet/dry flag from the water surface.
// ===========================================================================
FX_HD void phase1_cell(const Grid& g, unsigned int irow, unsigned int icol)
{
    const size_t p = at(g, irow, icol);
    const double hp = fmax(0.0, g.z[p] - g.zb[p]);
    g.h[p] = hp;
    if (hp <= g.hdry) {
        g.qx[p] = 0.0;
        g.qy[p] = 0.0;
        g.us[p] = 0.0;
        g.ldry[p] = 1.0f;
    } else {
        g.ldry[p] = 0.0f;
        g.twet[p] += g.dtfl / 3600.0;
    }
}

// ===========================================================================
// Phase 2a: fluxes of a dry cell (former solver_dry)
// ===========================================================================
FX_HD void solver_dry(const Grid& g, unsigned int irow, unsigned int icol)
{
    const unsigned int NROWSl = g.NROWS;
    const double gaccl = g.gacc;
    const double hdryl = g.hdry;
    const double dtl = g.dtfl;
    const double dxy = g.dxy;

    const unsigned int is = icol - 1;
    const unsigned int in = icol + 1;
    const unsigned int iw = irow - 1;
    const unsigned int ie = irow + 1;

    const size_t p = at(g, irow, icol);
    const float ldw = g.ldry[at(g, iw, icol)];
    const float ldp = g.ldry[p];
    const float lde = g.ldry[at(g, ie, icol)];
    const float lds = g.ldry[at(g, irow, is)];
    const float ldn = g.ldry[at(g, irow, in)];

    // All neighbours dry: nothing moves.
    if (ldw == 1 && ldp == 1 && lde == 1 && lds == 1 && ldn == 1) {
        g.qx[p] = 0.0;
        g.qy[p] = 0.0;
        g.fn1[p] = 0.0; g.fn2[p] = 0.0; g.fn3[p] = 0.0;
        g.fe1[p] = 0.0; g.fe2[p] = 0.0; g.fe3[p] = 0.0;
        return;
    }

    const double zbp = g.zb[p];
    const double zbe = g.zb[at(g, ie, icol)];
    const double zbn = g.zb[at(g, irow, in)];
    const double zp = g.z[p];
    const double ze = g.z[at(g, ie, icol)];
    const double zn = g.z[at(g, irow, in)];
    const double hp = fmax(0.0, zp - zbp);
    const double he = fmax(0.0, ze - zbe);
    const double hn = fmax(0.0, zn - zbn);

    // Hydrostatic reconstruction (Audusse et al. 2004)
    const double zbpe = fmax(zbe, zbp);
    const double zbpn = fmax(zbn, zbp);
    double hme;
    double qme;
    double hmn;
    double rmn;
    double dze = ze - zp;
    double dzn = zn - zp;

    double fe1 = 0.0, fe2 = 0.0, fe3 = 0.0;
    double fn1 = 0.0, fn2 = 0.0, fn3 = 0.0;
    double volrat = 0.0;

    if (lde == 0.0f) {
        hme = fmax(0.0, ze - zbpe);
        if (hme > hdryl) {
            if (ze <= zp) {
                double fe2p = 0.5 * gaccl * hme * hme;
                fe1 = 0.0;
                fe2 = fe2p;
                fe3 = 0.0;
            } else {
                // Mirror image of solver_wet's dry-neighbour branch.
                dze = fmin(fabs(dze), hme);
                qme = 0.296 * dze * sqrt(gaccl * dze);      // Ritter solution
                volrat = 0.5 * dxy * he / dtl;              // available volume rate per m of cell E
                qme = -fmin(qme, volrat);
                double ume = qme * desing_inv(hme, 8.0 * hdryl);
                fe1 = qme;
                fe2 = qme * ume + 0.5 * gaccl * hme * hme;
                fe3 = 0.0;
            }
        } else {
            fe1 = 0.0;
            fe2 = 0.0;
            fe3 = 0.0;
        }
    }

    if (ldn == 0.0f) {
        hmn = fmax(0.0, zn - zbpn);
        if (hmn > hdryl) {
            if (zn <= zp) {
                double fn3p = 0.5 * gaccl * hmn * hmn;
                fn1 = 0.0;
                fn2 = 0.0;
                fn3 = fn3p;
            } else {
                dzn = fmin(fabs(dzn), hmn);
                rmn = 0.296 * dzn * sqrt(gaccl * dzn);        // Ritter solution
                volrat = 0.5 * dxy * hn / dtl;                // available volume rate per m of cell N
                rmn = -fmin(rmn, volrat);
                double vmn = rmn * desing_inv(hmn, 8.0 * hdryl);
                fn1 = rmn;
                fn2 = 0.0;
                fn3 = rmn * vmn + 0.5 * gaccl * hmn * hmn;
            }
        } else {
            fn1 = 0.0;
            fn2 = 0.0;
            fn3 = 0.0;
        }
    }

    // Boundary conditions (weir discharge rate). Water-level (stage) BC
    // cells: the OUTER face carries nothing (state re-imposed every step).
    const bool wl_cell = g.wl_mask != nullptr && g.wl_mask[p] != 0.0f;
    if (wl_cell) {
        if (icol == g.icol_edge_e) { fn1 = 0.0; fn2 = 0.0; fn3 = 0.0; }
        if (irow == NROWSl) { fe1 = 0.0; fe2 = 0.0; fe3 = 0.0; }
    } else {
        if (icol == g.icol_edge_w || icol == g.icol_edge_e) {
            fn1 = fmin(volrat, sqrt(gaccl) * pow(fmax(hp, 0.0), 1.5));
        }
        if (irow == 1 || irow == NROWSl) {
            fe1 = fmin(volrat, sqrt(gaccl) * pow(fmax(hp, 0.0), 1.5));
        }
    }

    g.fn1[p] = fn1; g.fn2[p] = fn2; g.fn3[p] = fn3;
    g.fe1[p] = fe1; g.fe2[p] = fe2; g.fe3[p] = fe3;
}

// ===========================================================================
// Phase 2b: fluxes of a wet cell (former solver_wet)
// ===========================================================================
FX_HD void solver_wet(const Grid& g, unsigned int irow, unsigned int icol)
{
    const unsigned int NROWSl = g.NROWS;
    const double hdryl = g.hdry;
    const double gaccl = g.gacc;
    const double nueml = g.nuem;
    const double cvdefl = g.cvdef;
    const double dtl = g.dtfl;
    const double dx = g.dxy;
    const double dy = g.dxy;
    const double arbase = g.arbase;

    const unsigned int is = icol - 1;
    const unsigned int in = icol + 1;
    const unsigned int iw = irow - 1;
    const unsigned int ie = irow + 1;

    const size_t p   = at(g, irow, icol);
    const size_t pe  = at(g, ie, icol);
    const size_t pw  = at(g, iw, icol);
    const size_t pn  = at(g, irow, in);
    const size_t ps  = at(g, irow, is);

    const double kspl = g.ks[p];
    const float ldp = g.ldry[p];
    const float lde = g.ldry[pe];
    const float ldn = g.ldry[pn];

    const double zbw = g.zb[pw];
    const double zbp = g.zb[p];
    const double zbe = g.zb[pe];
    const double zbs = g.zb[ps];
    const double zbn = g.zb[pn];
    const double zw = g.z[pw];
    const double zp = g.z[p];
    const double ze = g.z[pe];
    const double zs = g.z[ps];
    double zn = g.z[pn];
    double qp = g.qx[p];
    double qe = g.qx[pe];
    double qn = g.qx[pn];
    const double rw = g.qy[pw];
    double rp = g.qy[p];
    double re = g.qy[pe];
    double rn = g.qy[pn];

    // Hydrostatic reconstruction (Audusse et al. 2004)
    const double zbpe = fmax(zbe, zbp);
    const double zbpn = fmax(zbn, zbp);

    double hp = fmax(0.0, zp - zbp);
    (void)kspl;
    const double hw = fmax(0.0, zw - zbw);
    double he = fmax(0.0, ze - zbe);
    const double hs = fmax(0.0, zs - zbs);
    double hn = fmax(0.0, zn - zbn);

    const double hp_e = fmax(0.0, zp - zbpe);
    const double he_e = fmax(0.0, ze - zbpe);
    const double hp_n = fmax(0.0, zp - zbpn);
    const double hn_n = fmax(0.0, zn - zbpn);

    double hme = 0.5 * (hp_e + he_e);
    double qme = 0.5 * (qp + qe);
    double rme = 0.5 * (rp + re);
    double hmn = 0.5 * (hp_n + hn_n);
    double qmn = 0.5 * (qp + qn);
    double rmn = 0.5 * (rp + rn);

    double dze = ze - zp;
    double dqe = qe - qp;
    double dre = re - rp;
    double dzn = zn - zp;
    double drn = rn - rp;
    double dqn = qn - qp;

    bool lroe_e = true, lroe_n = true;
    double volrat = 0.5 * dx * hp / dtl;

    if (lde == 1.0f) {
        hme = fmax(0.0, zp - zbpe);
        he = 0.0;
        qe = 0.0;
        re = 0.0;
        if (hme > hdryl) {
            if (ze >= zp) {
                qme = 0.0;
                rme = 0.0;
            } else {
                dze = fmin(fabs(dze), hme);
                qme = 0.296 * dze * sqrt(gaccl * dze);  // Ritter solution
                volrat = 0.5 * dx * hp / dtl;
                qme = fmin(qme, volrat);
                rme = 0.0;
            }
        } else {
            qme = 0.0;
            rme = 0.0;
            hme = 0.0;
        }
        lroe_e = false;
    }

    if (ldn == 1.0f) {
        hmn = fmax(0.0, zp - zbpn);
        hn = 0.0;
        qn = 0.0;
        rn = 0.0;
        if (hmn > hdryl) {
            if (zn >= zp) {
                qmn = 0.0;
                rmn = 0.0;
            } else {
                dzn = fmin(fabs(dzn), hmn);
                rmn = 0.296 * dzn * sqrt(gaccl * dzn);  // Ritter solution
                qmn = 0.0;
                volrat = 0.5 * dy * hp / dtl;
                rmn = fmin(rmn, volrat);
            }
        } else {
            qmn = 0.0;
            rmn = 0.0;
            hmn = 0.0;
        }
        lroe_n = false;
    }

    // Turbulent stress
    const double cme = sqrt(gaccl * hme);
    const double cmn = sqrt(gaccl * hmn);
    const double h_reg = 8.0 * hdryl;
    const double ume = qme * desing_inv(hme, h_reg);
    const double vme = rme * desing_inv(hme, h_reg);
    const double umn = qmn * desing_inv(hmn, h_reg);
    const double vmn = rmn * desing_inv(hmn, h_reg);

    const double cnp = cvdefl * g.us[p] * hp + nueml;
    const double cne = cvdefl * g.us[pe] * he + nueml;
    const double cnn = cvdefl * g.us[pn] * hn + nueml;
    const double hne = 0.5 * (cnp + cne) * sqrt(hp * he);
    double hnn = 0.5 * (cnp + cnn) * sqrt(hp * hn);

    const size_t pes = at(g, ie, is);
    const size_t pen = at(g, ie, in);
    const size_t pwn = at(g, iw, in);
    const double up = qp * desing_inv(hp, h_reg);
    const double un = qn * desing_inv(fmax(hn, g.ks[pn]), h_reg);
    const double us0  = g.qx[ps]  * desing_inv(fmax(hs, g.ks[ps]), h_reg);
    const double use0 = g.qx[pes] * desing_inv(fmax(g.h[pes], g.ks[pes]), h_reg);
    const double une  = g.qx[pen] * desing_inv(fmax(g.h[pen], g.ks[pen]), h_reg);
    const double vp = rp * desing_inv(hp, h_reg);
    const double ve = re * desing_inv(fmax(he, g.ks[pe]), h_reg);
    const double vw = rw * desing_inv(fmax(hw, g.ks[pw]), h_reg);
    const double vwn = g.qy[pwn] * desing_inv(fmax(g.h[pwn], g.ks[pwn]), h_reg);
    const double ven = g.qy[pen] * desing_inv(fmax(g.h[pen], g.ks[pen]), h_reg);

    const double txye = hne * ((ve - vp) / fabs(dx) + 0.25 * (un + une - us0 - use0) / dy);
    const double txyn = hnn * ((un - up) / fabs(dy) + 0.25 * (ve + ven - vw - vwn) / dx);

    // Convection fluxes
    double fe1c = qme;
    double fe2c = qme * ume;
    double fe3c = qme * vme - txye;
    double fn1c = rmn;
    double fn2c = rmn * umn - txyn;
    double fn3c = rmn * vmn;

    // Roe's dissipation
    double fe1r = 0.0, fe2r = 0.0, fe3r = 0.0;
    double fn1r = 0.0, fn2r = 0.0, fn3r = 0.0;

    if (lroe_e && hme > hdryl) {
        double dzea = fabs(dze);
        if (dzea > 0.5 * hme) {
            double dhea = fabs(he - hp);
            dzea = fmin(dzea, dhea);
            dze = copysign(dzea, dze);
        }
        double cc = 0.25 / cme;
        double c1 = ume;
        double c2 = ume + cme;
        double c3 = ume - cme;
        double c1a = fabs(c1);
        double c2a = fabs(c2);
        double c3a = fabs(c3);
        double a11 = c2 * c3a - c2a * c3;
        double a12 = c2a - c3a;
        double a21 = c2 * c3 * (c3a - c2a);
        double a22 = c2a * c2 - c3a * c3;
        double a31 = vme * (c2 * c3a - 2.0 * cme * c1a - c2a * c3);
        double a32 = vme * (c2a - c3a);
        double a33 = 2.0 * cme * c1a;

        fe1r = -(a11 * dze + a12 * dqe) * cc;
        fe2r = -(a21 * dze + a22 * dqe) * cc;
        fe3r = -(a31 * dze + a32 * dqe + a33 * dre) * cc;
    }

    if (lroe_n && ldp == 0.0f && hmn > hdryl) {
        double dzna = fabs(dzn);
        double dhna = fabs(hn - hp);
        dzna = fmin(dzna, dhna);
        dzn = copysign(dzna, dzn);
        double cc = 0.25 / cmn;
        double c1 = vmn;
        double c2 = vmn + cmn;
        double c3 = vmn - cmn;
        double c1a = fabs(c1);
        double c2a = fabs(c2);
        double c3a = fabs(c3);
        double a11 = c2 * c3a - c2a * c3;
        double a13 = c2a - c3a;
        double a21 = umn * (c2 * c3a - 2.0 * cmn * c1a - c2a * c3);
        double a22 = 2.0 * cmn * c1a;
        double a23 = umn * (c2a - c3a);
        double a31 = c2 * c3 * (c3a - c2a);
        double a33 = c2a * c2 - c3a * c3;

        fn1r = -(a11 * dzn + a13 * drn) * cc;
        fn2r = -(a21 * dzn + a22 * dqn + a23 * drn) * cc;
        fn3r = -(a31 * dzn + a33 * drn) * cc;
    }

    // Pressure at cell side
    const double fe2p = 0.5 * gaccl * (hme * hme);
    const double fn3p = 0.5 * gaccl * (hmn * hmn);

    double fe1 = fe1c + fe1r;
    double fe2 = fe2c + fe2r + fe2p;
    double fe3 = fe3c + fe3r;
    double fn1 = fn1c + fn1r;
    double fn2 = fn2c + fn2r;
    double fn3 = fn3c + fn3r + fn3p;

    // Boundary conditions (weir discharge rate)
    const bool wl_cell = g.wl_mask != nullptr && g.wl_mask[p] != 0.0f;
    if (wl_cell) {
        if (icol == g.icol_edge_e) { fn1 = 0.0; fn2 = 0.0; fn3 = 0.0; }
        if (irow == NROWSl) { fe1 = 0.0; fe2 = 0.0; fe3 = 0.0; }
    } else {
        if (icol == g.icol_edge_w || icol == g.icol_edge_e) {
            fn1 = fmin(volrat, sqrt(gaccl) * pow(fmax(hp, 0.0), 1.5));
        }
        if (irow == 1 || irow == NROWSl) {
            fe1 = fmin(volrat, sqrt(gaccl) * pow(fmax(hp, 0.0), 1.5));
        }
    }

    // Mass balance: restrict the outflow to the available water
    double volpot = arbase * hp;
    volrat = volpot / dtl;

    if (volrat > 0.0) {
        if (fe1 > 0.0 && fn1 > 0.0) {
            if (fe1 * dy + fn1 * dx > volrat) {
                double cf = fn1 * dx / (fe1 * dy + fn1 * dx);
                fe1 = (1.0 - cf) * volrat / dy;
                fn1 = cf * volrat / dx;
            }
        } else if (fe1 > 0.0) {
            fe1 = fmin(fe1 * dy, volrat) / dy;
        } else if (fn1 > 0.0) {
            fn1 = fmin(fn1 * dx, volrat) / dx;
        }
    } else {
        fe1 = 0.0;
        fn1 = 0.0;
    }

    g.fn1[p] = fn1; g.fn2[p] = fn2; g.fn3[p] = fn3;
    g.fe1[p] = fe1; g.fe2[p] = fe2; g.fe3[p] = fe3;
}

// ===========================================================================
// Phase 2: dispatch dry / wet
// ===========================================================================
FX_HD void flux_cell(const Grid& g, unsigned int irow, unsigned int icol)
{
    const size_t p = at(g, irow, icol);
    const float cell_neumann = g.neumann[p];
    if (g.ldry[p] == 1.0f && cell_neumann == 0.0f) {
        solver_dry(g, irow, icol);
    } else if (cell_neumann == 0.0f) {
        solver_wet(g, irow, icol);
    }
}

// Face discharge used by the momentum smoothing (former qxf / qyf arrays):
// fe1 * dt (legacy, m2) without MANNING_N, the unit-consistent fe1 with it;
// zero on wall / NODATA cells.
FX_HD double face_q(const Grid& g, const double* f1, size_t p, double qxf_scale) {
    return (g.neumann[p] == 0.0f) ? f1[p] * qxf_scale : 0.0;
}

// ===========================================================================
// Phase 3: flux divergence, bed-slope source, state update, smoothing,
// Manning friction (former phases 3 and 4 of hydrodynamics_calc, fused:
// the intermediate dh / dqx / dqy / qxf / qyf arrays are not stored).
// ===========================================================================
FX_HD void update_cell(const Grid& g, unsigned int irow, unsigned int icol)
{
    const double dtl = g.dtfl;
    const double inv_dxy = 1.0 / g.dxy;
    const double qxf_scale = (g.manning_n > 0.0) ? 1.0 : dtl;

    const size_t p  = at(g, irow, icol);
    const size_t pw = at(g, irow - 1, icol);
    const size_t ps = at(g, irow, icol - 1);
    const float cell_neumann_in = g.neumann[p];

    double dh = 0.0, dqx = 0.0, dqy = 0.0;
    if (cell_neumann_in == 0.0f) {
        const double fe1_w = g.fe1[pw];
        const double fe1_p = g.fe1[p];
        const double fn1_s = g.fn1[ps];
        const double fn1_p = g.fn1[p];
        dh = ((fe1_w - fe1_p) * inv_dxy + (fn1_s - fn1_p) * inv_dxy) * dtl;

        const double fe2_w = g.fe2[pw];
        const double fe2_p = g.fe2[p];
        const double fn2_s = g.fn2[ps];
        const double fn2_p = g.fn2[p];
        dqx = ((fe2_w - fe2_p) * inv_dxy + (fn2_s - fn2_p) * inv_dxy) * dtl;

        const double fe3_w = g.fe3[pw];
        const double fe3_p = g.fe3[p];
        const double fn3_s = g.fn3[ps];
        const double fn3_p = g.fn3[p];
        dqy = ((fe3_w - fe3_p) * inv_dxy + (fn3_s - fn3_p) * inv_dxy) * dtl;

        // Hydrostatic-reconstruction bed-slope source (Audusse et al. 2004)
        const double zp  = g.z[p];
        const double zbp = g.zb[p];
        const double he_s = fmax(0.0, zp - fmax(zbp, g.zb[at(g, irow + 1, icol)]));
        const double hw_s = fmax(0.0, zp - fmax(zbp, g.zb[pw]));
        const double hn_s = fmax(0.0, zp - fmax(zbp, g.zb[at(g, irow, icol + 1)]));
        const double hs_s = fmax(0.0, zp - fmax(zbp, g.zb[ps]));
        dqx += 0.5 * g.gacc * (he_s * he_s - hw_s * hw_s) * inv_dxy * dtl;
        dqy += 0.5 * g.gacc * (hn_s * hn_s - hs_s * hs_s) * inv_dxy * dtl;
    }

    g.z[p] = g.z[p] + dh;
    const double hp = fmax(0.0, g.z[p] - g.zb[p]);
    g.h[p] = hp;

    if (hp < g.hdry || cell_neumann_in == 1.0f) {
        g.qx[p] = 0.0;
        g.qy[p] = 0.0;
        g.us[p] = 0.0;
        g.ldry[p] = 1.0f;
    } else {
        g.qx[p] = g.qx[p] + dqx;
        g.qy[p] = g.qy[p] + dqy;

        // Smoothing with neighbouring face discharges
        const double qxf_w = face_q(g, g.fe1, pw, qxf_scale);
        const double qxf_p = face_q(g, g.fe1, p, qxf_scale);
        g.qx[p] = 0.1 * qxf_w + 0.8 * g.qx[p] + 0.1 * qxf_p;

        const double qyf_s = face_q(g, g.fn1, ps, qxf_scale);
        const double qyf_p = face_q(g, g.fn1, p, qxf_scale);
        g.qy[p] = 0.1 * qyf_s + 0.8 * g.qy[p] + 0.1 * qyf_p;

        // Manning bed friction (MANNING_N > 0), point-implicit
        if (g.manning_n > 0.0) {
            const double gn2 = g.gacc * g.manning_n * g.manning_n;
            // single-precision root, as std::sqrt(float gacc) in the former code
            const double sqrt_g = (double)sqrtf((float)g.gacc);
            const double qxp = g.qx[p];
            const double qyp = g.qy[p];
            const double qmag = sqrt(qxp * qxp + qyp * qyp);
            const double hf = fmax(hp, g.hdry);
            const double cfric = gn2 * qmag / pow(hf, 7.0 / 3.0);
            const double ffac = 1.0 / (1.0 + dtl * cfric);
            g.qx[p] = qxp * ffac;
            g.qy[p] = qyp * ffac;
            g.us[p] = sqrt_g * g.manning_n * (qmag * ffac / hf) / pow(hf, 1.0 / 6.0);
        }

        g.ldry[p] = 0.0f;
    }
}

// ===========================================================================
// Courant condition, one cell. Also saves h0 / ldry_prev (ADE, steady-state
// check) and refreshes ldry. Returns the cell's stable time step (9e10 when
// dry) and accumulates the maximum depth.
// ===========================================================================
FX_HD double courant_cell(const Grid& g, double cfl, double* h0, float* ldry_prev,
                          unsigned int irow, unsigned int icol, double& hpall)
{
    const size_t p = at(g, irow, icol);
    double hp_local = g.h[p];
    if (h0) h0[p] = hp_local;
    if (ldry_prev) ldry_prev[p] = g.ldry[p];
    if (hp_local > g.hdry) {
        g.ldry[p] = 0.0f;
        hp_local = fmax(hp_local, g.hdry);
        hpall = fmax(hpall, g.h[p]);
        const double c0 = sqrt(g.gacc * g.h[p]);
        const double u0 = fmax(.000001, fabs(g.qx[p] / hp_local));
        const double v0 = fmax(.000001, fabs(g.qy[p] / hp_local));
        return fmin(cfl * g.dxy / (u0 + c0), cfl * g.dxy / (v0 + c0));
    }
    g.ldry[p] = 1.0f;
    return 9.e10;
}

// ===========================================================================
// Forcing, one cell (GPU path; transcriptions of add_meteo, add_inflow,
// apply_water_level_bc and apply_soil_infiltration without the ADE terms).
// ===========================================================================
FX_HD void meteo_cell(const Grid& g, double* h0, unsigned int irow, unsigned int icol,
                      double meteoi, double nodata)
{
    const size_t p = at(g, irow, icol);
    if (g.zb[p] != nodata) {
        g.z[p] = g.z[p] + meteoi;
        g.h[p] = fmax(g.z[p] - g.zb[p], 0.0);
        if (g.h[p] <= g.hdry) g.ldry[p] = 0.0f;   // (sic) as in add_meteo
        h0[p] = g.h[p];
    }
}

FX_HD void inflow_cell(const Grid& g, double* h0, unsigned int irow, unsigned int icol,
                       double inflowi)
{
    const size_t p = at(g, irow, icol);
    if (g.z[p] <= g.zb[p]) g.z[p] = g.zb[p];
    g.z[p] = g.z[p] + inflowi;
    g.h[p] = fmax(g.z[p] - g.zb[p], 0.0);
    g.ldry[p] = (g.h[p] <= g.hdry) ? 1.0f : 0.0f;
    h0[p] = g.h[p];
}

// Water-level (stage) boundary cell: new depth and zero-gradient discharge
// from the interior neighbour (read only). Returns the volume added [m3].
FX_HD double wl_compute(const Grid& g, unsigned int ir, unsigned int ic,
                        unsigned int jr, unsigned int jc, double level, bool zero_vel,
                        double& h_new, double& qxn, double& qyn)
{
    const size_t p = at(g, ir, ic);
    const size_t q = at(g, jr, jc);
    const double zbp = g.zb[p];
    const double h_old = fmax(0.0, g.z[p] - zbp);
    h_new = fmax(0.0, level - zbp);
    const double dv = (h_new - h_old) * g.arbase;
    qxn = 0.0;
    qyn = 0.0;
    if (!zero_vel && h_new > g.hdry) {
        const double h_in = fmax(0.0, g.z[q] - g.zb[q]);
        if (h_in > g.hdry) {
            qxn = g.qx[q] / h_in * h_new;
            qyn = g.qy[q] / h_in * h_new;
        }
    }
    return dv;
}

FX_HD void wl_store(const Grid& g, double* h0, unsigned int ir, unsigned int ic,
                    double h_new, double qxn, double qyn)
{
    const size_t p = at(g, ir, ic);
    g.z[p] = g.zb[p] + h_new;
    g.h[p] = h_new;
    h0[p] = h_new;
    g.qx[p] = qxn;
    g.qy[p] = qyn;
    g.ldry[p] = (h_new > g.hdry) ? 0.0f : 1.0f;
}

FX_HD void soil_cell(const Grid& g, unsigned int irow, unsigned int icol, double dt,
                     double* rate, const double* Ks_, const double* f0_,
                     const double* k_, double* twet_soil)
{
    const size_t p = at(g, irow, icol);
    if (g.neumann[p] == 1.0f) return;
    const double Ks = Ks_[p];
    if (Ks <= 0.0) return;
    const double h_surface = fmax(g.z[p] - g.zb[p], 0.0);
    if (h_surface <= 0.0) return;
    const double f0 = f0_[p];
    const double k_decay = k_[p];
    const double t_wet = twet_soil[p];
    const double f_rate = Ks + (f0 - Ks) * exp(-k_decay * t_wet);
    const double infil = fmin(f_rate * dt, h_surface);
    g.z[p] -= infil;
    g.h[p] = fmax(g.z[p] - g.zb[p], 0.0);
    g.ldry[p] = (g.h[p] <= g.hdry) ? 1.0f : 0.0f;
    rate[p] = infil / dt;
    twet_soil[p] += dt;
}

} // namespace fx

#endif // FLUXOS_SOLVER_CORE_H_INCLUDED
