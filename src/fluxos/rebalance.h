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
// Dynamic load balancing of the column strips (MPI ranks / GPUs).
//
// In a flood the water fills a small, moving part of the grid, and the dry
// tiles are skipped, so equal-width strips leave most ranks idle while one
// or two do all the work. Every FLUXOS_REBALANCE_STEPS steps (default 200)
// the ranks share the number of active tiles per column; if a new split
// would cut the busiest rank's load by more than FLUXOS_REBALANCE_GAIN
// (default 15 %), the strip boundaries move and the columns migrate to
// their new owners (neighbour-to-neighbour, contiguous blocks). Values are
// only moved, never recomputed, so results stay bit-for-bit identical.
// A rank never holds more than FLUXOS_REBALANCE_MAX_COLS_FACTOR (default 3)
// times the average strip width, to bound its (GPU) memory.
// ---------------------------------------------------------------------------

#ifndef REBALANCE_H_INCLUDED
#define REBALANCE_H_INCLUDED

#include <fstream>
#include <functional>
#include <vector>

#include "GlobVar.h"

struct RebalanceConfig {
    unsigned long long every = 200;   // steps between checks (0 = off)
    double gain = 0.15;               // required relative cut of the max load
    double max_cols_factor = 3.0;     // cap: strip width <= factor x average
    // gpu = true: off unless FLUXOS_REBALANCE_STEPS is set. Moving the strips
    // copies the whole state off and back onto the GPUs, which cost more
    // than it saved in the A100 benchmark (0.625 m: 74 s vs 55 s on 4 GPUs).
    static RebalanceConfig from_env(bool gpu = false);
};

// Per-column work weights of this rank (interior columns 1..NCOLS) from the
// active-tile flags (column-major tiles, ntr x ntc, TC columns per tile).
std::vector<double> column_weights_from_tiles(const unsigned char* act, unsigned int ntr,
                                              unsigned int ntc, unsigned int TC,
                                              unsigned int ncols);

// Collective. Returns true if the strips changed; then `before_move` was
// called first (e.g. copy the GPU state to the host) and the caller must
// rebuild anything sized by the strip (tile flags, GPU arrays).
bool rebalance_strips(GlobVar& ds, const std::vector<double>& local_weights,
                      const RebalanceConfig& cfg, std::ofstream& log,
                      const std::function<void()>& before_move);

#endif // REBALANCE_H_INCLUDED
