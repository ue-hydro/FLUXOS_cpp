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

#include <iostream>
#include <fstream>
#include <math.h>
#include <limits>
#include <armadillo>
#include <string>
#include <memory> 
#include <chrono>
#include <cstdio>
#include <algorithm>
#include <ctime>  

#include <vector> 
#include <dirent.h>
#include <sys/types.h>

#include "jnlohmann/json.hpp"
using json = nlohmann::json;

#include "common.h"
#include "GlobVar.h"
#include "read_functions.h"
#include "initiate.h"
#include "hydrodynamics_calc.h"
#include "water_level_bc.h"
#include "ADEsolver_calc.h"
#include "write_results.h"
#include "mpi_domain.h"
#include "domain_setup.h"
#include "rebalance.h"

#ifdef USE_CUDA
#include "cuda_memory.h"
#include "cuda_kernels.h"
#include "gpu_step.h"
#endif

#include "soil_infiltration.h"

#ifdef USE_TRIMESH
#include "trimesh/TriMesh.h"
#include "trimesh/TriSolution.h"
#include "trimesh/tri_mesh_io.h"
#include "trimesh/tri_initiate.h"
#include "trimesh/tri_hydrodynamics.h"
#include "trimesh/tri_ade_solver.h"
#include "trimesh/tri_forcing.h"
#include "trimesh/tri_write_results.h"
#include "trimesh/tri_mpi_domain.h"
#include "trimesh/tri_soil_infiltration.h"
#ifdef USE_CUDA
#include "trimesh/tri_cuda_memory.h"
#include "trimesh/tri_cuda_kernels.h"
#endif
#endif // USE_TRIMESH

static bool use_trimesh_flag_for_perf(const GlobVar& ds) { return ds.mesh_type == "triangular"; }

int main(int argc, char* argv[])
{
    unsigned int NROWSl, NCOLSl, it = 0;
    unsigned int irow, icol, print_next, timstart;
    int ntim_meteo, ntim_inflow;
    double c0,hp,v0,u0, hpall, ks_input;
    bool outwritestatus;
    int nchem;
    std::vector<unsigned int> chem_mobile;

    bool errflag = false;

    std::chrono::duration<double> elapsed_seconds;
    auto start = std::chrono::system_clock::now();
    auto end = std::chrono::system_clock::now();
    std::string coment_sim_str;

    std::string modset_flname (argv[1]);
    std::string dirpath = SplitFilename (modset_flname);

#ifdef USE_MPI
    // Initialize MPI early (domain size will be set later after reading DEM)
    // Note: Full initialization happens after we know the domain size
    int mpi_initialized = 0;
    MPI_Initialized(&mpi_initialized);
    if (!mpi_initialized) {
        int provided;
        MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
    }
    int world_rank, world_size;
    MPI_Comm_rank(MPI_COMM_WORLD, &world_rank);
    MPI_Comm_size(MPI_COMM_WORLD, &world_size);
    bool is_root = (world_rank == 0);
#else
    bool is_root = true;
#endif
    mpi_domain.init();

    // #######################################################
    // create/Open Log file (only on root process)
    // #######################################################
    std::ofstream logFLUXOSfile;
    if (is_root) {
        logFLUXOSfile.open(dirpath + "/fluxos_run.log");
    }
    if (is_root) std::cout << "FLUXOS"  << std::endl;
    logFLUXOSfile << "FLUXOS \n";
    logFLUXOSfile << "\n-----------------------------------------------\n" << std::endl;
    std::time_t start_time = std::chrono::system_clock::to_time_t(start);
    std::cout << "Simulation started... " << std::ctime(&start_time)  << std::endl;
    logFLUXOSfile << "Simulation started... " << std::ctime(&start_time);
    
    // #######################################################
    // Read modset MASTER FILE (JSON)
    // #######################################################
    json master_MODSET_local;
    std::ifstream i(modset_flname);
    if (!i.good()) {
        std::cerr << "ERROR: cannot open modset file '" << modset_flname
                  << "' (current working directory is"
                  << " important — the path is resolved relative to CWD)."
                  << std::endl;
        std::cerr << "  Hint: run FLUXOS from the repo root, e.g.\n"
                  << "        cd /work && ./bin/fluxos "
                  << modset_flname << std::endl;
        exit(EXIT_FAILURE);
    }
    master_MODSET_local = json::parse(i,
        /* callback */ nullptr,
        /* allow exceptions */ false,
        /* skip_comments */ true);
    if (master_MODSET_local.is_discarded()) {
        std::cerr << "ERROR: '" << modset_flname
                  << "' is not valid JSON (parser returned 'discarded')."
                  << std::endl;
        std::cerr << "  Hint: validate the file with `python -c "
                  << "\"import json; json.load(open('" << modset_flname
                  << "'))\"` — a missing comma, stray comment, or BOM "
                  << "character will trip the parser." << std::endl;
        exit(EXIT_FAILURE);
    }
    
    // #######################################################
    // Get the size of the domain (nrow and ncol)
    // #######################################################
    errflag = get_domain_size(
        &NROWSl,
        &NCOLSl,
        master_MODSET_local,
        logFLUXOSfile);
    if (errflag)
        exit(EXIT_FAILURE);
    
    // #######################################################
    // Domain decomposition (regular mesh, MPI): strips of columns
    // #######################################################
    bool split = false;
#ifdef USE_MPI
    {
        std::string mesh_type_json = "regular";
        auto it_mt = master_MODSET_local.find("MESH_TYPE");
        if (it_mt != master_MODSET_local.end() && it_mt->is_string())
            mesh_type_json = it_mt->get<std::string>();
        split = (world_size > 1 && mesh_type_json != "triangular");
    }
#endif
    if (split) {
        if (!mpi_domain.partition(NCOLSl)) {
            if (is_root)
                std::cerr << "ERROR: " << mpi_domain.size << " MPI ranks for " << NCOLSl
                          << " columns: every rank needs at least 2 columns" << std::endl;
            mpi_domain.abort(EXIT_FAILURE);
        }
    } else {
        mpi_domain.single(NCOLSl);
    }

    // #######################################################
    // Initiate variables on the heap (this rank's strip)
    // #######################################################
    GlobVar ds(
        NROWSl+2,
        mpi_domain.ncols()+2);
    
    // #######################################################
    // Input/read data
    // #######################################################
    ds.cfl = 1; // Courant number; reset in read_modset (COURANT_NUMBER, default 0.5 regular mesh)
    ds.ntim = 0;// maximum time step (seconds)
    ds.cvdef = 0.07; // for turbulent stress calc
    ds.nuem = 1.793e-6; // molecular dynamic viscosity (for turbulent stress calc)

    // #######################################################
    // Save master_MODSET_local in GlobVar
    // #######################################################
    ds.master_MODSET = master_MODSET_local;
    
    // #######################################################
    // read model set up
    // #######################################################
    errflag = read_modset(
        ds,
        modset_flname,
        &ks_input,
        logFLUXOSfile);
    if (errflag)
        exit(EXIT_FAILURE);

    // #######################################################
    // Soil infiltration configuration (constant-rate loss model)
    // #######################################################
    SoilConfig soil_config;
    read_soil_config(ds.master_MODSET, soil_config, logFLUXOSfile);
    ds.soil_infiltration_enabled = soil_config.enabled;

    // #######################################################
    // Steady-state configuration
    // #######################################################
    read_steady_state_config(ds.master_MODSET, ds, logFLUXOSfile);

    // #######################################################
    // Provide info to console
    // #######################################################
    logFLUXOSfile << "Simulation: " + ds.sim_purp + "\n\n";
    logFLUXOSfile << "Print step (s) = " + std::to_string(ds.print_step) + "\n";
    logFLUXOSfile << "Roughness height (m) = " + std::to_string(ks_input) + "\n";
    logFLUXOSfile << "Cell size (m) = " + std::to_string(ds.dxy) + "\n";

    // #######################################################
    // Set size of domain and other info
    // #######################################################
    ds.NROWS = ds.MROWS - 2;
    ds.NCOLS = ds.MCOLS - 2;
    
    // #######################################################
    // Read DEM, boundaries, forcing; initial state
    // #######################################################
    if (split) {
        // Small inputs on every rank
        ntim_meteo = read_meteo(ds, logFLUXOSfile);
        ntim_inflow = read_inflow(ds, logFLUXOSfile);
        ds.ntim = std::max(ntim_meteo,ntim_inflow);
        logFLUXOSfile << "Simulation time (days) = " + std::to_string(ds.ntim) + " (= " + std::to_string(ds.ntim) + " sec)\n";
        if (ds.ade_solver == true){
            logFLUXOSfile << "\n > ADE_solver activated";
        }
        nchem = 1;
        std::vector<unsigned int> vecTemp(1);
        chem_mobile = vecTemp;
        chem_mobile[0] = 0;
        // DEM, NODATA walls, stage boundary, soil map, restart: rank 0, then scattered
        timstart = setup_decomposed_domain(ds, modset_flname, ks_input, soil_config,
                                           nchem, logFLUXOSfile);
        ds.tim = static_cast<double>(timstart);
    } else {
    setup_serial_domain(ds);
    // #######################################################
    // Read DEM
    // #######################################################    
    errflag = read_geo(
        ds,
        ks_input,
        logFLUXOSfile); // DEM
    if (errflag)
        exit(EXIT_FAILURE);
    ds.arbase = ds.dxy * ds.dxy;

    // #######################################################
    // Water-level (stage) boundary — optional, regular mesh only
    // #######################################################
    errflag = read_water_level_bc(ds, logFLUXOSfile);
    if (errflag)
        exit(EXIT_FAILURE);

    // #######################################################
    // Read soil type map (regular mesh)
    // #######################################################
    if (soil_config.enabled) {
        errflag = read_soil_map_regular(ds, soil_config, logFLUXOSfile);
        if (errflag) exit(EXIT_FAILURE);
    }

    // #######################################################
    // Read forcing: Meteo and inflow files
    // #######################################################
    ntim_meteo = read_meteo(
        ds,
        logFLUXOSfile); //  load
    ntim_inflow = read_inflow(
        ds,
        logFLUXOSfile); //  load


    // #######################################################
    // Provide simulation duraction to console
    // #######################################################
    ds.ntim = std::max(ntim_meteo,ntim_inflow); // get the max ntim

    // #######################################################
    // Provide additional information to console
    // #######################################################
    logFLUXOSfile << "Simulation time (days) = " + std::to_string(ds.ntim) + " (= " + std::to_string(ds.ntim) + " sec)\n";

    // #######################################################
    // Modules 
    // #######################################################
    // ade_solver
    if (ds.ade_solver == true){
        logFLUXOSfile << "\n > ADE_solver activated";
    }

    nchem = 1;
    std::vector<unsigned int> vecTemp(1);
    chem_mobile = vecTemp;
    chem_mobile[0] = 0;


    // #######################################################
    // Initiate
    // #######################################################
    timstart = initiation(
        ds,
        nchem,
        logFLUXOSfile);
    ds.hdry = (*ds.ks).at(1,1);  // temporary but basically saying that nothing will move until it reaches roughness height

    // Simulation clock first: the initial stage-boundary fill below reads
    // the level at ds.tim (it used to read the uninitialised clock).
    ds.tim = static_cast<double>(timstart);
    // Impose the initial water level on the stage-boundary cells (no-op
    // unless BOUNDARY_CONDITIONS.WATER_LEVEL is enabled). The volume this
    // first fill adds is counted in the BC balance like any later step.
    apply_water_level_bc(ds, nchem);
    } // end serial set-up
    print_next = timstart;
    print_next = print_next + ds.print_step;

#ifdef USE_CUDA
    // Initialize CUDA GPU memory and copy all fields to device (regular mesh)
    CudaMemoryManager cuda_mem;
#endif

#ifdef USE_TRIMESH
    // #######################################################
    // Triangular mesh initialization (when USE_TRIMESH is compiled)
    // #######################################################
    TriMesh tri_mesh;
    TriSolution tri_sol;
    bool use_trimesh = (ds.mesh_type == "triangular");
#ifdef USE_MPI
    TriMPIDomain tri_mpi_domain;
#endif
#ifdef USE_CUDA
    TriCudaMemoryManager tri_cuda_mem;
#endif
    // PVD time series tracker for VTK output
    std::vector<std::pair<double, std::string>> tri_pvd_entries;

    if (use_trimesh) {
        logFLUXOSfile << "\n > Triangular mesh mode activated\n";
        logFLUXOSfile << "   Mesh file: " + ds.mesh_file + "\n";
        logFLUXOSfile << "   Mesh format: " + ds.mesh_format + "\n";

        // Read triangular mesh
        if (!read_mesh_file(ds.mesh_file, ds.mesh_format, tri_mesh)) {
            logFLUXOSfile << "ERROR: Failed to read triangular mesh file: " + ds.mesh_file + "\n";
            exit(EXIT_FAILURE);
        }

        // Build edge-cell connectivity, then compute geometry (areas, normals,
        // edge lengths, LSQ matrices). build_edges() must come first because
        // compute_geometry() needs the edges to compute their lengths/normals.
        tri_mesh.build_edges();
        tri_mesh.compute_geometry();

        if (!tri_mesh.validate()) {
            logFLUXOSfile << "ERROR: Triangular mesh validation failed\n";
            exit(EXIT_FAILURE);
        }

        logFLUXOSfile << "   Mesh cells: " + std::to_string(tri_mesh.num_cells) + "\n";
        logFLUXOSfile << "   Mesh edges: " + std::to_string(tri_mesh.num_edges) + "\n";
        logFLUXOSfile << "   Mesh vertices: " + std::to_string(tri_mesh.num_vertices) + "\n";

        // Allocate solution arrays
        tri_sol.allocate(tri_mesh.num_cells, tri_mesh.num_edges, nchem);

        // Initialize solution: interpolate DEM, find inflow cell, set BCs
        tri_initiation(ds, tri_mesh, tri_sol, nchem, logFLUXOSfile);

        // Apply boundary conditions from mesh tags
        tri_apply_boundary_conditions(ds, tri_mesh, tri_sol);

        // Set hdry from ks (consistent with regular mesh)
        ds.hdry = tri_sol.ks[0]; // use first cell ks as hdry

        // Initialize soil infiltration for triangular mesh
        if (soil_config.enabled) {
            errflag = tri_init_soil(ds, tri_mesh, tri_sol, soil_config, logFLUXOSfile);
            if (errflag) exit(EXIT_FAILURE);
        }

#ifdef USE_MPI
        // MPI domain decomposition for triangular mesh
        tri_mpi_domain.init();
        tri_mpi_domain.partition_mesh(tri_mesh);
        logFLUXOSfile << "   MPI partitions: " + std::to_string(tri_mpi_domain.size) + "\n";
#endif

#ifdef USE_CUDA
        // GPU memory for triangular mesh
        tri_cuda_mem.allocate(tri_mesh, tri_sol);
        tri_cuda_mem.copy_solution_to_device(tri_sol);
        tri_cuda_mem.update_scalars(ds.hdry, ds.gacc, ds.cfl, ds.cvdef, ds.nuem, ds.dtfl);
        logFLUXOSfile << "   CUDA GPU acceleration enabled for triangular mesh\n";
#endif

        // Print mesh quality statistics
        tri_mesh.print_info(logFLUXOSfile);
        tri_mesh.print_info(std::cout);

        logFLUXOSfile << "   Triangular mesh initialization complete\n";

    } else {
#endif // USE_TRIMESH

        // Regular mesh CUDA initialization (only when not using trimesh)
#ifdef USE_CUDA
        gpu_select_device(true);
        gpu_init(ds, cuda_mem, logFLUXOSfile);
        logFLUXOSfile << "\n > CUDA GPU acceleration enabled\n";
#endif

#ifdef USE_TRIMESH
    } // end if (use_trimesh) else
#endif

    std::cout << "-----------------------------------------------\n" << std::endl;
    logFLUXOSfile << "\n-----------------------------------------------\n" << std::endl;
    
    
    // #######################################################
    // Courant Condition: determine maximum time step for numerical stabilitity
    // #######################################################
    bool steady_state_reached = false;

    // Strip load balancing (MPI / multi-GPU), see rebalance.h
#ifdef USE_CUDA
    const RebalanceConfig rb_cfg = RebalanceConfig::from_env(true);
#else
    const RebalanceConfig rb_cfg = RebalanceConfig::from_env(false);
#endif

    // Performance counters (printed at the end of the run)
    const auto perf_t0 = std::chrono::steady_clock::now();
    double perf_output_s = 0.0;
    unsigned long long perf_steps = 0;

    while(ds.tim <= ds.ntim)
    {
        perf_steps++;
        // Reset vars
        ds.dtfl=9.e10;
        hpall = 0.0f;

        // Courant condition calculation
        double dtfl_local = 9.e10;
        double hpall_local = 0.0;

#ifdef USE_TRIMESH
        if (use_trimesh) {
            // ---- Triangular mesh Courant condition ----
#ifdef USE_CUDA
            tri_cuda_mem.update_scalars(ds.hdry, ds.gacc, ds.cfl, ds.cvdef, ds.nuem, ds.dtfl);
            tri_cuda_courant_condition(tri_cuda_mem, dtfl_local, hpall_local);
#else
            tri_courant_condition(ds, tri_mesh, tri_sol, dtfl_local, hpall_local);
#endif
        } else {
#endif // USE_TRIMESH

        // ---- Regular mesh Courant condition ----
#ifdef USE_CUDA
        // GPU Courant condition
        gpu_courant(ds, cuda_mem, dtfl_local, hpall_local);
#else
        // CPU: active tiles of this step, then the Courant condition
        tiles_begin_step(ds);
        courant_calc(ds, dtfl_local, hpall_local);
#endif

#ifdef USE_TRIMESH
        } // end regular mesh Courant condition
#endif

        // Apply reduction results and time constraint
#ifdef USE_MPI
        // Global reduction across all MPI processes for Courant condition
#ifdef USE_TRIMESH
        if (use_trimesh) {
            dtfl_local = tri_mpi_domain.global_min(dtfl_local);
            hpall_local = tri_mpi_domain.global_max(hpall_local);
        } else {
#endif
            dtfl_local = mpi_domain.global_min(dtfl_local);
            hpall_local = mpi_domain.global_max(hpall_local);
#ifdef USE_TRIMESH
        }
#endif
#endif
        ds.dtfl = fmin(dtfl_local, print_next - ds.tim);

        // Forcing-cadence cap. The CFL condition above is evaluated from
        // the CURRENT solution state; when the domain is dry (first step
        // after a cold start) it yields dtfl_local = 9e10, because there
        // is no water to limit. Without this cap, `ds.dtfl` then collapses
        // to `print_next - ds.tim` — i.e. the entire first 900 s print
        // interval in one step — and the forcing module is called once
        // with dtfl = 900 s, pumping ~Q·900 m³ = tens of thousands of m³
        // into a single cell in one go. The resulting spike dominates
        // the flood for many subsequent steps regardless of mesh type.
        //
        // Fix: clamp dtfl to the next forcing breakpoint, plus a 1 s
        // absolute floor, so the ramp is integrated in small enough
        // chunks to match the file's time resolution. Once water is in
        // the domain, CFL takes over (dtfl_local « 1 s typically) and
        // this cap becomes inert.
        auto next_forcing_dt = [&](const std::unique_ptr<arma::Mat<float>>& f) {
            if (!f) return std::numeric_limits<double>::infinity();
            const arma::Mat<float>& m = *f;
            for (arma::uword r = 0; r < m.n_rows; r++) {
                double tk = static_cast<double>(m(r, 0));
                if (tk > ds.tim) return tk - static_cast<double>(ds.tim);
            }
            return std::numeric_limits<double>::infinity();
        };
        double dt_forcing = std::min(next_forcing_dt(ds.inflow),
                                     next_forcing_dt(ds.meteo));
        const double DT_ABS_MAX = 1.0;   // sane ceiling for dry-start phase
        ds.dtfl = std::fmin(ds.dtfl, std::fmax(dt_forcing, DT_ABS_MAX));
        hpall = hpall_local;

        ds.tim = ds.tim + ds.dtfl;

        // #######################################################
        // Add forcing: meteo and inflow
        // #######################################################
#ifdef USE_TRIMESH
        if (use_trimesh) {
            // ---- Triangular mesh forcing ----
            errflag = tri_add_meteo(ds, tri_mesh, tri_sol, nchem);
            if (errflag) exit(EXIT_FAILURE);

            errflag = tri_add_inflow(ds, tri_mesh, tri_sol, nchem);
            if (errflag) exit(EXIT_FAILURE);

            // Apply soil infiltration (after forcing, before solver)
            if (soil_config.enabled) {
                tri_apply_soil_infiltration(ds, tri_mesh, tri_sol, soil_config);
            }

#ifdef USE_CUDA
            // Sync forcing-modified fields to GPU
            tri_cuda_mem.copy_solution_to_device(tri_sol);
            tri_cuda_mem.update_scalars(ds.hdry, ds.gacc, ds.cfl, ds.cvdef, ds.nuem, ds.dtfl);
#endif
        } else {
#endif // USE_TRIMESH

        // ---- Regular mesh forcing ----
#ifdef USE_CUDA
        // GPU: forcing kernels (host forcing only with ADE)
        errflag = gpu_forcing(ds, cuda_mem, nchem, soil_config);
        if (errflag) mpi_domain.abort(EXIT_FAILURE);
#else
        errflag = add_meteo(ds, nchem);

        if (errflag) mpi_domain.abort(EXIT_FAILURE);

        errflag = add_inflow(ds, nchem);

        if (errflag) mpi_domain.abort(EXIT_FAILURE);

        // Apply soil infiltration (after forcing, before solver)
        if (soil_config.enabled) {
            apply_soil_infiltration(ds, soil_config);
        }

        // Water-level (stage) boundary: re-impose level(t) on BC cells
        apply_water_level_bc(ds, nchem);
#endif

#ifdef USE_TRIMESH
        } // end regular mesh forcing
#endif

        // #######################################################
        // CALL FLOW SOLVERS
        // #######################################################
        if (hpall!=0)
        {
            it++;

#ifdef USE_TRIMESH
            if (use_trimesh) {
                // ============================================================
                // TRIANGULAR MESH SOLVERS
                // ============================================================
#ifdef USE_CUDA
                // GPU: Triangular mesh hydrodynamics
                tri_cuda_mem.update_scalars(ds.hdry, ds.gacc, ds.cfl, ds.cvdef, ds.nuem, ds.dtfl);
                tri_cuda_hydrodynamics_calc(tri_cuda_mem);

                // ADE solver on triangular mesh (edge-based, runs on CPU with GPU sync)
                if (ds.ade_solver == true) {
                    tri_cuda_mem.copy_solution_to_host(tri_sol);
                    for (int ichem = 0; ichem < (int)chem_mobile.size(); ichem++) {
                        tri_adesolver_calc(ds, tri_mesh, tri_sol, it, chem_mobile[ichem]);
                    }
                    tri_cuda_mem.copy_solution_to_device(tri_sol);
                }
#else
                // CPU: Triangular mesh hydrodynamics
                tri_hydrodynamics_calc(ds, tri_mesh, tri_sol);

                // ADE solver (edge-based advection + dispersion)
                if (ds.ade_solver == true) {
                    for (int ichem = 0; ichem < (int)chem_mobile.size(); ichem++) {
                        tri_adesolver_calc(ds, tri_mesh, tri_sol, it, chem_mobile[ichem]);
                    }
                }
#endif
            } else {
#endif // USE_TRIMESH

            // ============================================================
            // REGULAR MESH SOLVERS (original code, unchanged)
            // ============================================================
#ifdef USE_CUDA
            // GPU: dynamic wave solver (halo exchange between GPUs inside)
            gpu_hydro(ds, cuda_mem);

            // ADE solver on the CPU with the GPU's flow fields
            if(ds.ade_solver==true){
                for(int ichem=0;ichem<(int)chem_mobile.size();ichem++){
                    gpu_ade(ds, cuda_mem, it, chem_mobile[ichem]);
                };
            }
#else
            // CPU: Dynamic wave solver
            hydrodynamics_calc(ds);

            // ADE solver
            if(ds.ade_solver==true){
                for(int ichem=0;ichem<(int)chem_mobile.size();ichem++){
                    adesolver_calc(ds, it, chem_mobile[ichem]);
                };
            }
#endif

            // Load balancing of the strips (MPI / multi-GPU)
            if (split && rb_cfg.every > 0 && (it % rb_cfg.every) == 0) {
#ifdef USE_CUDA
                const std::vector<double> w = gpu_column_weights(ds, cuda_mem);
                if (rebalance_strips(ds, w, rb_cfg, logFLUXOSfile,
                                     [&]() { gpu_download_all(ds, cuda_mem); }))
                    gpu_reinit(ds, cuda_mem, logFLUXOSfile);
#else
                const std::vector<double> w = tiles_column_weights_cpu(static_cast<unsigned int>(ds.NCOLS));
                if (rebalance_strips(ds, w, rb_cfg, logFLUXOSfile, []() {}))
                    tiles_prepare(ds);
#endif
            }

#ifdef USE_TRIMESH
            } // end regular mesh solvers
#endif

        }

        // #######################################################
        // Steady-state convergence check
        // #######################################################
        if (ds.steady_state_enabled && ds.tim > ds.steady_state_min_time && hpall > 0)
        {
            double max_dh = 0.0;

#ifdef USE_TRIMESH
            if (use_trimesh) {
                // Triangular mesh: compare h to h0
#ifdef USE_CUDA
                tri_cuda_mem.copy_solution_to_host(tri_sol);
#endif
                for (size_t ci = 0; ci < tri_mesh.num_cells; ci++) {
                    double dh = std::fabs(tri_sol.h[ci] - tri_sol.h0[ci]);
                    max_dh = std::fmax(max_dh, dh);
                }
            } else {
#endif // USE_TRIMESH

                // Regular mesh: compare h to h0
#ifdef USE_CUDA
                max_dh = gpu_max_dh(cuda_mem);
#else
                {
                    const unsigned int NCOLS_local = ds.NCOLS;
                    const unsigned int NROWS_local = ds.NROWS;
                    arma::Mat<double>& h_ref = *ds.h;
                    arma::Mat<double>& h0_ref = *ds.h0;

                    #pragma omp parallel for collapse(2) reduction(max:max_dh) schedule(static)
                    for (unsigned int icol = 1; icol <= NCOLS_local; icol++) {
                        for (unsigned int irow = 1; irow <= NROWS_local; irow++) {
                            double dh = std::fabs(h_ref(irow,icol) - h0_ref(irow,icol));
                            max_dh = std::fmax(max_dh, dh);
                        }
                    }
                }
#endif

#ifdef USE_TRIMESH
            }
#endif

            // MPI global reduction
#ifdef USE_MPI
#ifdef USE_TRIMESH
            if (use_trimesh) {
                max_dh = tri_mpi_domain.global_max(max_dh);
            } else {
#endif
                max_dh = mpi_domain.global_max(max_dh);
#ifdef USE_TRIMESH
            }
#endif
#endif

            if (max_dh < ds.steady_state_tolerance) {
                steady_state_reached = true;
                if (is_root) {
                    std::cout << "STEADY STATE reached at t=" << ds.tim
                              << "s | max|dh|=" << max_dh
                              << " < tol=" << ds.steady_state_tolerance << std::endl;
                    logFLUXOSfile << "STEADY STATE reached at t=" << std::to_string(ds.tim)
                                  << "s | max|dh|=" << std::to_string(max_dh)
                                  << " < tol=" << std::to_string(ds.steady_state_tolerance) << "\n";
                }
                // Force final output
                print_next = ds.tim;
            }
        }

        // #######################################################
        // PRINT RESULTS
        // #######################################################
        if (ds.tim>=print_next)
        {
            end = std::chrono::system_clock::now();
            elapsed_seconds = end-start;

#ifdef USE_TRIMESH
            if (use_trimesh) {
                // ---- Triangular mesh VTK output ----
#ifdef USE_CUDA
                tri_cuda_mem.copy_output_to_host(tri_sol);
#endif
                outwritestatus = tri_write_results(
                    ds, tri_mesh, tri_sol,
                    std::round(print_next),
                    elapsed_seconds);

                if (outwritestatus == true) {
                    // Track for PVD time series
                    std::string vtu_filename = std::to_string((int)std::round(print_next)) + ".vtu";
                    tri_pvd_entries.push_back(std::make_pair(ds.tim, vtu_filename));

                    std::cout << "Saved: '" << print_next << ".vtu' || time step (min): " << std::to_string(ds.print_step/60) << " || Time elapsed (min): " << elapsed_seconds.count()/60 << std::endl;
                    logFLUXOSfile << "Saved: '" << print_next << ".vtu' || time step (min): " << std::to_string(ds.print_step/60) << " || Time elapsed (min): " << std::to_string(elapsed_seconds.count()/60) + "\n";
                    print_next = print_next + ds.print_step;
                    start = std::chrono::system_clock::now();
                } else {
                    std::cout << "Problem when saving the results: " << print_next << std::endl;
                    logFLUXOSfile << "Problem when saving the results: " << print_next;
                    return 0;
                }
            } else {
#endif // USE_TRIMESH

            // ---- Regular mesh CSV output ----
#ifdef USE_CUDA
            // Results from the GPU to the host copy
            gpu_download_output(ds, cuda_mem);
#endif
            const auto perf_o0 = std::chrono::steady_clock::now();
            outwritestatus = write_results(
                ds,
                std::round(print_next),
                elapsed_seconds);
            perf_output_s += std::chrono::duration<double>(std::chrono::steady_clock::now() - perf_o0).count();

            if(outwritestatus == true)
            {
                write_water_level_bc_balance(ds, std::round(print_next));
                if (is_root) {
                std::cout << "Saved: '" << print_next << ".txt' || time step (min): " << std::to_string(ds.print_step/60) << " || Time elapsed (min): " << elapsed_seconds.count()/60 << std::endl;
                logFLUXOSfile << "Saved: '" << print_next << ".txt' || time step (min): " << std::to_string(ds.print_step/60) << " || Time elapsed (min): " << std::to_string(elapsed_seconds.count()/60) + "\n";
                }
                print_next = print_next + ds.print_step;
                start = std::chrono::system_clock::now();

            } else
            {
                std::cout << "Problem when saving the results: " << print_next << std::endl;
                logFLUXOSfile << "Problem when saving the results: " << print_next;
                mpi_domain.abort(EXIT_FAILURE);
            }

#ifdef USE_TRIMESH
            } // end regular mesh output
#endif

         }

        // Exit loop if steady state was reached (after final output)
        if (steady_state_reached) break;

    }

    {
        const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - perf_t0).count();
        const double ncells = static_cast<double>(ds.NROWS) * static_cast<double>(ds.NCOLS_global ? ds.NCOLS_global : ds.NCOLS);
#ifdef USE_CUDA
        const double frac_local = cuda_tiles_mean_active_fraction();
#else
        const double frac_local = tiles_mean_active_fraction();
#endif
        // mean over the strips (ranks)
        const double frac_mean = mpi_domain.global_sum(frac_local) / mpi_domain.size;
        if (is_root && !use_trimesh_flag_for_perf(ds)) {
            char buf[400];
            std::snprintf(buf, sizeof(buf),
                "Performance: %llu steps | %.0f cells | wall %.2f s (output %.2f s) | %.1f Mcell-steps/s | ranks %d | active tiles %.1f%%",
                perf_steps, ncells, wall, perf_output_s,
                ncells * static_cast<double>(perf_steps) / std::max(wall - perf_output_s, 1e-9) / 1e6,
                mpi_domain.size, 100.0 * frac_mean);
            std::cout << buf << std::endl;
            logFLUXOSfile << buf << "\n";
        }
    }

    // #######################################################
    // Simulation complete
    // #######################################################

#ifdef USE_TRIMESH
    // Write PVD time series file for ParaView (triangular mesh only)
    if (use_trimesh && !tri_pvd_entries.empty()) {
        tri_write_pvd(ds.output_folder, tri_pvd_entries);
        logFLUXOSfile << "\nPVD time series file written to: " + ds.output_folder + "/fluxos_timeseries.pvd\n";
    }
#endif

    if (is_root) {
        std::cout << "-----------------------------------------------" << std::endl;
        logFLUXOSfile << "\n-----------------------------------------------" << std::endl;
        auto end_time_final = std::chrono::system_clock::now();
        std::time_t end_time_t = std::chrono::system_clock::to_time_t(end_time_final);
        std::cout << "Simulation complete (" << std::ctime(&end_time_t) << ")"  << std::endl;
        logFLUXOSfile << "Simulation complete (" << std::ctime(&end_time_t) << ")";
        logFLUXOSfile.close();
    }

#ifdef USE_CUDA
#ifdef USE_TRIMESH
    if (use_trimesh) {
        tri_cuda_mem.deallocate();
    } else {
#endif
        cuda_mem.deallocate();
#ifdef USE_TRIMESH
    }
#endif
#endif

#ifdef USE_MPI
#ifdef USE_TRIMESH
    if (use_trimesh) {
        tri_mpi_domain.finalize();
    }
#endif
    // Finalize MPI
    MPI_Finalize();
#endif

    return 0;
}

