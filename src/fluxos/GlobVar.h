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

#ifndef GLOBVARH_INCLUDED
#define GLOBVARH_INCLUDED

#include <limits>
#include <armadillo>
#include <memory>
#include <string>
#include <vector>

#include "jnlohmann/json.hpp"
using json = nlohmann::json;

class GlobVar
{
public:
  GlobVar() {

  }
  GlobVar(size_t MROWS, size_t MCOLS) {
    this->MROWS = MROWS;
    this->MCOLS = MCOLS;

    z= std::unique_ptr<arma::Mat<double>>( new  arma::mat(MROWS,MCOLS,arma::fill::zeros));
    zb= std::unique_ptr<arma::Mat<double>>( new  arma::mat(MROWS,MCOLS,arma::fill::zeros));
    h= std::unique_ptr<arma::Mat<double>>( new  arma::mat(MROWS,MCOLS,arma::fill::zeros));
    ux= std::unique_ptr<arma::Mat<double>>( new  arma::mat(MROWS,MCOLS,arma::fill::zeros));
    uy= std::unique_ptr<arma::Mat<double>>( new  arma::mat(MROWS,MCOLS,arma::fill::zeros));
    qx= std::unique_ptr<arma::Mat<double>>( new  arma::mat(MROWS,MCOLS,arma::fill::zeros));
    qy= std::unique_ptr<arma::Mat<double>>( new  arma::mat(MROWS,MCOLS,arma::fill::zeros));
    us= std::unique_ptr<arma::Mat<double>>( new  arma::mat(MROWS,MCOLS,arma::fill::zeros));
    //sbMROWS= std::unique_ptr<arma::Mat<double>>( new  arma::mat(MROWS,MCOLS,arma::fill::zeros));
    //sbMCOLS= std::unique_ptr<arma::Mat<double>>( new  arma::mat(MROWS,MCOLS,arma::fill::zeros));
    //cfri= std::unique_ptr<arma::Mat<double>>( new  arma::mat(MROWS,MCOLS,arma::fill::zeros));
    ks= std::unique_ptr<arma::Mat<double>>( new  arma::mat(MROWS,MCOLS,arma::fill::zeros));
    
//  f_1= mass flux per unit width
//  f_2= momentum flux per unit width in x-direction
//  f_3= momentum flux per unit width in y-direction
    fe_1= std::unique_ptr<arma::Mat<double>>( new  arma::mat(MROWS,MCOLS,arma::fill::zeros));
    fe_2= std::unique_ptr<arma::Mat<double>>( new  arma::mat(MROWS,MCOLS,arma::fill::zeros));
    fe_3= std::unique_ptr<arma::Mat<double>>( new  arma::mat(MROWS,MCOLS,arma::fill::zeros));
    fn_1= std::unique_ptr<arma::Mat<double>>( new  arma::mat(MROWS,MCOLS,arma::fill::zeros));
    fn_2= std::unique_ptr<arma::Mat<double>>( new  arma::mat(MROWS,MCOLS,arma::fill::zeros));
    fn_3= std::unique_ptr<arma::Mat<double>>( new  arma::mat(MROWS,MCOLS,arma::fill::zeros));
    twetimetracer= std::unique_ptr<arma::Mat<double>>( new  arma::mat(MROWS,MCOLS,arma::fill::zeros)); // connectivity-hours
    ldry= std::unique_ptr<arma::Mat<float>>( new  arma::fmat(MROWS,MCOLS,arma::fill::zeros));
    innerNeumannBCWeir= std::unique_ptr<arma::Mat<float>>( new  arma::fmat(MROWS,MCOLS,arma::fill::zeros));
        
    conc_SW= std::unique_ptr<std::vector<arma::Mat<double>>>( new  std::vector<arma::mat>);
    
    h0= std::unique_ptr<arma::Mat<double>>( new  arma::mat(MROWS,MCOLS,arma::fill::zeros));
    ldry_prev= std::unique_ptr<arma::Mat<float>>( new  arma::fmat(MROWS,MCOLS,arma::fill::zeros));

    // Forcing series: sized from the file by read_meteo / read_inflow
    // (forcing_table); until then one closing row {+inf, 0, 0} = no forcing.
    meteo = std::unique_ptr<arma::Mat<float>>( new  arma::fmat(1,3,arma::fill::zeros));
    inflow = std::unique_ptr<arma::Mat<float>>( new  arma::fmat(1,3,arma::fill::zeros));
    (*meteo)(0,0) = std::numeric_limits<float>::infinity();
    (*inflow)(0,0) = std::numeric_limits<float>::infinity();

    // Soil infiltration fields: allocated by allocate_soil() only when
    // SOIL_INFILTRATION is enabled (48 bytes per cell saved otherwise).
  }
  void allocate_soil() {
    if (soil_Ks) return;
    soil_infil_rate = std::unique_ptr<arma::Mat<double>>( new arma::mat(MROWS,MCOLS,arma::fill::zeros));
    soil_Ks = std::unique_ptr<arma::Mat<double>>( new arma::mat(MROWS,MCOLS,arma::fill::zeros));
    soil_f0 = std::unique_ptr<arma::Mat<double>>( new arma::mat(MROWS,MCOLS,arma::fill::zeros));
    soil_k = std::unique_ptr<arma::Mat<double>>( new arma::mat(MROWS,MCOLS,arma::fill::zeros));
    soil_wetting_time = std::unique_ptr<arma::Mat<double>>( new arma::mat(MROWS,MCOLS,arma::fill::zeros));
    soil_type = std::unique_ptr<arma::Mat<double>>( new arma::mat(MROWS,MCOLS,arma::fill::zeros));
  }
    size_t NROWS,NCOLS;
    size_t MROWS,MCOLS,
        ntim;                                       // maximum time step (seconds)
    // Cell size [m] and cell area [m2]. Real numbers: sub-metre grids
    // (street-scale DEMs) were truncated to 0 when these were integers.
    double dxy = 0.0, arbase = 0.0;

    // ---- domain decomposition (MPI / multi-GPU) --------------------------
    // A rank owns the interior columns 1..NCOLS of a strip whose first
    // column is global column col_offset + 1. Serial runs: col_offset = 0,
    // NCOLS_global = NCOLS. icol_edge_w / icol_edge_e = local column of the
    // global west / east domain edge (0 = owned by another rank).
    size_t NCOLS_global = 0;
    unsigned int col_offset = 0;
    unsigned int icol_edge_w = 1, icol_edge_e = 0;
    bool owns_inflow = true;                          // this rank holds the inflow cell
    unsigned long inflow_ncol_global = 0;             // inflow column, global index
    // stage-boundary cells, global indices (every rank; local lists derived)
    std::vector<unsigned int> wl_g_irow, wl_g_icol, wl_g_irow_in, wl_g_icol_in;
    float gacc = 9.80665,                           // gravitational acceleration 
        cfl,                                        // Courant condition
        cvdef, nuem;                                // for turbulence calc; nuem is molecular viscosity   
    std::unique_ptr<arma::Mat<double>> z,zb,h,
        ux,uy,                                        // velocities
        qx,qy,                                        // discharge at cell center: u*h [m3/s/m]
        us,                                         // shear stress velocity
        //sbMROWS,sbMCOLS,                                  // for calc of weight of water (bed slope term) (solver_wet)
        ks, //cfri                                  // Friction (Chezy model is not being used for now)
        fe_1,fe_2,fe_3,fn_1,fn_2,fn_3,twetimetracer,
        h0,basin_dem;
    // Soil infiltration fields (Horton decay model)
    std::unique_ptr<arma::Mat<double>> soil_infil_rate;
    std::unique_ptr<arma::Mat<double>> soil_Ks;
    std::unique_ptr<arma::Mat<double>> soil_f0;
    std::unique_ptr<arma::Mat<double>> soil_k;
    std::unique_ptr<arma::Mat<double>> soil_wetting_time;
    std::unique_ptr<arma::Mat<double>> soil_type;
    bool soil_infiltration_enabled = false;
    std::unique_ptr<std::vector<arma::Mat<double>>> conc_SW;
    std::unique_ptr<arma::Mat<float>> ldry,innerNeumannBCWeir,meteo,inflow,ldry_prev;   
    double hdry,                                    //minimum water depth
        dtfl,tim,                                   // timestep for flow computation
        D_coef,qmelvtotal, qmelv_inc;

    std::string output_folder, sim_start_time, dem_file,meteo_file,inflow_file,sim_purp;

    // Discharge location info (0 = coord unset)
    // X/Y are stored as signed doubles because local CRSs (Portugal TM06,
    // many European grids) put the false origin INSIDE the country, so
    // coords are negative. `unsigned long` wrapped to ~1.8e19 and the
    // inflow landed outside the grid → empty results.
    double        inflow_xcoord = 0.0, inflow_ycoord = 0.0;
    unsigned long inflow_ncol = 0, inflow_nrow = 0;

    // Triangular-mesh inflow patch: list of cells within a disk of
    // radius ~dxy around the inflow point, and their combined area.
    // We distribute Q*dt uniformly (by area) across this patch so that
    // the per-cell depth rise is bounded — otherwise a tiny river-valley
    // triangle (area ~10 m² for a 5 m edge) would swallow 15 m³/s at
    // dh/dt ~ 1.5 m/s, blowing up the solution. Populated in
    // tri_initiate, consumed by tri_add_inflow. Empty for regular mesh.
    std::vector<int>    inflow_patch_cells;
    double              inflow_patch_total_area = 0.0;

    unsigned long print_step, h_min_print; // output settings

    double NODATA_VALUE,XLLCORNER,YLLCORNER;

    json master_MODSET;

    // Modules
    bool ade_solver;

    // Restart option
    bool restart_opt;

    // Steady-state configuration
    bool steady_state_enabled = false;
    double steady_state_tolerance = 1.0e-6;  // max|Δh| threshold [m]
    double steady_state_min_time = 0.0;      // minimum sim time before checking [s]

    // Mesh type: "regular" (default) or "triangular"
    std::string mesh_type = "regular";

    // ------------------------------------------------------------------
    // Time-varying water-level (stage) boundary — regular mesh only.
    // Configured by BOUNDARY_CONDITIONS.WATER_LEVEL (see water_level_bc.h).
    // When wl_bc_enabled == false none of the other members are touched
    // and wl_bc_mask stays unallocated, so default runs are unchanged.
    // ------------------------------------------------------------------
    // Manning bed friction, regular mesh (optional modset key MANNING_N,
    // s m^-1/3). 0 = off: no bed-shear term, exactly the legacy behaviour.
    double manning_n = 0.0;

    bool wl_bc_enabled = false;
    std::string wl_bc_file;
    std::vector<double> wl_bc_t, wl_bc_level;          // series [s], [m]
    std::vector<unsigned int> wl_bc_irow, wl_bc_icol;  // BC cells
    std::vector<unsigned int> wl_bc_irow_in, wl_bc_icol_in; // interior neighbour
    std::unique_ptr<arma::Mat<float>> wl_bc_mask;      // 1 = WL BC cell
    bool wl_bc_zero_velocity = false;                  // VELOCITY: "zero"
    double wl_bc_level_now = 0.0;                      // last imposed level [m]
    double wl_bc_vol_cum = 0.0;  // net volume added by the BC [m3] (+ = into domain)
    double wl_bc_vol_in = 0.0;   // gross volume added   [m3]
    double wl_bc_vol_out = 0.0;  // gross volume removed [m3]

#ifdef USE_TRIMESH
    // Triangular mesh configuration
    std::string mesh_file;          // path to mesh file (e.g., .msh)
    std::string mesh_format;        // "gmsh" or "triangle"
    json boundary_conditions_json;  // boundary condition config from JSON
#endif

};

#endif