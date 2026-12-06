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

#include <limits>
#include <armadillo>
#include <memory> 
#include <iostream>
#include <string>

#include "read_functions.h"
#include <cstdlib>
#include "common.h"

bool read_modset(
    GlobVar& ds, 
    const std::string& filename, 
    double *ks_input,
    std::ofstream& logFLUXOSfile)
{
    
    std::string str, msg;
    bool errflag = false;
    
    try{

        // Compulsory data
        ds.dem_file = ds.master_MODSET["DEM_FILE"];
        ds.sim_start_time = ds.master_MODSET["SIM_DATETIME_START"];
        ds.restart_opt = ds.master_MODSET["RESTART"];
        ds.output_folder = ds.master_MODSET["OUTPUT"]["OUTPUT_FOLDER"];
        ds.print_step = ds.master_MODSET["OUTPUT"]["PRINT_STEP"];
        ds.h_min_print = ds.master_MODSET["OUTPUT"]["H_MIN_TO_PRINT"];
        *ks_input = ds.master_MODSET["ROUGNESS_HEIGHT"];

        // Optional Manning bed friction (regular mesh). Absent or 0 = off.
        auto exist_manning = ds.master_MODSET.find("MANNING_N");
        if (exist_manning != ds.master_MODSET.end()) {
            if (!exist_manning->is_number()) {
                msg = "MANNING_N must be a number (s m^-1/3), e.g. 0.035";
                std::cout << msg << std::endl;
                logFLUXOSfile << msg + "\n";
                return true;
            }
            ds.manning_n = exist_manning->get<double>();
            if (!(ds.manning_n >= 0.0) || ds.manning_n > 1.0) {
                msg = "MANNING_N must be between 0 and 1 (got " + std::to_string(ds.manning_n) + ")";
                std::cout << msg << std::endl;
                logFLUXOSfile << msg + "\n";
                return true;
            }
            logFLUXOSfile << "Manning n (regular mesh bed friction) = " + std::to_string(ds.manning_n) + "\n";
        }

        ///////////////
        // Modules
        ///////////////
        
        // ADE transport
        ds.ade_solver = ds.master_MODSET["EXTERNAL_MODULES"]["ADE_TRANSPORT"]["STATUS"];
        if (ds.ade_solver == true){
            ds.D_coef = ds.master_MODSET["EXTERNAL_MODULES"]["ADE_TRANSPORT"]["D_COEF"];
        }

        // Mesh type (regular or triangular)
        auto exist_mesh_type = ds.master_MODSET.find("MESH_TYPE");
        if (exist_mesh_type != ds.master_MODSET.end()) {
            ds.mesh_type = ds.master_MODSET["MESH_TYPE"];
        }
        // Courant number. The regular-mesh scheme is unsplit 2-D and explicit:
        // with the per-direction dt = CFL dx / (|u| + c) it needs CFL <= 0.5
        // (the two directional Courant numbers add up). The legacy value 1
        // produced grid-scale oscillations next to bed steps such as channel
        // banks. The triangular mesh keeps its own default of 1.
        {
            ds.cfl = (ds.mesh_type == "triangular") ? 1.0 : 0.5;
            auto exist_cfl = ds.master_MODSET.find("COURANT_NUMBER");
            if (exist_cfl != ds.master_MODSET.end()) {
                if (!exist_cfl->is_number() || exist_cfl->get<double>() <= 0.0
                    || exist_cfl->get<double>() > 1.0) {
                    msg = "COURANT_NUMBER must be a number in (0, 1]";
                    std::cout << msg << std::endl;
                    logFLUXOSfile << msg + "\n";
                    return true;
                }
                ds.cfl = exist_cfl->get<double>();
            }
            logFLUXOSfile << "Courant number = " + std::to_string(ds.cfl) + "\n";
        }
        if (ds.manning_n > 0.0 && ds.mesh_type == "triangular") {
            msg = "MANNING_N applies to the regular mesh only; the triangular mesh "
                  "uses ROUGNESS_HEIGHT as its Manning n. Remove MANNING_N or set MESH_TYPE regular.";
            std::cout << msg << std::endl;
            logFLUXOSfile << msg + "\n";
            return true;
        }

#ifdef USE_TRIMESH
        // Triangular mesh settings
        if (ds.mesh_type == "triangular") {
            auto exist_mesh_file = ds.master_MODSET.find("MESH_FILE");
            if (exist_mesh_file != ds.master_MODSET.end()) {
                ds.mesh_file = ds.master_MODSET["MESH_FILE"];
            } else {
                msg = "MESH_FILE must be provided when MESH_TYPE is 'triangular'";
                errflag = true;
                std::cout << msg << std::endl;
                logFLUXOSfile << msg + "\n";
                return errflag;
            }

            auto exist_mesh_format = ds.master_MODSET.find("MESH_FORMAT");
            if (exist_mesh_format != ds.master_MODSET.end()) {
                ds.mesh_format = ds.master_MODSET["MESH_FORMAT"];
            } else {
                ds.mesh_format = "gmsh";  // default
            }

            auto exist_bc = ds.master_MODSET.find("BOUNDARY_CONDITIONS");
            if (exist_bc != ds.master_MODSET.end()) {
                ds.boundary_conditions_json = ds.master_MODSET["BOUNDARY_CONDITIONS"];
            }

            logFLUXOSfile << "Mesh type: triangular\n";
            logFLUXOSfile << "Mesh file: " + ds.mesh_file + "\n";
            logFLUXOSfile << "Mesh format: " + ds.mesh_format + "\n";
        } else {
            logFLUXOSfile << "Mesh type: regular (Cartesian)\n";
        }
#endif

        // Forcing
        // Only requires one of these forcing files to be provided
        auto exist_meteo = ds.master_MODSET.find("METEO_FILE");
        auto exist_inflow = ds.master_MODSET.find("INFLOW_FILE");

        if (exist_meteo != ds.master_MODSET.end() || 
            exist_inflow != ds.master_MODSET.end()){

            if (exist_meteo != ds.master_MODSET.end())
                ds.meteo_file = ds.master_MODSET["METEO_FILE"];

            if (exist_inflow != ds.master_MODSET.end()){

                ds.inflow_file = ds.master_MODSET["INFLOW_FILE"]["FILENAME"];

                ds.inflow_ycoord = ds.master_MODSET["INFLOW_FILE"]["DISCHARGE_LOCATION"]["Y_COORDINATE"];
                ds.inflow_xcoord = ds.master_MODSET["INFLOW_FILE"]["DISCHARGE_LOCATION"]["X_COORDINATE"];

            }
            
            msg = "Successful loading of master input file: " + filename;
        }
        else{
            msg = "METEO_FILE or INFLOW_FILE must be provided in master file: " + filename;
            errflag = true;
        }               

    }catch(json::type_error& e){ 

        msg = "PROBLEM loading of master input file: " + filename;
        errflag = true;

    }

    std::cout << msg  << std::endl;
    logFLUXOSfile << msg + "\n";

    return errflag;
    
}

bool read_geo(
    GlobVar& ds,
    double ks_input,
    std::ofstream& logFLUXOSfile)
{
    int icol,irow,n;  
    float zbp,zbp_corr,zbn,zbs,zbe,zbw,temp_float;
    arma::mat filedata; 
    std::string msg, temp_str;
    bool errflag = false;

    arma::mat zb_raw; 
    zb_raw = arma::zeros<arma::mat>(ds.MROWS,ds.MCOLS);

    std::string line; //this will contain the data read from the file
    std::ifstream myfile (ds.dem_file); //opening the file.
    std::stringstream str_strm;

    getline (myfile,line); // NCOLS
    getline (myfile,line); // NROWS
    getline (myfile,line); // XLLCORNER
    (ds.XLLCORNER) = getFloatNumberFromString(line);
    getline (myfile,line); // YLLCORNER
    (ds.YLLCORNER) = getFloatNumberFromString(line);
    getline (myfile,line); // CELLSIZE
    (ds.dxy) =  getFloatNumberFromString(line);   // real: sub-metre grids allowed
    getline (myfile,line); // NODATA_VALUE
    (ds.NODATA_VALUE) =  getIntNumberFromString(line);


    // Read DEM from file and store in ds.zb
    if (myfile.is_open()) //if the file is open
    {
        // Fast tokenizer (strtof straight to float, as the former
        // stringstream >> float): large street-scale DEMs have 1e8 values.
        irow = ds.NROWS;
        while (std::getline(myfile, line))
        {
            if (irow < 1) break;
            const char* c = line.c_str();
            icol = 1;
            while (*c) {
                while (*c == ' ' || *c == '\t' || *c == '\r' || *c == ',') c++;
                if (!*c) break;
                char* end = nullptr;
                temp_float = std::strtof(c, &end);
                if (end != c) {
                    if (icol <= (int)ds.NCOLS) zb_raw.at(irow,icol) = temp_float;
                    c = end;
                } else {
                    while (*c && *c != ' ' && *c != '\t') c++;   // not a number
                }
                icol++;
            }
            if (icol > 1) irow--;
        }
        myfile.close(); //closing the file
        msg = "Successful loading of DEM file: " + ds.dem_file;
    } else{
        msg = "PROBLEM loading of DEM file: " + ds.dem_file;    
        errflag = true;   
    } 
    std::cout << msg << std::endl;
    logFLUXOSfile << msg + "\n" ;


    // Neumann condition for outer and NODATA_VALUE cells
    for(icol=1;icol<=ds.NCOLS;icol++)
    {
        for(irow=1;irow<=ds.NROWS;irow++)
        {   
            zbp = zb_raw.at(irow,icol);

            if (zbp == ds.NODATA_VALUE || zbp == 0.0f){ // check if NODATA_VALUE -> if yes, then it will behave as a weir
               
                zbn = zb_raw.at(irow+1,icol);
                zbs = zb_raw.at(irow-1,icol);
                zbe = zb_raw.at(irow,icol+1);
                zbw = zb_raw.at(irow,icol-1);
                zbp_corr = 0.0f;
                n = 0;
            
                (*ds.innerNeumannBCWeir).at(irow,icol) = 1.0f;
                if (zbn != ds.NODATA_VALUE && zbn != 0.0f && irow < ds.NROWS) {
                    zbp_corr += zbn;
                    n++;
                }
                if (zbs != ds.NODATA_VALUE && zbs != 0.0f && irow > 1) {
                    zbp_corr += zbs;
                    n++;
                }
                if (zbe != ds.NODATA_VALUE && zbe != 0.0f && icol < ds.NCOLS) {
                    zbp_corr += zbe;
                    n++;
                }
                if (zbw != ds.NODATA_VALUE && zbw != 0.0f && icol > 1) {
                    zbp_corr += zbw;
                    n++;
                }
                if (zbp_corr == 0.0f) {
                    zbp_corr = zbp;
                }else
                {
                    zbp_corr /= n;
                }
                
            }else
            {
                (*ds.innerNeumannBCWeir).at(irow,icol) = 0.0f;
                zbp_corr = std::fabs(zbp);
            }
            //zb_raw.at(irow,icol) = zbp_corr;
            (*ds.zb).at(irow,icol) = zbp_corr;  // For now -99999 is set as 99999 to act like a wall using abs
            //(*ds.z).at(irow,icol) = zbp_corr;
            (*ds.ks).at(irow,icol) = ks_input; 
        }
    }

    // Determine discharge row and col (0 = coord unset)
    if (ds.inflow_ycoord != 0 || ds.inflow_xcoord != 0){
        ds.inflow_nrow = std::round(ds.inflow_ycoord - ds.YLLCORNER)/ds.dxy;
        ds.inflow_ncol = std::round(ds.inflow_xcoord - ds.XLLCORNER)/ds.dxy;
    }

    return errflag;

}

// Forcing series (METEO_FILE / INFLOW_FILE) as a table sized from the file:
// one row per data line (the header line is dropped), at least the 3 columns
// time, value, concentration, plus one closing row {+inf, 0, 0}.
// Every lookup takes the first row whose time is later than the model time,
// so the closing row always ends the search inside the table, and forcing past
// the end of the series is zero (as with the former zero-padded 2000-row buffer,
// which any series longer than 1999 rows overran).
std::unique_ptr<arma::Mat<float>> forcing_table(const arma::mat& file)
{
    const arma::uword n = file.n_rows > 0 ? file.n_rows - 1 : 0;
    const arma::uword nc = std::max<arma::uword>(3, file.n_cols);
    std::unique_ptr<arma::Mat<float>> t(new arma::fmat(n + 1, nc, arma::fill::zeros));
    for (arma::uword r = 0; r < n; r++)
        for (arma::uword c = 0; c < file.n_cols; c++)
            (*t)(r, c) = static_cast<float>(file(r + 1, c));
    (*t)(n, 0) = std::numeric_limits<float>::infinity();
    return t;
}

float read_meteo(
    GlobVar& ds,
    std::ofstream& logFLUXOSfile)
{
    unsigned int a; 
    unsigned int icol,irow;
    double tmeteo,vmeteo, concflow, tmeteo_bef = 0.0f;
    double tim;
    std::string msg;
    
    // Return if no METEO_FILE provided
    if (ds.meteo_file.empty()){
        tim = 0.0;
        return tim;
    }

    // reading qmelt
    ds.qmelvtotal  = 0;
    tim = 0.0;
    arma::mat filedataQ;
    bool flstatusQ =  filedataQ.load(ds.meteo_file,arma::csv_ascii);

    if(flstatusQ == true) {
        ds.meteo = forcing_table(filedataQ);
        for(a=1;a<filedataQ.n_rows;a++){ // a == 1 because the first line is the header
            tmeteo = filedataQ(a,0);  // t melt seconds
            vmeteo = filedataQ(a,1);  // value of melt
            ds.qmelvtotal += vmeteo /(1000.*3600.*24.) * (tmeteo - tmeteo_bef);  // input in mm/day
            tmeteo_bef = tmeteo;
            tim = tmeteo;
        }
       msg = "Successful loading of METEO file: " + ds.meteo_file
           + " (" + std::to_string(filedataQ.n_rows > 0 ? filedataQ.n_rows - 1 : 0) + " rows)";
    } else{
       msg = "PROBLEM loading of METEO file: " + ds.meteo_file;
    }
    std::cout << msg  << std::endl;
    logFLUXOSfile << msg + "\n";

    return tim;
}


float read_inflow(
    GlobVar& ds,
    std::ofstream& logFLUXOSfile)
{
    unsigned int a; 
    unsigned int icol,irow;
    double tinflows,vinflow, concflow, tinflows_bef = 0.0f;
    double tim;
    std::string msg;

    // Return if no METEO_FILE provided
    if (ds.inflow_file.empty()){
        tim = 0.0;
        return tim;
    }
    
    // reading inflow
    tim = 0.0;
    arma::mat filedataQ;
    bool flstatusQ =  filedataQ.load(ds.inflow_file,arma::csv_ascii);
    if(flstatusQ == true) {
        ds.inflow = forcing_table(filedataQ);
        if (filedataQ.n_rows > 1)
            tim = filedataQ(filedataQ.n_rows - 1, 0);   // last time (s)
       msg = "Successful loading of INFLOW file: " + ds.inflow_file
           + " (" + std::to_string(filedataQ.n_rows > 0 ? filedataQ.n_rows - 1 : 0) + " rows)";
    } else{
       msg = "PROBLEM loading of INFLOW file: " + ds.inflow_file;
    }
    std::cout << msg  << std::endl;
    logFLUXOSfile << msg + "\n";

    return tim;
}

// ============================================================================
// Steady-state configuration
// Reads optional STEADY_STATE section from JSON config.
// If missing or STATUS=false, steady-state detection is disabled.
// ============================================================================
void read_steady_state_config(
    const nlohmann::json& master_json,
    GlobVar& ds,
    std::ofstream& logFLUXOSfile)
{
    auto it = master_json.find("STEADY_STATE");
    if (it == master_json.end()) {
        ds.steady_state_enabled = false;
        logFLUXOSfile << "Steady-state: DISABLED (no STEADY_STATE section)\n";
        return;
    }

    const auto& ss_json = *it;

    auto status_it = ss_json.find("STATUS");
    if (status_it == ss_json.end() || !status_it->get<bool>()) {
        ds.steady_state_enabled = false;
        logFLUXOSfile << "Steady-state: DISABLED\n";
        return;
    }

    ds.steady_state_enabled = true;
    ds.steady_state_tolerance = ss_json.value("TOLERANCE", 1.0e-6);
    ds.steady_state_min_time = ss_json.value("MIN_TIME", 0.0);

    logFLUXOSfile << "Steady-state: ENABLED"
                  << " | tolerance = " << ds.steady_state_tolerance << " m"
                  << " | min_time = " << ds.steady_state_min_time << " s\n";
}