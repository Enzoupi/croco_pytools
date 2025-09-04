
from Modules.aforc_utils import *

import numpy as np
import xarray as xr
from datetime import datetime, timedelta
from dateutil.relativedelta import relativedelta
import glob as glob
import Modules.readers as readers
from Modules.crocogrid import CrocoGrid
from Modules.crocoibc import CrocoIBC
from Modules.input_class import InputData
from Modules.interp_tools import interp_horiz, interp_horiz_var3D
import Modules.sigmagrid_tools as sig_tools
import Modules.Cgrid_transformation_tools as grd_tools
import time
import copy
import gc
import psutil
import os
import pylab as plt
import matplotlib.pyplot as pltt


import sys
sys.path.append("./Modules")
from readers import lookvar, aforc_class, create_class


def create_aforc(config):

    start_time = time.time()

    # Read chosen atmospheric reader dictionnary
    print("  Read data type " + config["inputs"]["data_origin"])
    variables = create_class(lookvar("ATM",config["inputs"]["data_origin"],config_file = "readers_atm.jsonc"),config["inputs"]["multi_files"])

    # Read croco grid
    # croco_grd = CrocoGrid()
    # croco_grd.read(config["grid"]["croco_grd"])
    croco_grd = read_croco_grd(config)

    # If drowning or extrapolation sst key activated, will take the land/sea mask
    if config["options"]["extrapolation_sst"] or config["options"]["drowning"]:
        land_mask = find_land_mask(config, variables)
    else:
        land_mask = None
    
    # Get the current directory
    os.makedirs(config["outputs"]["output_dir"],exist_ok=True)
        
    # -----------------------------------
    # LOOP ON YEARS AND MONTHS
    # -----------------------------------
    # Initialisation :
    regridder_conservative = None ; regridder_scalar_rho = None ; regridder_scalar_u = None ; regridder_scalar_v = None
    
    start_date = plt.datetime.datetime(config["date_computation"]["Ystart"],config["date_computation"]["Mstart"],1,0)
    end_date = plt.datetime.datetime(config["date_computation"]["Yend"],config["date_computation"]["Mend"],1,0)
    
    current = start_date
    while current <= end_date:
        
        print('\n-----------------------------------')
        print(' Processing Year %s - Month %02i' %(current.year,current.month))
        print('-----------------------------------')
        
        prev_date, next_date, pathin_prev, pathin_next, data_interp = prev_next_month(config, current)

        # Find the path of data (subfolders in years and months or not)
        pathin = find_type_path(config["inputs"]["input_dir"],current.year,current.month)
        
        # Remove index grib files if necessary
        remove_grb_indx(pathin)

        # Flag not to read files more than once if they are not multi_files
        # If multi_files, will remains True
        flag_frst = True
        
        # -----------------------------------
        # LOOP ON VARIABLES
        # -----------------------------------
        for var in variables.raw_name: 
            if (var == 'msl' and not config["options"]["READ_PATM"]) or var == 'lon' or var == 'lat' or var == 'dswrf' or var == 'sst':
                continue
            else:
                print('  -- Variable being processed : ' + var.upper() + ' --')
                
            # -----------------------------------
            # IF MULTI_FILES OR FIRST VARIABLE :
            # ----------------------------------- 
            if flag_frst is True:
                # -----------------------------------
                # READ THE DATA
                # -----------------------------------
                dataxr = read_data(config, current, variables, var, pathin, prev_date, next_date, pathin_prev, pathin_next)
                if dataxr is None: 
                    print('... NO DATA FOR THIS VARIABLE...')
                    continue
                
                if not config["inputs"]["multi_files"]: flag_frst = False
                
                # RENAME LON/LAT DIMENSION
                dataxr = rename_dim(dataxr,variables)
            
                # DROP DIMENSIONS
                dataxr = drop_dim(dataxr,variables,var)
            
                # LONGITUDE CONVENTION
                dataxr = lon_convention(dataxr, config)
            
                # ------------------------------------
                # SELECT AREA :
                # ------------------------------------
                dataxr, land_mask = select_area(dataxr,config,variables,var,land_mask)

                # -----------------------------------------------------
                # GROUP BY MONTHS OR DAYS DEPEND ON THE WANTED OUTPUT :
                # -----------------------------------------------------
                dataxr, labels = grouped(dataxr, config)

            # -----------------------------------
            # LOOP ON GROUPS (MONTHS OR DAYS) :
            # -----------------------------------
            for i in labels:
                if config["outputs"]["output_file_format"].upper() == "DAILY":
                    print('    Processing Year %s - Month %02i - Day %02i' %(dataxr[i]['time'].dt.year[0].item(),dataxr[i]['time'].dt.month[0].item(),dataxr[i]['time'].dt.day[0].item()))
                
                # Check data consistency : 
                consistency(dataxr[i])
                
                # -----------------------------------
                # PROCESS / FORMAT THE DATA
                # -----------------------------------
                # From dataset to data array
                data = dataxr[i][variables.get_var(var)]
                
                # Process the data
                data, encoding, var = processing_data(data, dataxr, i, config, current, variables, var, land_mask)

                # -----------------------------------
                # CREATE CROCO_BULK IF NEEDED
                # -----------------------------------
                # Interpolate on croco_grid if asked
                if config["options"]["interp_crocogrd"]:     
                    # -----------------------------------
                    # WEIGHTS CALCULATIONS
                    # -----------------------------------
                    data = data.compute()
                    src_grid = dataxr[i][['lon','lat','lon_bnds', 'lat_bnds']]
                    src_grid = src_grid.rename({'lon' : 'longitude'}) ; src_grid = src_grid.rename({'lat' : 'latitude'})

                    # CONSERVATIVE INTERPOLATION
                    if (var == 'tp' or var == 'ssr' or var == 'strd') and regridder_conservative is None:
                        regridder_conservative = weights_calculation('conservative', croco_grd[["lon_rho", "lat_rho", "mask_rho"]], src_grid, 'lon_rho', 'lat_rho', 'mask_rho')
                               
                    # BILINEAR INTERPOLATION
                    elif var == 'u10m' and regridder_scalar_u is None:
                        regridder_scalar_u = weights_calculation('bilinear',  croco_grd[["lon_u", "lat_u", "mask_u"]], src_grid, 'lon_u', 'lat_u', 'mask_u')
                        
                    elif var == 'v10m' and regridder_scalar_v is None:
                        regridder_scalar_v = weights_calculation('bilinear',  croco_grd[["lon_v", "lat_v", "mask_v"]], src_grid, 'lon_v', 'lat_v', 'mask_v')
                        
                    elif regridder_scalar_rho is None:
                        regridder_scalar_rho = weights_calculation('bilinear', croco_grd[["lon_rho", "lat_rho", "mask_rho"]], src_grid, 'lon_rho', 'lat_rho', 'mask_rho')
                        
                    # -----------------------------------
                    # INTERPOLATION
                    # -----------------------------------
                    if var == 'tp' or var == 'ssr' or var == 'strd':
                        data = regridder_conservative.regrid(data, skipna=True, na_thres=1).astype("f")
                    elif var == 'u10m':
                        data = regridder_scalar_u.regrid(data, skipna=True, na_thres=1).astype("f")
                    elif var == 'v10m':
                        data = regridder_scalar_v.regrid(data, skipna=True, na_thres=1).astype("f")
                    else:
                        data = regridder_scalar_rho.regrid(data, skipna=True, na_thres=1).astype("f")
                        

                    # -----------------------------------
                    # SAVE IN DATASET
                    # -----------------------------------
                    data_interp, data = merge_var_bulk(data,dataxr[i],data_interp,current)
                    
                # -----------------------------------
                # SAVE IN NETCDF
                # -----------------------------------
                else:
                    filename_out = output_name(data,config["outputs"]["output_dir"],current.year,current.month,config["outputs"]["output_file_format"],interp_crocogrd=False)
                    create_netcdf(data,filename_out,encoding,config["options"]["interp_crocogrd"])

                print('... DONE')
            
        # -----------------------------------
        # SAVE IN NETCDF - CROCO_BULK
        # -----------------------------------
        if config["options"]["interp_crocogrd"]:
                data_interp,encoding = atm2blk(data_interp,config["options"]["bulk_lw"])
                filename_out = output_name(data,config["outputs"]["output_dir"],current.year,current.month,config["outputs"]["output_file_format"],interp_crocogrd=True)
                create_netcdf(data_interp,filename_out,encoding,config["options"]["interp_crocogrd"])
            
        # Will go on next month :
        # -----------------------
        current += relativedelta(months=1)
            
    end_time = time.time()
    time_taken = end_time - start_time
    print("Computation time:", time_taken, "sec")
            




