#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Jul 31 13:02:43 2025

@author: annelou
"""
#--- Dependencies ---------------------------------------------------------
import xarray as xr
import pylab as plt
import numpy as np
import numpy.ma as ma
import glob as glob
import configparser
from dateutil.relativedelta import relativedelta
import json
import time
import os
import sys
sys.path.append("./Readers")
from aforc_reader import lookvar
from aforc_class import aforc_class, create_class
sys.path.append("./Modules")
from interp_tools import make_xarray
from aforc_netcdf import *
from data_consistency import consistency
from aforc_transformation import *
import scipy.interpolate as itp
import pyinterp.backends.xarray

from pycroco.regrid import XYRegridder

# *****************************************************************************
#                         READ NAMELIST - USER CHOICES
# *****************************************************************************
if len(sys.argv) < 2:
    print("Usage : python make_aforc.py <namelist_aforc.ini>")
    sys.exit(1)
    
ini_file = sys.argv[1]

config = configparser.ConfigParser()
config.read(ini_file)

# -----------------------------------------------------------------------------
#                                 INPUTS
# -----------------------------------------------------------------------------
data_origin     = config['inputs']['data_origin'    ]
input_dir       = config['inputs']['input_dir'      ]
input_prefix    = config['inputs']['input_prefix'   ]
long_conv_reana = config['inputs']['long_conv_reana']
multi_files     = config.getboolean('inputs', 'multi_files')

# -----------------------------------------------------------------------------
#                                OUTPUTS
# -----------------------------------------------------------------------------
output_dir         = config['outputs']['output_dir'        ]
output_file_format = config['outputs']['output_file_format']

# -----------------------------------------------------------------------------
#                                 GRID
# -----------------------------------------------------------------------------
ownArea = int(config['grid']['ownArea'])

if ownArea == 0:
    croco_grd = config['grid']['croco_grd']
else:
    lon_min, lon_max = int(config['grid']['lon_min']), int(config['grid']['lon_max'])
    lat_min, lat_max = int(config['grid']['lat_min']), int(config['grid']['lat_max'])
    
long_conv_grd = config['grid']['long_conv_grd']

# -----------------------------------------------------------------------------
#                             DATES TO COMPUTE
# -----------------------------------------------------------------------------
Yorig          = int(config['date_computation']['Yorig' ])
Ystart, Mstart = int(config['date_computation']['Ystart']), int(config['date_computation']['Mstart'])
Yend  , Mend   = int(config['date_computation']['Yend'  ]), int(config['date_computation']['Mend'  ])

# -----------------------------------------------------------------------------
#                                 OPTIONS
# -----------------------------------------------------------------------------
# croco_bulk
interp_crocogrd   = config.getboolean('options','interp_crocogrd')
bulk_lw           = config.getboolean('options','bulk_lw'        )
# cumulative variable
cumul_step        = int(config['options']['cumul_step'          ])
# atmospheric pressure
READ_PATM         = config.getboolean('options','READ_PATM'      )
# extrapolation of SST on land
extrapolation_sst = config.getboolean('options','extrapolation_sst')
if extrapolation_sst: 
    data_with_mask = 'sst'
    sst_interp     = 'nearest' # 'nearest' or 'cloughtocher' (= cubic, not recommended)
# drowning
drowning = config.getboolean('options','drowning')
if drowning:
    data_with_mask  = config['options']['data_with_mask'      ]
    drowning_interp = 'nearest' # 'nearest' or 'cloughtocher' (= cubic, not recommended)
    drowning_plot   = config.getboolean('options','drowning_plot')
    if drowning_plot:
        drowning_plot_folder = config['options']['drowning_plot_folder']

# *****************************************************************************
#                    E N D      READ NAMELIST - USER CHOICES
# *****************************************************************************

# -------------------------------------------------
# Read variables
# -------------------------------------------------
variables = create_class(lookvar(data_origin),multi_files)

# -------------------------------------------------
# Setting processed output directory
# -------------------------------------------------
# Get the current directory
os.makedirs(output_dir,exist_ok=True)

# -------------------------------------------------
# python Dictionary from JSON file
# -------------------------------------------------
with open('./Readers/croco_variables.json', 'r') as jf:
    croco_variables = json.load(jf)

# -------------------------------------------------
# Read croco grid to find emprise
# -------------------------------------------------
if ownArea == 0:
    grid = xr.open_dataset(croco_grd)
    lon_min,lon_max,lat_min,lat_max = grid['lon_rho'].min(),grid['lon_rho'].max(),grid['lat_rho'].min(),grid['lat_rho'].max()
    print("-- Region considered: [lat_min=%.02f - lat_max=%.02f ; lon_min=%.02f - lon_max=%.02f]" % (lat_min, lat_max, lon_min, lon_max))

# *****************************************************************************
#                                MAIN FUNCTION
# *****************************************************************************
start_time = time.time() 
    
if __name__ == "__main__":
# -----------------------------------
# IF DROWNING, WILL EXTRACT THE MASK
# -----------------------------------
    if extrapolation_sst or drowning:
        pathin = find_type_path(input_dir,Ystart,Mstart)
        if multi_files: input_file = find_input(pathin,input_prefix,Ystart,Mstart,multi_files,READ_PATM,variables,data_with_mask)
        else: input_file = find_input(pathin,input_prefix,Ystart,Mstart,multi_files,READ_PATM,variables)
        enginein = find_engine(input_file[0])
        land_mask = xr.open_dataset(input_file[0],engine=enginein)[variables.get_var(data_with_mask)].to_masked_array()
        land_mask = ma.getmask(land_mask[0,:,:])

# -----------------------------------
# LOOP ON YEARS AND MONTHS
# -----------------------------------
    regridder_conservative = None ; regridder_scalar_rho = None ; regridder_scalar_u = None ; regridder_scalar_v = None
    
    start_date = plt.datetime.datetime(Ystart,Mstart,1,0)
    end_date = plt.datetime.datetime(Yend,Mend,1,0)
    
    current = start_date
    while current <= end_date:
        
        print('\n-----------------------------------')
        print(' Processing Year %s - Month %02i' %(current.year,current.month))
        print('-----------------------------------')
        
        if interp_crocogrd:
            # Previous and next month if interp_crocogrd (croco_bulk) : 
            dataxr_prev = [] ; dataxr_next = []
            prev_date = current + relativedelta(days=-1)
            next_date = current + relativedelta(months=1)
            pathin_prev = find_type_path(input_dir,prev_date.year,prev_date.month)
            pathin_next = find_type_path(input_dir,next_date.year,next_date.month)
            
            data_interp = None
            
        # Find the path of data (subfolders in years and months or not)
        pathin = find_type_path(input_dir,current.year,current.month)
        
        # Remove index grib files if necessary
        remove_grb_indx(pathin)

        # Flag not to read files more than once if they are not multi_files
        # If multi_files, will remains True
        flag_frst = True
        
# -----------------------------------
# LOOP ON VARIABLES
# -----------------------------------
        for var in variables.raw_name: 
            if var == 'msl' and not READ_PATM:
                continue
            elif var == 'lon' or var == 'lat' or var == 'dswrf' or var == 'sst':
                continue

            print('  -- Variable being processed : ' + var.upper() + ' --')
# -----------------------------------
# READ THE DATA
# -----------------------------------

# If multi_files : 
# ----------------
            if multi_files:
                # Find file names :
                input_file = find_input(pathin,input_prefix,current.year,current.month,multi_files,READ_PATM,variables,var)
                
                if input_file==[]:
                    continue
                else:
                    # Find if netcdf or grib files
                    enginein = find_engine(input_file[0])
                    # Open data
                    dataxr = xr.open_mfdataset(input_file,combine='nested',concat_dim='time', engine=enginein, chunks={'time': 'auto',  variables.get_var('lon'): 'auto',  variables.get_var('lat'): 'auto'})
                    
                    if interp_crocogrd:
                        dtime = (dataxr.time[1]-dataxr.time[0]).values/ np.timedelta64(1, 's') # dtime in seconds
                        nframe = int(dtime / (cumul_step*3600)) + 1 
                        # To know if new file need to be load
                        # (Maybe loaded file contains different month)
                        if dataxr.time[0].time.dt.year.values == current.year and dataxr.time[0].time.dt.month.values == current.month:
                            # Previous month need to be loaded
                            input_file_prev = find_input(pathin_prev,input_prefix,prev_date.year,prev_date.month,multi_files,READ_PATM,variables,var)[-1]
                            dataxr_prev = xr.open_dataset(input_file_prev, engine=enginein).isel(time=slice(-nframe,None), drop=False)
                        else:
                            # If the file already contains data from previous/next month, new files have not been loaded
                            dataxr_prev = dataxr.sel(time = (dataxr.time.dt.year == prev_date.year) & (dataxr.time.dt.month == prev_date.month)).isel(time=slice(-nframe,None), drop=False)

                        if dataxr.time[-1].time.dt.year.values == current.year and dataxr.time[-1].time.dt.month.values == current.month:
                            # Next month need to be loaded
                            input_file_next = find_input(pathin_next,input_prefix,next_date.year,next_date.month,multi_files,READ_PATM,variables,var)[0]
                            dataxr_next = xr.open_dataset(input_file_next, engine=enginein).isel(time=slice(0,2), drop=False)
                        else:
                            # If the file already contains data from previous/next month, new files have not been loaded
                            dataxr_next = dataxr.sel(time = (dataxr.time.dt.year == next_date.year) & (dataxr.time.dt.month == next_date.month)).isel(time=slice(0,2), drop=False)
                         
                # Some variables need other for calculation :
                if var == 'str' or var == 'q' or var == 'uswrf':  
                    # Remove index grib files if necessary
                    if enginein == 'cfgrib': remove_grb_indx(pathin)
                    # Find the needeed variable :
                    var2 = ['sst', 't2m', 'dswrf'][['str','q','uswrf'].index(var)]
                    input_file = find_input(pathin,input_prefix,current.year,current.month,multi_files,READ_PATM,variables,var2)
                        
                    # Merge data in the same Dataset
                    dataxr = xr.merge([dataxr,xr.open_mfdataset(input_file,combine='nested',concat_dim='time', engine=enginein, chunks={'time': 'auto',  variables.get_var('lon'): 'auto',  variables.get_var('lat'): 'auto'})])    

                    if interp_crocogrd:
                        if dataxr_prev != []:
                            input_file_prev = find_input(pathin_prev,input_prefix,prev_date.year,prev_date.month,multi_files,READ_PATM,variables,var2)[-1]
                            dataxr_prev = xr.merge([dataxr_prev,xr.open_dataset(input_file_prev, engine=enginein )]).isel(time=slice(-nframe,None), drop=False)
                        else:
                            # If the file already contains data from previous/next month, new files have not been loaded
                            dataxr_prev = dataxr.sel(time = (dataxr.time.dt.year == prev_date.year) & (dataxr.time.dt.month == prev_date.month)).isel(time=slice(-nframe,None), drop=False)

                        if dataxr_next != []:
                            input_file_next = find_input(pathin_next,input_prefix,next_date.year,next_date.month,multi_files,READ_PATM,variables,var2)[0]
                            dataxr_next = xr.merge([dataxr_next,xr.open_dataset(input_file_next, engine=enginein )]).isel(time=slice(0,2), drop=False)
                        else:
                            # If the file already contains data from previous/next month, new files have not been loaded
                            dataxr_next = dataxr.sel(time = (dataxr.time.dt.year == next_date.year) & (dataxr.time.dt.month == next_date.month)).isel(time=slice(0,2), drop=False)

# If not multi_files and not already read :
# -----------------------------------------
            elif flag_frst==True: 
                # Find file names :
                input_file = find_input(pathin,input_prefix,current.year,current.month,multi_files,READ_PATM,variables)
                
                # Find if netcdf or grib files
                enginein = find_engine(input_file[0])
                # Open data
                dataxr = xr.open_mfdataset(input_file,combine='nested',concat_dim='time', engine=enginein, chunks={'time': 'auto',  variables.get_var('lon'): 'auto',  variables.get_var('lat'): 'auto'})
                
                if interp_crocogrd:
                    dtime = (dataxr.time[1]-dataxr.time[0]).values/ np.timedelta64(1, 's') # dtime in seconds
                    nframe = int((cumul_step*3600)/dtime) + 1
                    # To know if new file need to be load
                    # (Maybe loaded file contains different month)
                    if dataxr.time[0].time.dt.year.values == current.year and dataxr.time[0].time.dt.month.values == current.month:
                        # Previous month need to be loaded
                        input_file_prev = find_input(pathin_prev,input_prefix,prev_date.year,prev_date.month,multi_files,READ_PATM,variables)[-1]
                        dataxr_prev = xr.open_dataset(input_file_prev, engine=enginein).isel(time=slice(-nframe,None), drop=False)
                    else:
                        # If the file already contains data from previous/next month, new files have not been loaded
                        dataxr_prev = dataxr.sel(time = (dataxr.time.dt.year == prev_date.year) & (dataxr.time.dt.month == prev_date.month)).isel(time=slice(-nframe,None), drop=False)

                    if dataxr.time[-1].time.dt.year.values == current.year and dataxr.time[-1].time.dt.month.values == current.month:
                        # Next month need to be loaded
                        input_file_next = find_input(pathin_next,input_prefix,next_date.year,next_date.month,multi_files,READ_PATM,variables)[0]
                        dataxr_next = xr.open_dataset(input_file_next, engine=enginein).isel(time=slice(0,2), drop=False)
                    else:
                        # If the file already contains data from previous/next month, new files have not been loaded
                        dataxr_next = dataxr.sel(time = (dataxr.time.dt.year == next_date.year) & (dataxr.time.dt.month == next_date.month)).isel(time=slice(0,2), drop=False)
                        
            # Remove index grib files if necessary
            if enginein == 'cfgrib': remove_grb_indx(pathin)
            
# -----------------------------------
# IF MULTI_FILES OR FIRST VARIABLE :
# -----------------------------------       
            if flag_frst==True:
                if not multi_files:
                    flag_frst = False
                    
# Select time :
# -------------
                dataxr = dataxr.sel(time = (dataxr.time.dt.year == current.year) & (dataxr.time.dt.month == current.month))

                # If interp_crocogrd == True, the croco_bulk file need to contain last frame of previous month and first frame of the next
                if interp_crocogrd:
                    dataxr = xr.concat([dataxr_prev, dataxr, dataxr_next], dim='time')

# Rename dimension lon/lat :
# --------------------------
                if variables.get_var('lon') != 'lon': 
                    dataxr = dataxr.rename({variables.get_var('lon') : 'lon'})
                    dataxr = dataxr.rename({variables.get_var('lat') : 'lat'})
                try:
                    dataxr = dataxr.transpose('time', 'lat', 'lon', ...)
                except:
                    dataxr = dataxr.transpose('time', 'y', 'x', ...)

# Drop dimensions and coordinates that are not in ['time', 'lon', 'lat', 'x', 'y'] :
# ----------------------------------------------------------------------------------
                # Remove dimension with len = 1 (if any)
                dataxr = np.squeeze(dataxr)
                drop_dims = [dim for dim in dataxr[variables.get_var(var)].dims if dim not in ['time', 'lon', 'lat', 'x', 'y']]
                drop_coords = [coords for coords in dataxr.coords if coords not in ['time', 'lon', 'lat', 'x', 'y']]
                dataxr = dataxr.drop_vars(drop_coords, errors="ignore")
                isel_dim = {dim: 0 for dim in drop_dims}
                dataxr = dataxr.isel(**isel_dim)
                if drop_dims != []:
                    print("WARNING : the variable has dimension other than ['time', 'lon', 'lat', 'x', 'y'] \n ",\
                          "the index 0 has been taken :",drop_dims)

# Make longitude convention consistent :
#---------------------------------------
                if long_conv_reana != long_conv_grd:
                    dataxr.coords["lon"] = (dataxr.coords["lon"] + 180) % 360 - 180
                    dataxr = dataxr.sortby(dataxr.lon)
                    print("-- UPDATED (lon_min, lon_max) of dataxr: (%.02f, %.02f)" % \
                       (dataxr.lon.min(), dataxr.lon.max()))

# ------------------------------------
# SELECT AREA :
# ------------------------------------
                # Check if lon/lat are 1D or 2D :
                lon_dim = dataxr['lon'].dims
                lat_dim = dataxr['lat'].dims

# Irregular grid (2D lon/lat) :
# -----------------------------
                if len(lon_dim) == 2 and len(lat_dim) == 2:
                    if interp_crocogrd:
                        try:
                            dataxr.cf.bounds['longitude']
                        except NameError:
                            print("To interpolate atmospheric data of an irregular grid, you need to define data.cf.bounds['longitude'] // data.cf.bounds['latitude']")
                            sys.exit()
                    
                    irreg = 1
                    # Find lon/lat indices to cut the grid :
                    ix_min,ix_max,iy_latmin,iy_latmax = ind_irreg_grid(dataxr.isel(time=0),variables.get_var(var),lon_min,lon_max,lat_min,lat_max)
                    
                    # Latitudes from min to max :
                    if iy_latmin < iy_latmax: iy_min = iy_latmin  ; iy_max = iy_latmax
                    # Reversed latitudes (max to min) :
                    else: iy_min = iy_latmax  ; iy_max = iy_latmin

                    # Take margin :
                    iy_min -= 4 ; ix_min -= 4
                    if iy_min < 0: iy_min = 0
                    if ix_min < 0: ix_min = 0
                    iy_max += 4 ; ix_max += 4
                    if iy_max // len(dataxr[lon_dim[0]]) == 1: iy_max = len(dataxr[lon_dim[0]])
                    if ix_max // len(dataxr[lon_dim[1]]) == 1: ix_max = len(dataxr[lon_dim[1]])
                    
                    sel_args = {lon_dim[0]: slice(iy_min,iy_max),lon_dim[1]:slice(ix_min,ix_max)}
          
# Regular grid (1D lon/lat) :
# ---------------------------             
                else: 
                    irreg = 0 
                    # Find lon/lat indices to cut the grid :
                    ix_min = int(find_nearest(dataxr['lon'],lon_min))
                    ix_max = int(find_nearest(dataxr['lon'],lon_max))
                    iy_latmin = int(find_nearest(dataxr['lat'],lat_min))
                    iy_latmax = int(find_nearest(dataxr['lat'],lat_max))

                    # Latitudes from min to max :
                    if iy_latmin < iy_latmax: iy_min = iy_latmin  ; iy_max = iy_latmax
                    # Reversed latitudes (max to min) :
                    else: iy_min = iy_latmax  ; iy_max = iy_latmin

                    # Take margin :
                    iy_min -= 4 ; ix_min -= 4
                    if iy_min < 0: iy_min = 0
                    if ix_min < 0: ix_min = 0
                    iy_max += 4 ; ix_max += 4
                    if iy_max // len(dataxr['lat']) == 1: iy_max = len(dataxr['lat'])
                    if ix_max // len(dataxr['lon']) == 1: ix_max = len(dataxr['lon'])

                    # Selection :
                    sel_args = {lat_dim[0]: slice(iy_min,iy_max),lon_dim[0]:slice(ix_min,ix_max)}
                
                # Reduced dataset in lon and lat :
                dataxr_inprocess = dataxr.isel(**sel_args)
                
                # Reduced land_mask in lon and lat :
                if extrapolation_sst or drowning:
                    land_mask_cut = land_mask[iy_min:iy_max,ix_min:ix_max]

# -----------------------------------------------------
# GROUP BY MONTHS OR DAYS DEPEND ON THE WANTED OUTPUT :
# -----------------------------------------------------
                if interp_crocogrd:
                    # Takes all the data but must put them under the 'group' type to maintain consistency with the others 'if' :
                    data_grouped = dataxr_inprocess.groupby(xr.DataArray(['all'] * dataxr_inprocess.sizes['time'], dims='time'))
                    
                elif output_file_format == 'MONTHLY':
                    data_grouped = dataxr_inprocess.groupby('time.month')

                    
                elif output_file_format == 'DAILY':
                    data_grouped = dataxr_inprocess.groupby('time.dayofyear')
        
                # Creation of a group index :
                labels = list(data_grouped.groups.keys())
                index_to_label = {i: label for i, label in enumerate(labels)}

# -----------------------------------
# LOOP ON GROUPS (MONTHS OR DAYS) :
# -----------------------------------
            for ii in range(len(labels)): 
                i = index_to_label[ii]
    
                if output_file_format.upper() == "DAILY":
                    print('    Processing Year %s - Month %02i - Day %02i' %(data_grouped[i]['time'].dt.year[0].item(),data_grouped[i]['time'].dt.month[0].item(),data_grouped[i]['time'].dt.day[0].item()))
                
# Check data consistency : 
# ------------------------
                consistency(data_grouped[i])
                
# -----------------------------------
# CONVERT DATA IF NECESSARY : 
# -----------------------------------
                data = data_grouped[i][variables.get_var(var)]
                
                if interp_crocogrd:
                    # Compute the dataarray for interpolation
                    data = data.compute()
                    
                    if irreg == 1:
                        src_grid = data_grouped[i][['lon','lat','lon_bnds', 'lat_bnds']]
                        src_grid = src_grid.rename({'lon' : 'longitude'})
                        src_grid = src_grid.rename({'lat' : 'latitude'})
                    else:
                        src_grid = data_grouped[i][['lon','lat']]
                    
# Flip data : 
# -----------
                # If reversed latitudes, will flip them :
                data = flip_data(data)
                if interp_crocogrd and irreg == 0:
                    src_grid = flip_data(src_grid)
                    src_grid = src_grid.rename({'lon' : 'longitude'})
                    src_grid = src_grid.rename({'lat' : 'latitude'})

# Remove accumulation period : 
# ----------------------------
                # Depend if the variable is flag with 'cumul' (cf aforc_reader.py) :
                if variables.get_iscumul(var) == 'cumul':
                    data = remove_cumul(data,cumul_step)
                    
# Put data in the wanted unit : 
# -----------------------------
                data = unit_conversion(data,var,variables)
                
# If the variable is not the final one and calculations are required : 
# --------------------------------------------------------------------
                # To access to strd : 
                if (var == 'str' and not interp_crocogrd) or (var == 'str' and (interp_crocogrd and bulk_lw)):
                    # CROCO ONLINE interpolation or croco_bulk with undef BULK_LW (str needed)
                    sst = flip_data(data_grouped[i][variables.get_var('sst')])
                    sst = unit_conversion(sst,'sst',variables)
                    if extrapolation_sst:
                        sst = extrapolation(sst.values,sst.lon.values,sst.lat.values,land_mask_cut,sst_interp)
                    else:
                        sst = sst.values
                    data = strd_calculation(data,sst,variables,croco_variables)
                    var = 'strd'
                    
                # To access to r :
                elif var == 'q':
                    t2m = flip_data(data_grouped[i][variables.get_var('t2m')])
                    t2m = unit_conversion(t2m,'t2m',variables)
                    data = r_calculation(data,t2m,croco_variables)
                    var = 'r'
                    
                # To access to ssr :
                elif var == 'uswrf':
                    dswrf = flip_data(data_grouped[i][variables.get_var('dswrf')])
                    if variables.get_iscumul('dswrf') == 'cumul':
                        dswrf = remove_cumul(dswrf,cumul_step)
                    dswrf = unit_conversion(dswrf,'dswrf',variables)
                    data = ssr_calculation(data,dswrf,croco_variables)
                    var = 'ssr'
                    
# If the variable is the final one : 
# ----------------------------------
                else:
                    if var == 'str': 
                        # interp_crocogrd and not bulk_lw
                        data = - data # Convention wanted by CROCO
                    data = attr(data,var,variables,croco_variables)
                    
# If drowning, will extrapolate the sea data to the land data :
# -------------------------------------------------------------
                if drowning:
                    data_extra = extrapolation(data.values,data.lon.values,data.lat.values,land_mask_cut,drowning_interp)
                    
                    if drowning_plot and current.year == Ystart and current.month == Mstart:
                        extrapolation_plot(data,data_extra,land_mask_cut,drowning_plot_folder)
                        
                    data = xr.DataArray(data_extra, dims = data.dims, coords = data.coords, name = data.name, attrs = data.attrs) 
                    
# Put time in the right format :
# ------------------------------
                data = time_origin(data,Yorig)
                
# Put the good metadata :
# -----------------------
                data = metadata(data)
                
# Put the good encoding : 
# -----------------------
                data,encoding = missing_data(data,var)
                
# Interpolation on croco grid : 
# -----------------------------
                 
                if interp_crocogrd:
                    if var == 'tp' or var == 'ssr' or var == 'strd': # CONSERVATIVE INTERPOLATION
                        method = 'conservative'
                        
                        if irreg == 1:
                            if regridder_conservative is None:
                                dst_grid = grid[["lon_rho", "lat_rho", "mask_rho"]]
                                dst_grid = dst_grid.set_coords(["lon_rho", "lat_rho"])
                  
                                regridder_conservative = XYRegridder(src_grid, dst_grid, method, dst_mask="mask_rho")
                                regridder_conservative.compute_weights()
                                
                            data = regridder_conservative.regrid(data, skipna=True, na_thres=1).astype("f")
                            data_strd = data
                        else:
                            'grille reguliere, ex ERA5, no bounds'

                    else: # BILINEAR INTERPOLATION
                        method = 'bilinear'
                        
                        if var == 'u10m':
                            if regridder_scalar_u is None:
                                dst_grid = grid[["lon_u", "lat_u", "mask_u"]]
                                dst_grid = dst_grid.set_coords(["lon_u", "lat_u"])
                                regridder_scalar_u = XYRegridder(src_grid, dst_grid, method, dst_mask="mask_u")
                                regridder_scalar_u.compute_weights()
                            data = regridder_scalar_u.regrid(data, skipna=True, na_thres=1).astype("f")
                        elif var == 'v10m':
                            if regridder_scalar_v is None:
                                dst_grid = grid[["lon_v", "lat_v", "mask_v"]]
                                dst_grid = dst_grid.set_coords(["lon_v", "lat_v"])
                                regridder_scalar_v = XYRegridder(src_grid, dst_grid, method, dst_mask="mask_v")
                                regridder_scalar_v.compute_weights()
                            data = regridder_scalar_v.regrid(data, skipna=True, na_thres=1).astype("f")
                        else:
                            if regridder_scalar_rho is None:
                                dst_grid = grid[["lon_rho", "lat_rho", "mask_rho"]]
                                dst_grid = dst_grid.set_coords(["lon_rho", "lat_rho"])
                                regridder_scalar_rho = XYRegridder(src_grid, dst_grid, method, dst_mask="mask_rho")
                                regridder_scalar_rho.compute_weights()
                            data = regridder_scalar_rho.regrid(data, skipna=True, na_thres=1).astype("f")
                            data_t2m = data
                            
# ----------------------------------
# CREATE THE NETCDF :
# ----------------------------------
                if interp_crocogrd:
                    if data_interp is None:
                        # Keep only last frame of previous month and first of next one
                        data = data.isel(time = slice(dataxr_prev.sizes['time'] - 1, 1 - dataxr_next.sizes['time']))
                        data_interp = data.to_dataset(name=data.name)
                    else:
                        data = data.interp(time=data_interp.time)
                        data_interp = xr.merge([data_interp, data.to_dataset(name=data.name)])
                        
                else:
                    filename_out = output_name(data,output_dir,current.year,current.month,output_file_format,interp_crocogrd=False)
                    create_netcdf(data,filename_out,encoding,interp_crocogrd)

                print('... DONE')
                
        if interp_crocogrd:
            data_interp,encoding = atm2blk(data_interp,bulk_lw)
            filename_out = output_name(data,output_dir,current.year,current.month,output_file_format,interp_crocogrd=True)
            create_netcdf(data_interp,filename_out,encoding,interp_crocogrd)

# Will go on next month :
# -----------------------
        current += relativedelta(months=1)
        
end_time = time.time()
time_taken = end_time - start_time
print("Computation time:", time_taken, "sec")






