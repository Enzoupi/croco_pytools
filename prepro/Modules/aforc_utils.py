#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Aug  4 17:54:19 2025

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
sys.path.append("./Modules")
from readers import lookvar, aforc_class, create_class

from aforc_netcdf import *
from data_consistency import consistency
from aforc_transformation import *
import scipy.interpolate as itp
import pyinterp.backends.xarray

from pycroco.regrid import XYRegridder

def read_reader(config):
    variables = create_class(lookvar(config["inputs"]["data_origin"]),config["inputs"]["multi_files"])
    return variables
    
def read_croco_dict():
    with open('/Users/annelou/Documents/croco/dev_Aforc/prepro_aforc_git_topush_5_REFACTO/croco_pytools/prepro/Readers/croco_variables.json', 'r') as jf:
        croco_variables = json.load(jf)
    return croco_variables

def read_croco_grd(config):
    if config["grid"]["ownArea"] == 0:
        grid = xr.open_dataset(config["grid"]["croco_grd"])
        # lon_min,lon_max,lat_min,lat_max = grid['lon_rho'].min(),grid['lon_rho'].max(),grid['lat_rho'].min(),grid['lat_rho'].max()
        config['grid']['lon_min'], config['grid']['lon_max'] = grid['lon_rho'].min(), grid['lon_rho'].max()
        config['grid']['lat_min'], config['grid']['lat_max'] = grid['lat_rho'].min(), grid['lat_rho'].max()     
    print("-- Region considered: [lat_min=%.02f - lat_max=%.02f ; lon_min=%.02f - lon_max=%.02f]" % (config['grid']['lat_min'], config['grid']['lat_max'], config['grid']['lon_min'], config['grid']['lon_max']))
    return grid

def find_land_mask(config, variables):
    # If drowning or extrapolation sst key activated, will take the land/sea mask
    pathin = find_type_path(config["inputs"]["input_dir"],config["date_computation"]["Ystart"],config["date_computation"]["Mstart"])
    if config["inputs"]["multi_files"]: input_file = find_input(pathin,config["inputs"]["input_prefix"],\
                                                    config["date_computation"]["Ystart"],config["options"]["READ_PATM"],\
                                                    variables,config["options"]["data_with_mask"])
    else: input_file = find_input(pathin,config["inputs"]["input_prefix"],\
                        config["date_computation"]["Ystart"],config["options"]["READ_PATM"],\
                        variables)
    enginein = find_engine(input_file[0])
    land_mask = xr.open_dataset(input_file[0],engine=enginein)[variables.get_var(config["options"]["data_with_mask"])].to_masked_array()
    land_mask = ma.getmask(land_mask[0,:,:])
    return land_mask

def prev_next_month(config, current):
    # Previous and next month if interp_crocogrd (croco_bulk) : 
    prev_date = current + relativedelta(days=-1)
    next_date = current + relativedelta(months=1)
    pathin_prev = find_type_path(config["inputs"]["input_dir"],prev_date.year,prev_date.month)
    pathin_next = find_type_path(config["inputs"]["input_dir"],next_date.year,next_date.month)
    data_interp = None
    return prev_date, next_date, pathin_prev, pathin_next, data_interp

def read_data(config, current, variables, var, pathin, prev_date, next_date, pathin_prev, pathin_next):
    # If multi_files : 
    if config["inputs"]["multi_files"]:
        var_proc = var
    # If not multi_files and not already read :
    else:
        var_proc = None
    # OPEN DATA :
    dataxr = open_data(config,pathin,current,variables,var_proc,pathin_prev,prev_date,pathin_next,next_date)
    if dataxr is None: return None

    # If multi_files, some variables need other for calculation : 
    if config["inputs"]["multi_files"] and (var == 'str' or var == 'q' or var == 'uswrf'):
            var2 = ['sst', 't2m', 'dswrf'][['str','q','uswrf'].index(var)]
            dataxr2 = open_data(config,pathin,current,variables,var2,pathin_prev,prev_date,pathin_next,next_date)
            dataxr = xr.merge([dataxr,dataxr2])
    return dataxr

def open_data(config,pathin,current,variables,var_proc,pathin_prev,prev_date,pathin_next,next_date):  
    input_file = find_input(pathin,config["inputs"]["input_prefix"],current.year,current.month,config["inputs"]["multi_files"],config["options"]["READ_PATM"],variables,var_proc)
    if input_file == []:
        return None
    else:
        # Find if netcdf or grib files
        enginein = find_engine(input_file[0])
        # Open data
        dataxr = xr.open_mfdataset(input_file,combine='nested',concat_dim='time', engine=enginein, chunks={'time': 'auto',  variables.get_var('lon'): 'auto',  variables.get_var('lat'): 'auto'})
        remove_grb_indx(pathin) # Remove index grib files if necessary
        
    # If interpolate on crocogrd, need previous and next frame of the current month :
    if config["options"]["interp_crocogrd"]:
        dataxr = read_prev_next_month(dataxr,config,current,variables,var_proc,enginein,pathin_prev,prev_date,pathin_next,next_date)
    return dataxr

def read_prev_next_month(dataxr,config,current,variables,var,enginein,pathin_prev,prev_date,pathin_next,next_date):
    dtime = (dataxr.time[1]-dataxr.time[0]).values/ np.timedelta64(1, 's') # dtime in seconds
    nframe = int(dtime / (config["options"]["cumul_step"]*3600)) + 1 
    dataxr_prev = read_attached_month(dataxr,config,current,variables,var,enginein,pathin_prev,prev_date,0,-1,-nframe,None)
    remove_grb_indx(pathin_prev) # Remove index grib files if necessary
    dataxr_next = read_attached_month(dataxr,config,current,variables,var,enginein,pathin_next,next_date,-1,0,0      ,2   )
    remove_grb_indx(pathin_next) # Remove index grib files if necessary
    
    dataxr = dataxr.sel(time = (dataxr.time.dt.year == current.year) & (dataxr.time.dt.month == current.month))
    dataxr = xr.concat([dataxr_prev, dataxr, dataxr_next], dim='time')
    return dataxr

def read_attached_month(dataxr,config,current,variables,var,enginein,pathin_att,date_att,time_ind0,time_ind1,slice_ind0,slice_ind1):     
    # To know if new file need to be load
    # (Maybe loaded file contains different month)
    if dataxr.time[time_ind0].time.dt.year.values == current.year and dataxr.time[time_ind0].time.dt.month.values == current.month:
        # Attached month need to be loaded (previous or next)
        input_file_att = find_input(pathin_att,config["inputs"]["input_prefix"],date_att.year,date_att.month,config["inputs"]["multi_files"],config["options"]["READ_PATM"],variables,var)[time_ind1]
        dataxr_att = xr.open_dataset(input_file_att, engine=enginein).isel(time=slice(slice_ind0,slice_ind1), drop=False)
    else:
        # If the file already contains data from previous/next month, new files have not been loaded
        dataxr_att = dataxr.sel(time = (dataxr.time.dt.year == date_att.year) & (dataxr.time.dt.month == date_att.month)).isel(time=slice(slice_ind0,slice_ind1), drop=False)
    return dataxr_att

def rename_dim(dataxr,variables):
    # Rename dimension lon/lat :
    if variables.get_var('lon') != 'lon': 
        dataxr = dataxr.rename({variables.get_var('lon') : 'lon'})
        dataxr = dataxr.rename({variables.get_var('lat') : 'lat'})
    try:
        dataxr = dataxr.transpose('time', 'lat', 'lon', ...)
    except:
        dataxr = dataxr.transpose('time', 'y', 'x', ...)
    return dataxr

def drop_dim(dataxr,variables,var):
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
    return dataxr

def lon_convention(dataxr, config):
    # Make longitude convention consistent :
    #---------------------------------------
    if config["inputs"]["long_conv_reana"] != config["grid"]["long_conv_grd"]:
        dataxr.coords["lon"] = (dataxr.coords["lon"] + 180) % 360 - 180
        dataxr = dataxr.sortby(dataxr.lon)
        print("-- UPDATED (lon_min, lon_max) of dataxr: (%.02f, %.02f)" % \
           (dataxr.lon.min(), dataxr.lon.max()))
    return dataxr

def select_area(dataxr,config,variables,var,land_mask = None):    
    # Irregular grid (2D lon/lat) :
    if len(dataxr['lon'].dims) == 2 and len(dataxr['lat'].dims) == 2:
        irreg = 1
        if config["options"]["interp_crocogrd"]:
            try:
                dataxr.cf.bounds['longitude']
            except NameError:
                print("To interpolate atmospheric data of an irregular grid, you need to define data.cf.bounds['longitude'] // data.cf.bounds['latitude']")
                sys.exit()
    else:
        irreg = 0
            
    dimx, dimy, iy_min,iy_max,ix_min,ix_max = find_ind_to_cut(dataxr, variables, var, config, irreg)

    # Reduced dataset in lon and lat :
    sel_args = {dimy : slice(iy_min,iy_max), dimx :slice(ix_min,ix_max)}
    dataxr = dataxr.isel(**sel_args)
    
    # Reduced land_mask in lon and lat :
    if land_mask:
        land_mask = land_mask[iy_min:iy_max,ix_min:ix_max]

    return dataxr,land_mask
    

    
def find_ind_to_cut(dataxr, variables, var, config, irreg):   
    if irreg == 1:
        dimx = dataxr['lon'].dims[1] ; dimy = dataxr['lon'].dims[0]
        ix_min,ix_max,iy_latmin,iy_latmax = ind_irreg_grid(dataxr.isel(time=0),variables.get_var(var),\
                                                           config["grid"]["lon_min"],config["grid"]["lon_max"],\
                                                           config["grid"]["lat_min"],config["grid"]["lat_max"]  )
    else:
        dimx = 'lon' ; dimy = 'lat'
        ix_min = int(find_nearest(dataxr['lon'],config["grid"]["lon_min"])) ; ix_max = int(find_nearest(dataxr['lon'],config["grid"]["lon_max"]))
        iy_latmin = int(find_nearest(dataxr['lat'],config["grid"]["lat_min"])) ; iy_latmax = int(find_nearest(dataxr['lat'],config["grid"]["lat_max"]))
    
    # Latitudes from min to max :
    if iy_latmin < iy_latmax: iy_min = iy_latmin  ; iy_max = iy_latmax
    # Reversed latitudes (max to min) :
    else: iy_min = iy_latmax  ; iy_max = iy_latmin
        
    # Take margin :
    iy_min = max(iy_min - 4, 0) ; ix_min = max(ix_min - 4, 0)
    iy_max = min(iy_max + 4, len(dataxr[dimy]) ) ; ix_max = min(ix_max + 4, len(dataxr[dimx]) )
    
    return dimx, dimy, iy_min,iy_max,ix_min,ix_max
    


def grouped(dataxr, config):
    if config["options"]["interp_crocogrd"]:
        # Takes all the data but must put them under the 'group' type to maintain consistency with the others 'if' :
        dataxr = dataxr.groupby(xr.DataArray(['all'] * dataxr.sizes['time'], dims='time'))
        
    elif config["outputs"]["output_file_format"] == 'MONTHLY':
        dataxr = dataxr.groupby('time.month')

    elif config["outputs"]["output_file_format"] == 'DAILY':
        dataxr = dataxr.groupby('time.dayofyear')

    # Creation of a group index :
    labels = list(dataxr.groups.keys())
    return dataxr, labels
    


def processing_data(data, dataxr, i,config, current, variables, var, land_mask):
    # If reversed latitudes, will flip them :
    data = flip_data(data)
    
    # Remove accumulation period : 
    # Depend if the variable is flag with 'cumul' (cf aforc_reader.py),
    if variables.get_iscumul(var) == 'cumul':
        data = remove_cumul(data,config["options"]["cumul_step"])
    
    # Put data in the wanted unit : 
    data = unit_conversion(data,var,variables)
    
    # If the variable is not the final one and calculations are required : 
    # -------------------------------------------------------------------------
    # python Dictionary from JSON file
    croco_variables = read_croco_dict()
    
    # To access to strd : 
    if (var == 'str' and not config["options"]["interp_crocogrd"]) or \
        (var == 'str' and (config["options"]["interp_crocogrd"] and config["options"]["bulk_lw"])):
        data,var = str2strd(data,dataxr,i,variables,config,land_mask,croco_variables)
    
    # To access to r :
    elif var == 'q':
        data,var = q2r(data,dataxr,i,variables,croco_variables)
    
    # To access to ssr :
    elif var == 'uswrf':
        data,var = uswrf2ssr(data,dataxr,i,variables,config,croco_variables)
    
    # If the variable is already the final one : 
    else:
        if var == 'str': 
            # interp_crocogrd and not bulk_lw
            data = - data # Convention wanted by CROCO
            ''' /!\ Retour attendus, modifications prevues'''
        data = attr(data,var,variables,croco_variables)
    # -------------------------------------------------------------------------
    
    # If drowning, will extrapolate the sea data to the land data :
    if config["options"]["drowning"]:
        data = extrapolation2land(data,current,land_mask,config)
        
    # Put time in the right format :
    data = time_origin(data,config["date_computation"]["Yorig"])
    
    # Put the good metadata :
    data = metadata(data)
    
    # Put the good encoding : 
    data,encoding = missing_data(data,var)
    
    return data, encoding, var
        
def str2strd(data,dataxr,i,variables,config,land_mask,croco_variables):
    # CROCO ONLINE interpolation or croco_bulk with define BULK_LW
    sst = flip_data(dataxr[i][variables.get_var('sst')])
    sst = unit_conversion(sst,'sst',variables)
    if config["options"]["extrapolation_sst"]:
        sst = extrapolation(sst.values,sst.lon.values,sst.lat.values,land_mask,config["options"]["sst_interp"])
    else:
        sst = sst.values
    data = strd_calculation(data,sst,variables,croco_variables)
    var = 'strd'
    return data, var
    
    
def q2r(data,dataxr,i,variables,croco_variables):
    t2m = flip_data(dataxr[i][variables.get_var('t2m')])
    t2m = unit_conversion(t2m,'t2m',variables)
    data = r_calculation(data,t2m,croco_variables)
    var = 'r'
    return data, var

def uswrf2ssr(data,dataxr,i,variables,config,croco_variables):
    dswrf = flip_data(dataxr[i][variables.get_var('dswrf')])
    if variables.get_iscumul('dswrf') == 'cumul':
        dswrf = remove_cumul(dswrf,config["options"]["cumul_step"])
    dswrf = unit_conversion(dswrf,'dswrf',variables)
    data = ssr_calculation(data,dswrf,croco_variables)
    var = 'ssr'
    return data, var
    
    
def extrapolation2land(data,current,land_mask,config):
    data_extra = extrapolation(data.values,data.lon.values,data.lat.values,land_mask,config["options"]["drowning_interp"])
    if drowning_plot and current.year == Ystart and current.month == Mstart:
        extrapolation_plot(data,data_extra,land_mask,config["options"]["drowning_plot_folder"])
        
    data = xr.DataArray(data_extra, dims = data.dims, coords = data.coords, name = data.name, attrs = data.attrs) 
    return data
    
    
def weights_calculation(method, dst_grid, src_grid, lon, lat, mask):
    dst_grid = dst_grid.set_coords([lon, lat])
    regridder = XYRegridder(src_grid, dst_grid, method, dst_mask=mask)
    regridder.compute_weights()
    return regridder

    
def merge_var_bulk(data,dataxr,data_interp,current):
    if data_interp is None:
        # Keep only last frame of previous month and first of next one
        data = data.isel(time = slice(np.where(dataxr.time.dt.month == current.month)[0][0]-1, np.where(dataxr.time.dt.month == current.month)[0][-1]+2))
        data_interp = data.to_dataset(name=data.name)
        
    else:
        data = data.interp(time=data_interp.time)
        data_interp = xr.merge([data_interp, data.to_dataset(name=data.name)])
    return data_interp,data
    
    
    
    
    
    
    
    
    
    
    