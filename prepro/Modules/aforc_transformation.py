#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Feb  7 14:52:10 2025

@author: annelou
"""

import pylab as plt
import numpy as np
import sys
sys.path.append("/Modules")
import scipy.interpolate as itp
import time
import datetime as dt
import xarray as xr

# -------------------------------------------------
# FUNCTIONS USED BY make_aforc.py
# -------------------------------------------------
def flip_data(data):
# The latitude of some data sources are not increasing, so the script will flip them
# ---------------------
# data : xarray.DataArray of one variable
    if len(data['lat'].dims) == 1: # Regular grid
        if data['lat'][1].values < data['lat'][0].values:
            data = data.isel(lat=slice(None,None,-1))
        else: data = data.isel(lat=slice(None,None,1))
    return data

def unit_conversion(data,var,variables):
# The script will multiply data by a factor to change the unit
# (see ../Readers/croco_variables.json to find the wanted unit)
# ---------------------
# data : xarray.DataArray of one variable
# var : name of the variable
# variables : class of variables with the name of the variable, \
# his factor of conversion to attempt the needed unity and the nomenclature of the variable file if multifile
    if variables.get_conv_cff(var) == 273.15:
        data1 = data - variables.get_conv_cff(var)
    else:
        data1 = data * variables.get_conv_cff(var)
    return data1

def extrapolation(data,lon,lat,land_mask,interp_meth):
# Extrapolate data with the nearest neighbor method
# ---------------------
# data : xarray.DataArray of one variable
# lon : longitude 1D or 2D
# lat : latitude 1D or 2D
# land_mask : 2D array of boolean
# interp_meth : interpolation method = 'nearest' or 'cloughtocher'
# /!\ cloughtocher is cubic interpolation, it could have no physical sens
    land_mask = np.tile(land_mask, (np.shape(data)[0], 1, 1))
    data[land_mask] = np.nan

    if len(np.shape(lon))<=1:
        longitude, latitude = np.meshgrid(lon,lat)
    else: 
        longitude = lon ; latitude = lat
        
    data[data==0]=np.nan
    crocolon = longitude
    Vout = np.zeros([data.shape[0],crocolon.shape[0],crocolon.shape[1]])

    for tt in range(data.shape[0]):
        igood = np.where(np.isnan(data[tt,:])==False)
        ibad  = np.where(np.isnan(data[tt,:]))

        if interp_meth == 'nearest':
            spline = itp.NearestNDInterpolator((longitude[igood].ravel(),latitude[igood].ravel()),data[tt,igood[0],igood[1]])
        elif interp_meth == 'cloughtocher':
            spline = itp.CloughTocher2DInterpolator((longitude[igood].ravel(),latitude[igood].ravel()),data[tt,igood[0],igood[1]])
        else:
            print("Bad interpolation name (for sst or drowning treatment). Try 'nearest' or 'cloughtocher'.")
            sys.exit()

        Vinfilled =np.copy(np.squeeze(data[tt,:]))
        Vinfilled[ibad] = spline(longitude[ibad[0],ibad[1]],latitude[ibad[0],ibad[1]])
        Vout[tt,:] = Vinfilled
        
    return Vout

def remove_cumul(var_cumul, cumul_step): 
    dt_hours = float((var_cumul.time[1] - var_cumul.time[0]) / np.timedelta64(1, 'h'))
    n = int(cumul_step / dt_hours)

    var_nocumul = var_cumul.copy(deep=True) * np.nan
    for i in range(0, len(var_cumul.time), n):
        block_start = i
        block_end = min(i + n, len(var_cumul.time))
        ref = var_cumul.isel(time=block_start)
        for j in range(block_start + 1, block_end):
            var_nocumul[j] = (var_cumul.isel(time=j) - ref) / dt_hours
        var_nocumul[block_start] = (var_cumul.isel(time=block_start)) / cumul_step

    return var_nocumul

def strd_calculation(str_var,sst,variables,croco_variables):
# Calculation of the surface thermal radiation downwards
# ---------------------
# str_var : surface net thermal radiation data xarray
# sst : sea surface temperature data xarray
# variables : class of variables with the name of the variable, \
# his factor of conversion to attempt the needed unity and the nomenclature of the variable file if multifile
# croco_variables : dictionary with long name and unity of the variable \
# (see ../Readers/croco_variables.json)
    emiss = 0.985 ; sigma = 5.6697e-8
    strd = str_var + emiss*sigma*sst**4
    strd.name = 'strd'.upper()
    strd.attrs = { 'units': croco_variables['strd'][1], 'long_name': croco_variables['strd'][0], 'convention': '+=dwn' }
    return strd
    
def r_calculation(q,t2m,croco_variables):
# Calculation of the relative humidity (0-1)
# ---------------------
# q : specific humidity
# t2m : temperature at 2m in Celsius
# croco_variables : dictionary with long name and unity of the variable \
# (see ../Readers/croco_variables.json)
    Pref= 1020
    ew = 6.1121*(1.0007+3.46e-6*Pref)* np.exp((17.502*(t2m))/(240.97+(t2m)))
    Qsat = 0.62197*(ew/(Pref-0.378*ew))
    r = q / Qsat
    r.name = 'r'.upper()
    r.attrs = { 'units': croco_variables['r'][1], 'long_name': croco_variables['r'][0] } 
    return r
    
def ssr_calculation(uswrf,dswrf,croco_variables):
# Calculation of surface net solar radiation
# ---------------------
# uswrf : upward long wave rad flux surface
# dswrf : downward long wave rad flux surface
# croco_variables : dictionary with long name and unity of the variable \
# (see ../Readers/croco_variables.json)
    ssr = dswrf - uswrf
    ssr.name = 'ssr'.upper()
    ssr.attrs = { 'units': croco_variables['ssr'][1], 'long_name': croco_variables['ssr'][0] }
    return ssr

def grdcroco_xesmf(grid,point,var=None):
# Change lon and lat name to be understandable by xesmf interpolation
# -----------------------
# grid : croco_grid
# point : 'rho' ; 'u' ; 'v'
    if var == None:
        grid2= grid.rename({'lon_' + point : 'lon'})
        grid2 = grid2.rename({'lat_' + point : 'lat'})
        
        grid2['lon']=grid2['lon'][0,:]
        grid2['lat']=grid2['lat'][:,0]
    else:
        delta = grid['lon_psi'][0,0] - grid['lon_rho'][0,0]
        
        if point == 'rho': # bounds are psi-points
            pt_b = 'psi'
            lon_b = np.zeros((grid['lon_psi'].shape[0]+2, grid['lon_psi'].shape[1]+2))
            lat_b = np.zeros((grid['lat_psi'].shape[0]+2, grid['lat_psi'].shape[1]+2))
            
            lon_b[1:-1, 1:-1] = grid['lon_psi'].values ; lat_b[1:-1, 1:-1] = grid['lat_psi'].values
            
            lon_b[:, 0] = grid['lon_rho'][0,0] - delta ; lon_b[ :,-1] = grid['lon_rho'][0,-1] + delta
            lon_b[0, :] = lon_b[1,:]                   ; lon_b[-1,:] = lon_b[1,:]
            
            lat_b[0, :] = grid['lat_rho'][0,0] - delta ; lat_b[-1, :] = grid['lat_rho'][-1,0] + delta
            lat_b[:, 0] = lat_b[:,1] ; lat_b[:,-1] = lat_b[:,1]
                   
        elif point == 'v': # bounds are u-points
            pt_b = 'u'
            lon_b = np.zeros((grid['lon_u'].shape[0], grid['lon_u'].shape[1]+2))
            lat_b = np.zeros((grid['lat_u'].shape[0], grid['lat_u'].shape[1]+2))
        
            lon_b[:, 1:-1] = grid['lon_u'].values ; lat_b[:, 1:-1] = grid['lat_u'].values
        
            lon_b[:, 0] = grid['lon_v'][0,0] - delta ; lon_b[:, -1] = grid['lon_v'][0,-1] + delta
            lat_b[:, 0] = lat_b[:,1]                 ; lat_b[:, -1] = lat_b[:,1]

        elif point == 'u': # bounds are v-points
            pt_b = 'v'
            lon_b = np.zeros((grid['lon_v'].shape[0]+2, grid['lon_v'].shape[1]))
            lat_b = np.zeros((grid['lat_v'].shape[0]+2, grid['lat_v'].shape[1]))
        
            lon_b[1:-1,:] = grid['lon_v'].values ; lat_b[1:-1,:] = grid['lat_v'].values
        
            lon_b[0, :] = lon_b[1,:]                 ; lon_b[-1, :] = lon_b[1,:]
            lat_b[0, :] = grid['lat_u'][0,0] - delta ; lat_b[-1, :] = grid['lat_u'][-1,0] + delta
        
        # Creation of the grid with bounders points
        eta_b = np.arange(lon_b.shape[0])  
        xi_b = np.arange(lon_b.shape[1])   

        grid2 = xr.Dataset(
            {
                var : (('eta_'+point, 'xi_'+point), grid[var].data),
                # 'lon_b': (('eta_'+pt_b, 'xi_'+pt_b), lon_b),
                # 'lat_b': (('eta_'+pt_b, 'xi_'+pt_b), lat_b),
                # 'lon': (('eta_'+point, 'xi_'+point), grid['lon_'+point].data),
                # 'lat': (('eta_'+point, 'xi_'+point), grid['lat_'+point].data),
            },
            coords={
                'lon': (('eta_'+point, 'xi_'+point), grid['lon_'+point].data),
                'lat': (('eta_'+point, 'xi_'+point), grid['lat_'+point].data),
                'eta_'+pt_b: eta_b,
                'xi_'+pt_b: xi_b,
                'eta_'+point: grid['eta_'+point].data,
                'xi_'+point: grid['xi_'+point].data
            },
            attrs=grid.attrs 
            )
        
        grid2.lon.attrs['bounds'] = 'lon_b'
        grid2.lat.attrs['bounds'] = 'lat_b'
    
    grid2.lon.attrs["standard_name"] = "longitude"
    grid2.lat.attrs["standard_name"] = "latitude"

    return grid2

# def grdcroco_xesmf(grid,point,var=None):
# # Change lon and lat name to be understandable by xesmf interpolation
# # -----------------------
# # grid : croco_grid
# # point : 'rho' ; 'u' ; 'v'
#     if var == None:
#         grid2= grid.rename({'lon_' + point : 'lon'})
#         grid2 = grid2.rename({'lat_' + point : 'lat'})
        
#         grid2['lon']=grid2['lon'][0,:]
#         grid2['lat']=grid2['lat'][:,0]
#     else:
#         delta = grid['lon_psi'][0,0] - grid['lon_rho'][0,0]
        
#         if point == 'rho': # bounds are psi-points
#             pt_b = 'psi'
#             lon_b = np.zeros((grid['lon_psi'].shape[0]+2, grid['lon_psi'].shape[1]+2))
#             lat_b = np.zeros((grid['lat_psi'].shape[0]+2, grid['lat_psi'].shape[1]+2))
            
#             lon_b[1:-1, 1:-1] = grid['lon_psi'].values ; lat_b[1:-1, 1:-1] = grid['lat_psi'].values
            
#             lon_b[:, 0] = grid['lon_rho'][0,0] - delta ; lon_b[ :,-1] = grid['lon_rho'][0,-1] + delta
#             lon_b[0, :] = lon_b[1,:]                   ; lon_b[-1,:] = lon_b[1,:]
            
#             lat_b[0, :] = grid['lat_rho'][0,0] - delta ; lat_b[-1, :] = grid['lat_rho'][-1,0] + delta
#             lat_b[:, 0] = lat_b[:,1] ; lat_b[:,-1] = lat_b[:,1]
                   
#         elif point == 'v': # bounds are u-points
#             pt_b = 'u'
#             lon_b = np.zeros((grid['lon_u'].shape[0], grid['lon_u'].shape[1]+2))
#             lat_b = np.zeros((grid['lat_u'].shape[0], grid['lat_u'].shape[1]+2))
        
#             lon_b[:, 1:-1] = grid['lon_u'].values ; lat_b[:, 1:-1] = grid['lat_u'].values
        
#             lon_b[:, 0] = grid['lon_v'][0,0] - delta ; lon_b[:, -1] = grid['lon_v'][0,-1] + delta
#             lat_b[:, 0] = lat_b[:,1]                 ; lat_b[:, -1] = lat_b[:,1]

#         elif point == 'u': # bounds are v-points
#             pt_b = 'v'
#             lon_b = np.zeros((grid['lon_v'].shape[0]+2, grid['lon_v'].shape[1]))
#             lat_b = np.zeros((grid['lat_v'].shape[0]+2, grid['lat_v'].shape[1]))
        
#             lon_b[1:-1,:] = grid['lon_v'].values ; lat_b[1:-1,:] = grid['lat_v'].values
        
#             lon_b[0, :] = lon_b[1,:]                 ; lon_b[-1, :] = lon_b[1,:]
#             lat_b[0, :] = grid['lat_u'][0,0] - delta ; lat_b[-1, :] = grid['lat_u'][-1,0] + delta
        
#         # Creation of the grid with bounders points
#         eta_b = np.arange(lon_b.shape[0])  
#         xi_b = np.arange(lon_b.shape[1])   

#         grid2 = xr.Dataset(
#             {
#                 var : (('eta_'+point, 'xi_'+point), grid[var].data),
#                 # 'lon_b': (('eta_'+pt_b, 'xi_'+pt_b), lon_b),
#                 # 'lat_b': (('eta_'+pt_b, 'xi_'+pt_b), lat_b),
#                 # 'lon': (('eta_'+point, 'xi_'+point), grid['lon_'+point].data),
#                 # 'lat': (('eta_'+point, 'xi_'+point), grid['lat_'+point].data),
#             },
#             coords={
#                 'lon': (('eta_'+point, 'xi_'+point), grid['lon_'+point].data),
#                 'lat': (('eta_'+point, 'xi_'+point), grid['lat_'+point].data),
#                 'eta_'+pt_b: eta_b,
#                 'xi_'+pt_b: xi_b,
#                 'eta_'+point: grid['eta_'+point].data,
#                 'xi_'+point: grid['xi_'+point].data
#             },
#             attrs=grid.attrs 
#             )
        
#         grid2.lon.attrs['bounds'] = 'lon_b'
#         grid2.lat.attrs['bounds'] = 'lat_b'
    
#     grid2.lon.attrs["standard_name"] = "longitude"
#     grid2.lat.attrs["standard_name"] = "latitude"

#     return grid2


# def grdatm_xesmf(grid,point,var=None):
# # Change lon and lat name to be understandable by xesmf interpolation
# # -----------------------
# # grid : croco_grid
# # point : 'rho' ; 'u' ; 'v'
#     if var == None:
#         grid2= grid.rename({'lon_' + point : 'lon'})
#         grid2 = grid2.rename({'lat_' + point : 'lat'})
        
#         grid2['lon']=grid2['lon'][0,:]
#         grid2['lat']=grid2['lat'][:,0]
#     else:
#         delta = grid['lon_psi'][0,0] - grid['lon_rho'][0,0]
        
#         if point == 'rho': # bounds are psi-points
#             pt_b = 'psi'
#             lon_b = np.zeros((grid['lon_psi'].shape[0]+2, grid['lon_psi'].shape[1]+2))
#             lat_b = np.zeros((grid['lat_psi'].shape[0]+2, grid['lat_psi'].shape[1]+2))
            
#             lon_b[1:-1, 1:-1] = grid['lon_psi'].values ; lat_b[1:-1, 1:-1] = grid['lat_psi'].values
            
#             lon_b[:, 0] = grid['lon_rho'][0,0] - delta ; lon_b[ :,-1] = grid['lon_rho'][0,-1] + delta
#             lon_b[0, :] = lon_b[1,:]                   ; lon_b[-1,:] = lon_b[1,:]
            
#             lat_b[0, :] = grid['lat_rho'][0,0] - delta ; lat_b[-1, :] = grid['lat_rho'][-1,0] + delta
#             lat_b[:, 0] = lat_b[:,1] ; lat_b[:,-1] = lat_b[:,1]
            
            
#         elif point == 'v': # bounds are u-points
#             pt_b = 'u'
#             lon_b = np.zeros((grid['lon_u'].shape[0], grid['lon_u'].shape[1]+2))
#             lat_b = np.zeros((grid['lat_u'].shape[0], grid['lat_u'].shape[1]+2))
        
#             lon_b[:, 1:-1] = grid['lon_u'].values ; lat_b[:, 1:-1] = grid['lat_u'].values
        
#             lon_b[:, 0] = grid['lon_v'][0,0] - delta ; lon_b[:, -1] = grid['lon_v'][0,-1] + delta
#             lat_b[:, 0] = lat_b[:,1]                 ; lat_b[:, -1] = lat_b[:,1]

#         elif point == 'u': # bounds are v-points
#             pt_b = 'v'
#             lon_b = np.zeros((grid['lon_v'].shape[0]+2, grid['lon_v'].shape[1]))
#             lat_b = np.zeros((grid['lat_v'].shape[0]+2, grid['lat_v'].shape[1]))
        
#             lon_b[1:-1,:] = grid['lon_v'].values ; lat_b[1:-1,:] = grid['lat_v'].values
        
#             lon_b[0, :] = lon_b[1,:]                 ; lon_b[-1, :] = lon_b[1,:]
#             lat_b[0, :] = grid['lat_u'][0,0] - delta ; lat_b[-1, :] = grid['lat_u'][-1,0] + delta
        
#         # Creation of the grid with bounders points
#         eta_b = np.arange(lon_b.shape[0])  
#         xi_b = np.arange(lon_b.shape[1])   

#         # grid2 = xr.Dataset(
#         #     {
#         #         'lon_b': (('eta_'+pt_b, 'xi_'+pt_b), lon_b),
#         #         'lat_b': (('eta_'+pt_b, 'xi_'+pt_b), lat_b),
#         #         # 'lon': (('eta_'+point, 'xi_'+point), grid['lon_'+point].data),
#         #         # 'lat': (('eta_'+point, 'xi_'+point), grid['lat_'+point].data),
#         #     },
#         #     coords={
#         #         'lon': (('eta_'+point, 'xi_'+point), grid['lon_'+point].data),
#         #         'lat': (('eta_'+point, 'xi_'+point), grid['lat_'+point].data),
#         #         'eta_'+pt_b: eta_b,
#         #         'xi_'+pt_b: xi_b,
#         #         'eta_'+point: grid['eta_'+point].data,
#         #         'xi_'+point: grid['xi_'+point].data
#         #     }
#         #     ) 
      
#         ######
#         # Pour la grille data
#         ######
#         grid2 = xr.Dataset(
#             {
#                 var : (('eta_'+point, 'xi_'+point), grid[var].data),
#                 # 'lon_b': (('eta_'+pt_b, 'xi_'+pt_b), lon_b),
#                 # 'lat_b': (('eta_'+pt_b, 'xi_'+pt_b), lat_b),
#                 # 'lon': (('eta_'+point, 'xi_'+point), grid['lon_'+point].data),
#                 # 'lat': (('eta_'+point, 'xi_'+point), grid['lat_'+point].data),
#             },
#             coords={
#                 'lon': (('eta_'+point, 'xi_'+point), grid['lon_'+point].data),
#                 'lat': (('eta_'+point, 'xi_'+point), grid['lat_'+point].data),
#                 'eta_'+pt_b: eta_b,
#                 'xi_'+pt_b: xi_b,
#                 'eta_'+point: grid['eta_'+point].data,
#                 'xi_'+point: grid['xi_'+point].data
#             },
#             attrs=grid.attrs 
#             )
        
        
#         # grid2 = xr.Dataset(
#         #     {
#         #         'var' : (('eta_'+point, 'xi_'+point), grid[var].data)
#         #     },
#         #     coords={
#         #         'lon': (('eta_'+point, 'xi_'+point), grid['lon_'+point].data),
#         #         'lat': (('eta_'+point, 'xi_'+point), grid['lat_'+point].data),
#         #         'eta_'+pt_b: eta_b,
#         #         'xi_'+pt_b: xi_b,
#         #         'eta_'+point: grid['eta_'+point].data,
#         #         'xi_'+point: grid['xi_'+point].data
#         #     }
#         #         attrs=grid.attrs  # tu gardes les attributs globaux
#         #     )
        
        
#         grid2.lon.attrs['bounds'] = 'lon_b'
#         grid2.lat.attrs['bounds'] = 'lat_b'
    
#     grid2.lon.attrs["standard_name"] = "longitude"
#     grid2.lat.attrs["standard_name"] = "latitude"

#     return grid2


def grdatm_xesmf(grid,point,var=None):
# Change lon and lat name to be understandable by xesmf interpolation
# -----------------------
# grid : croco_grid
# point : 'rho' ; 'u' ; 'v'
    if var == None:
        grid2 = grid.rename({'lon_' + point : 'lon'})
        grid2 = grid2.rename({'lat_' + point : 'lat'})
        
        grid2['lon']=grid2['lon'][0,:]
        grid2['lat']=grid2['lat'][:,0]
        
    else:
        delta = grid['lon_psi'][0,0] - grid['lon_rho'][0,0]
        
        if point == 'rho': # bounds are psi-points
            pt_b = 'psi'
            lon_b = np.zeros((grid['lon_psi'].shape[0]+2, grid['lon_psi'].shape[1]+2))
            lat_b = np.zeros((grid['lat_psi'].shape[0]+2, grid['lat_psi'].shape[1]+2))
            
            lon_b[1:-1, 1:-1] = grid['lon_psi'].values ; lat_b[1:-1, 1:-1] = grid['lat_psi'].values
            
            lon_b[:, 0] = grid['lon_rho'][0,0] - delta ; lon_b[ :,-1] = grid['lon_rho'][0,-1] + delta
            lon_b[0, :] = lon_b[1,:]                   ; lon_b[-1,:] = lon_b[1,:]
            
            lat_b[0, :] = grid['lat_rho'][0,0] - delta ; lat_b[-1, :] = grid['lat_rho'][-1,0] + delta
            lat_b[:, 0] = lat_b[:,1] ; lat_b[:,-1] = lat_b[:,1]
            
            
        elif point == 'v': # bounds are u-points
            pt_b = 'u'
            lon_b = np.zeros((grid['lon_u'].shape[0], grid['lon_u'].shape[1]+2))
            lat_b = np.zeros((grid['lat_u'].shape[0], grid['lat_u'].shape[1]+2))
        
            lon_b[:, 1:-1] = grid['lon_u'].values ; lat_b[:, 1:-1] = grid['lat_u'].values
        
            lon_b[:, 0] = grid['lon_v'][0,0] - delta ; lon_b[:, -1] = grid['lon_v'][0,-1] + delta
            lat_b[:, 0] = lat_b[:,1]                 ; lat_b[:, -1] = lat_b[:,1]

        elif point == 'u': # bounds are v-points
            pt_b = 'v'
            lon_b = np.zeros((grid['lon_v'].shape[0]+2, grid['lon_v'].shape[1]))
            lat_b = np.zeros((grid['lat_v'].shape[0]+2, grid['lat_v'].shape[1]))
        
            lon_b[1:-1,:] = grid['lon_v'].values ; lat_b[1:-1,:] = grid['lat_v'].values
        
            lon_b[0, :] = lon_b[1,:]                 ; lon_b[-1, :] = lon_b[1,:]
            lat_b[0, :] = grid['lat_u'][0,0] - delta ; lat_b[-1, :] = grid['lat_u'][-1,0] + delta
        
        # Creation of the grid with bounders points
        eta_b = np.arange(lon_b.shape[0])  
        xi_b = np.arange(lon_b.shape[1])   

        ######
        # Pour la grille data
        ######
        grid2 = xr.Dataset(
            {
                var : (('eta_'+point, 'xi_'+point), grid[var].data),
                # 'lon_b': (('eta_'+pt_b, 'xi_'+pt_b), lon_b),
                # 'lat_b': (('eta_'+pt_b, 'xi_'+pt_b), lat_b),
                # 'lon': (('eta_'+point, 'xi_'+point), grid['lon_'+point].data),
                # 'lat': (('eta_'+point, 'xi_'+point), grid['lat_'+point].data),
            },
            coords={
                'lon': (('eta_'+point, 'xi_'+point), grid['lon_'+point].data),
                'lat': (('eta_'+point, 'xi_'+point), grid['lat_'+point].data),
                'eta_'+pt_b: eta_b,
                'xi_'+pt_b: xi_b,
                'eta_'+point: grid['eta_'+point].data,
                'xi_'+point: grid['xi_'+point].data
            },
            attrs=grid.attrs 
            )
        
        grid2.lon.attrs['bounds'] = 'lon_b'
        grid2.lat.attrs['bounds'] = 'lat_b'
    
    grid2.lon.attrs["standard_name"] = "longitude"
    grid2.lat.attrs["standard_name"] = "latitude"

    return grid2

