#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Script to download ECMWF ERA5 reanalysis datasets from the Climate
Data Store (CDS) of Copernicus https://cds.climate.copernicus.eu

This script use the CDS Phyton API
https://cds.climate.copernicus.eu/how-to-api
"""

import cdsapi
import calendar
import datetime
import argparse
import os
from datetime import date
from netCDF4 import Dataset as netcdf
import numpy as np
from dateutil.relativedelta import relativedelta

from Modules.crocogrid import CrocoGrid
from Modules.config_tools import load_ini


# === ERA5 Variables Dictionary ===
era5_variables_info = {
    # ShortName : [CDS Variable Name, CDS Unit, LevType]
    "sst": ["sea_surface_temperature", "K", "sfc"],
    "msl": ["mean_sea_level_pressure", "Pa", "sfc"],
    "tcc": ["total_cloud_cover", "(0 - 1)", "sfc"],
    "u10": ["10m_u_component_of_wind", "m s-1", "sfc"],
    "v10": ["10m_v_component_of_wind", "m s-1", "sfc"],
    "t2m": ["2m_temperature", "K", "sfc"],
    "d2m": ["2m_dewpoint_temperature", "K", "sfc"],
    "strd": ["surface_thermal_radiation_downwards", "J m-2", "sfc"],
    "ssr": ["surface_net_solar_radiation", "J m-2", "sfc"],
    "str": ["surface_net_thermal_radiation", "J m-2", "sfc"],
    "ewss": ["eastward_turbulent_surface_stress", "N m-2 s", "sfc"],
    "nwss": ["northward_turbulent_surface_stress", "N m-2 s", "sfc"],
    "e": ["evaporation", "m", "sfc"],
    "tp": ["total_precipitation", "m", "sfc"],
    "msshf": ["mean_surface_sensible_heat_flux", "W m-2", "sfc"],
    "mslhf": ["mean_surface_latent_heat_flux", "W m-2", "sfc"],
    "msdwswrf": ["mean_surface_downward_short_wave_radiation_flux", "W m-2", "sfc"],
    "msdwlwrf": ["mean_surface_downward_long_wave_radiation_flux", "W m-2", "sfc"],
    "msnswrf": ["mean_surface_net_short_wave_radiation_flux", "W m-2", "sfc"],
    "msnlwrf": ["mean_surface_net_long_wave_radiation_flux", "W m-2", "sfc"],
    "meets": ["mean_eastward_turbulent_surface_stress", "W m-2", "sfc"],
    "mntss": ["mean_northward_turbulent_surface_stress", "W m-2", "sfc"],
    "mer": ["mean_evaporation_rate", "kg m-2 s-1", "sfc"],
    "mtpr": ["mean_total_precipitation_rate", "kg m-2 s-1", "sfc"],
    "swh": ["significant_height_of_combined_wind_waves_and_swell", "m", "wave"],
    "mwd": ["mean_wave_direction", "Degress true", "wave"],
    "pp1d": ["peak_wave_period", "s", "wave"],
    "cdww": ["coefficient_of_drag_with_waves", "dimensionless", "wave"],
    "q": ["specific_humidity", "kg kg-1", "pl"],
    "r": ["relative_humidity", "%", "pl"],
    "lsm": ["land_sea_mask", "(0 - 1)", "sfc"],
}


def process_file(fname_in, fname_out, vname, vlong, conv_cff, unit, Yorig):
    """Read ERA5 file, transform data, and save to processed NetCDF
    readable by CROCO."""
    nc = netcdf(fname_in, "r+", format="NETCDF4")
    time = nc.variables["valid_time"][:]
    lat = nc.variables["latitude"][:]
    lon = nc.variables["longitude"][:]
    data = nc.variables[vname][:, :, :]
    dims = nc.variables[vname].dimensions
    nc.close()

    # Flip latitudes if needed
    lat = np.flip(lat, axis=0)
    for i, d in enumerate(dims):
        if "lat" in d.lower():
            data = np.flip(data, axis=i)

    # Handle missing values and unit conversion
    try:
        mvalue = data.fill_value
    except AttributeError:
        mvalue = np.nan

    data = conv_cff * np.array(data)
    data[np.where(data == mvalue)] = 9999.0

    # Convert time
    time = time / 86400.0
    time = time - date.toordinal(date(Yorig, 1, 1)) + date.toordinal(date(1970, 1, 1))

    # Rename u/v wind
    if vname == "u10":
        vname = "u10m"
    elif vname == "v10":
        vname = "v10m"

    # Write output
    nw = netcdf(fname_out, mode="w", format="NETCDF4")
    nw.createDimension("lon", len(lon))
    nw.createDimension("lat", len(lat))
    nw.createDimension("time", None)

    varlon = nw.createVariable("lon", "f4", ("lon",))
    varlat = nw.createVariable("lat", "f4", ("lat",))
    vartime = nw.createVariable("time", "f4", ("time",))
    vardata = nw.createVariable(vname.upper(), "f4", ("time", "lat", "lon"))

    varlon[:] = lon
    varlat[:] = lat
    vartime[:] = time
    vardata[:] = data

    varlon.units, varlat.units, vartime.units = (
        "degree_east",
        "degree_north",
        f"days since {Yorig}-01-01 00:00:00",
    )
    vardata.units = unit
    vardata.long_name = vlong
    vardata.missing_value = 9999.0

    nw.close()


def format_vars(info):
    """Format each variable on a separate line with its first info."""
    lines = [
        f"{k} : {v[0]}, {v[1].replace('%', '%%')},  {v[2]}"
        for k, v in sorted(info.items())
    ]
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(
        description="""
    Script to download ECMWF ERA5 reanalysis datasets from the Climate 
    Data Store (CDS) of Copernicus https://cds.climate.copernicus.eu
    
    This script use the CDS Phyton API[*] to connect and download 
    specific ERA5 variables, for a chosen area and monthly date 
    interval, required by CROCO to perform simulations with atmospheric 
    forcing. Furthermore, this script use ERA5 parameter names and not 
    parameter IDs as these did not result in stable downloads.

    This script perform also some reformating of the native file to be able 
    to use directly those files with CROCO.
    Note that native ERA5 file are keeped with _native.nc suffix.

    Copyright (c) DDONOSO February 2021
    e-mail:ddonoso@dgeo.udec.cl
    You may see all available ERA5 variables at the following website
    https://confluence.ecmwf.int/display/CKB/ERA5%3A+data+documentation#ERA5:datadocumentation-Parameterlistings
        
    [*] : https://cds.climate.copernicus.eu/how-to-api
""",
        formatter_class=argparse.RawTextHelpFormatter,
    )
    var_list = format_vars(era5_variables_info)
    parser.add_argument(
        "filePath",
        nargs="?",
        default="download_era5.ini",
        help=f"""
Path to config file (default: download_era5.ini).
Example : 
    [Download_era5]
    output_dir = ../data/DATA_ERA5/  
        # Path to the output directory
    output_name = ERA5_Benguela_LR 
        # Output name prefix
    Ystart = 2013 
        # Requested start year
    Mstart = 1 
        # Requested start month
    Yend = 2013 
        # Requested end year
    Mend = 1 
        # Requested end month
    Yorig = 2000  
        # Origin year used in processed file
    n_overlap = 0  
        # Overlapping days (at the beginning/end of each month)
    time = 00/06/12/18  
        # Requested time (daily hours '00/01/.../23')
        # usual : '00/06/12/18'
        # available '00/01/02/03/04/05/06/07/08/09/10/11/12/13/14/15/16/17/18/19/20/21/22/23'
    grd_file = ../results/CROCO_FILES/croco_grd.nc 
        # Croco grid file use for request extend
    variables = ['lsm','sst','tp','strd','ssr','t2m','q','u10','v10']
        # See available variables below
    conv_cff  = [1.,1.,1000./3600.,1./3600.,1./3600.,1.,1. ,1.,1.] 
        # Conversion factor between available and wanted units
        # See available variables units below
        # Example for tp : m in 1 hour -> kg m-2 s-1 equal to 1000./3600.
        # Example for heat : J m-2 in 1 hour -> W m-2 : equal to 1./3600. 
    units = ['(0-1)','K','kg m-2 s-1','W m-2','W m-2','K','kg kg-1','m s-1','m s-1']
        # Wanted units in results file,
        # be careful with conversion factor conv_cff values
    wave_extract = True 
        # To append wave variables or not
    wave_var = ['swh', 'mwd', 'pp1d' ,'cdww']
        # See available variables below
    wave_conv_cff = [1.,  1., 1. , 1.]
        # Same as conv_cff
    wave_units = ['m','Degrees true','s', 'dimensionless']
        # Wanted units in results file, 
        # be careful with conversion factor wave_conv_cff values

Available ERA5 variables: 
ShortName to use in .ini file : 

CDS Variable Name, CDS Unit, LevType
\n{var_list}
""",
    )
    args = parser.parse_args()

    config = load_ini(args.filePath)

    Ystart = config["Download_era5"]["Ystart"]
    Mstart = config["Download_era5"]["Mstart"]
    Yend = config["Download_era5"]["Yend"]
    Mend = config["Download_era5"]["Mend"]
    croco_grd = config["Download_era5"]["grd_file"]
    output_dir = config["Download_era5"]["output_dir"]
    output_name = config["Download_era5"]["output_name"]
    variables = config["Download_era5"]["variables"]
    n_overlap = config["Download_era5"]["n_overlap"]
    option_time = config["Download_era5"]["time"]
    conv_cff = config["Download_era5"]["conv_cff"]
    units = config["Download_era5"]["units"]
    Yorig = config["Download_era5"]["Yorig"]
    wave_extract = config["Download_era5"]["wave_extract"]

    if wave_extract:
        ## append waves variables
        wave_var = config["Download_era5"]["wave_var"]
        variables.extend(wave_var)
        wave_conv_cff = config["Download_era5"]["wave_conv_cff"]
        conv_cff.extend(wave_conv_cff)
        wave_units = config["Download_era5"]["wave_units"]
        units.extend(wave_units)

    os.makedirs(output_dir, exist_ok=True)

    # Compute area
    grd = CrocoGrid()
    grd.read(croco_grd)
    dl = 1.0
    area = [
        np.min([90.0, np.ceil(grd.latmax() + dl)]),
        np.max([-180.0, np.floor(grd.lonmin() - dl)]),
        np.max([-90.0, np.floor(grd.latmin() - dl)]),
        np.min([360.0, np.ceil(grd.lonmax() + dl)]),
    ]
    client = cdsapi.Client()

    monthly_date = datetime.datetime(Ystart, Mstart, 1)
    end_date = datetime.datetime(Yend, Mend, 1)

    while monthly_date <= end_date:
        year, month = monthly_date.year, monthly_date.month
        days_in_month = calendar.monthrange(year, month)[1]

        vdate = (
            f"{(datetime.date(year, month, 1) - datetime.timedelta(days=n_overlap))}/"
            f"{(datetime.date(year, month, days_in_month) + datetime.timedelta(days=n_overlap))}"
        )

        for k, vname in enumerate(variables):
            vlong, _, vlevt = era5_variables_info[vname]

            options = {
                "product_type": "reanalysis",
                "date": vdate,
                "variable": vlong,
                "levtype": vlevt,
                "area": area,
                "format": "netcdf",
            }

            # Add options to Variable without "diurnal variations"
            if vlong == "sea_surface_temperature":
                options["time"] = "00"

            elif vlong == "land_sea_mask":
                options["time"] = "00:00"

            else:
                options["time"] = option_time

            if vname in ["q", "r"]:
                product = "reanalysis-era5-pressure-levels"
                options["pressure_level"] = "1000"
            else:
                product = "reanalysis-era5-single-levels"

            fname = (
                f"{output_name}_{vname.upper()}_Y{year}M{str(month).zfill(2)}_native.nc"
            )
            native_fname = os.path.join(output_dir, fname)

            client.retrieve(product, options, native_fname)

            # Process immediately
            fname = f"{output_name}_{vname.upper()}_Y{year}M{str(month).zfill(2)}.nc"
            processed_fname = os.path.join(output_dir, fname)
            process_file(
                native_fname,
                processed_fname,
                vname,
                vlong,
                conv_cff[k],
                units[k],
                Yorig,
            )

        monthly_date += relativedelta(months=1)

    print("ERA5 download and processing done.")


if __name__ == "__main__":
    main()
