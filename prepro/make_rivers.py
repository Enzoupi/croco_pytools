__author__ = "Mathieu Le Corre"
__email__ = "mathieu.le.corre@shom.fr"
__date__ = "2023-01"
__license__ = "GPL3"

"""
===========================================================================
Further Information:  
  http://www.croco-ocean.org
  
This file is part of CROCOTOOLS

Create a CROCO river file
In the current state the script can handle:
    - 2D NETCDF reanalysis (https://cds.climate.copernicus.eu/cdsapp!/dataset/cems-glofas-historical )
    - Multiple/single station NETCDF (http://www.marineinsitu.eu/dashboard/)
    - .txt or .dat file for each rivers


To use this script you need a .txt or .dat file following the format:
    river.txt     lon   lat  # river data to put at lon/lat
    river.nc      lon   lat  # read river netcdf on put it at lon/lat, works for 1 river
    river.nc       X     X   # read rivers in netcdf and look for lon/lat in it
    river_2d.nc    x    Qmin # Read a 2D river map and will automatically place rivers
                             # with flow>=Qmin 

If river data is in format .txt or .dat it needs to follow the standart:
%d/%m/%Y %H:%M:%S     lon     lat   
or
%Y/%m/%d %H:%M:%S     lon     lat

In the current state the script can not handle temperature time series for rivers and will put a constant value for each rivers. Feel free to change this value in for_croco_in.txt output file.

The script is only working for interranual data but you can create a cycle to build your own climatology.

The script works ad follow:
    - reads input text file 
    - reads river data and restrictis to temporal coverage
    - interpolates data on the same time axis
    - reads croco_grd
    - positions rivers on croco_grd (with eventually manual edition)
    - creates croco_runoff and fills it 
    - creates text file to fill croco.in
    - summaries river positions

Thanks to Pierrick Penven and Guillaume Charria for their help

---------------------------------------------------------------------------
Changelog:
- 2025-06 (T. Delahaye - thibault.delahaye@ird.fr): Refactored and reorganized code structure for clarity and modularity.
"""

# CF NOTEBOOK make_rivers.ipynb or launch directly this code if you are sure of the result (flow direction, rivermouth location)

# --- Dependencies ---------------------------------------------------------

import numpy as np
import sys
import glob
import pylab as plt
import cftime
from dateutil.relativedelta import relativedelta
import matplotlib.pyplot as py
import netCDF4 as netcdf
import configparser

import matplotlib as plt
from datetime import datetime

sys.path.append("./Modules/")
import croco_class as Croco
import tools_make_river as riv_tools
import widgets_n_tools_rivers as riv_widgets

# --- LOAD NAMELIST FUNCTION -----------------------------------------------


def load_namelist(filename="rivers.nml"):
    config = configparser.ConfigParser()
    config.read(filename)

    config_dict = {}
    for section in config.sections():
        config_dict[section] = {}
        for key, val in config[section].items():
            if val.isdigit():
                config_dict[section][key] = int(val)
            else:
                try:
                    config_dict[section][key] = float(val)
                except ValueError:
                    config_dict[section][key] = val
    return config_dict


# --- USER CHANGES ---------------------------------------------------------

namelist = "./rivers.nml"

# Load configuration from rivers.nml
river_config = load_namelist(namelist)

# --- START MAIN SCRIPT -------------------------------------------------------

add_ts = False  # Temperature and salinity not handled yet

# Extract date settings from config
yorig = river_config["DATES"]["yorig"]
ystart = river_config["DATES"]["ystart"]
mstart = river_config["DATES"]["mstart"]
yend = river_config["DATES"]["yend"]
mend = river_config["DATES"]["mend"]

# Define time units for NetCDF or other time handling
time_units = f"days since {yorig}-01-01"

# Compute simulation start and end datetime objects
rstr = datetime(ystart, mstart, 1, 0, 0, 0)
rend = datetime(yend, mend, 1, 12, 0, 0) + relativedelta(
    months=1, days=-1
)  # last day of month

# --- Load CROCO grid --------------------------------------------------------

croco_dir = river_config["CROCO_FILES"]["croco_dir"]
croco_grd = river_config["CROCO_FILES"]["croco_grd"]

# Load CROCO grid using provided path
crocogrd = Croco.CROCO_grd(f"{croco_dir}{croco_grd}")

# LOAD RIVERS INFOS
input_dir = river_config["INPUT_DATA"]["input_dir"]
input_file = river_config["INPUT_DATA"]["input_file"]
crange = river_config["INPUT_DATA"]["crange"]

river_filename = river_config["RIVER_OUTPUT"]["river_filename"]
rivers_cyl = river_config["RIVER_OUTPUT"]["rivers_cyl"]
rivers_output_frequency = river_config["RIVER_OUTPUT"]["rivers_output_frequency"]
river_file_format = river_config["RIVER_OUTPUT"]["river_file_format"]

# --- Read input_data file --------------------------------------------
data = np.genfromtxt(input_dir + input_file, dtype=str, comments="#")
if data.ndim == 1:
    data = data.reshape((1, 3))

if data.ndim == 0 or data.shape[1] != 3:
    print("Input data files should follow the following format:")
    print("    river_file lon_mouth lat_mouth\nor")
    print(" river_file.nc    X         X\nor")
    print("    2d_file.nc    X        Qmin")


list_river_files = np.array([x[0] for x in data])
lon_river = np.array([])
lat_river = np.array([])
for x in data:
    try:
        lon_river = np.append(lon_river, float(x[1]))
    except:
        try:
            lon_river = np.append(lon_river, int(x[1]))
        except:
            lon_river = np.append(lon_river, np.nan)
    #######
    try:
        lat_river = np.append(lat_river, float(x[2]))
    except:
        try:
            lat_river = np.append(lat_river, int(x[2]))
        except:
            lat_river = np.append(lat_river, np.nan)

# --- Read rivers data ------------------------------------------------
river_obs = riv_tools.read_river(
    list_river_files, lon_river, lat_river, rstr, rend, time_units
)

# --- Get river default indexes on crocogrd ---------------------------
river_obs = riv_tools.get_river_index(river_obs, crocogrd)

# --- Put rivers data on same time axis --------------------------------
river_ext = riv_tools.fill_period(
    river_obs, rstr, rend, time_units, rivers_output_frequency
)

# --- Rivermouth position correction -----------------------------------
river_ext = riv_tools.locateji_croco(river_ext, grd=crocogrd, graph=False)

# --- Generate NetCDF to the selected output frequency -----------------
riv_widgets.generate_river_netcdf(
    ystart,
    mstart,
    yend,
    rend,
    river_file_format,
    river_ext,
    river_filename,
    croco_dir,
    crocogrd,
    add_ts,
    time_units,
)
