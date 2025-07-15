__author__ = "Mathieu Le Corre"
__email__ = "mathieu.le.corre@shom.fr"
__date__ = "2022-09"
__license__ = "GPL3"

"""
===========================================================================
Further Information:  
  http://www.croco-ocean.org

This file is part of CROCOTOOLS

Create a CROCO grid file (parent or standalone configuration).
This script handles:
    - etopo (5,2,1)
    - srtm30
    - gebco

To add a new dataset, edit Readers/topo_readers.py and create a dictionary 
with the appropriate names for lon, lat, topo in the dataset.
Currently supports only 1D lon/lat coordinates.

The script generates a grid with a Mercator projection centred at the equator,
then rotates the sphere to position the grid center at tra_lon/tra_lat.

Topography is read and smoothed accordingly.
Land-sea mask is generated using a shapefile (.shp, default is GSHHS dataset).

Smoothing uses Fortran routines for performance.

---------------------------------------------------------------------------
Changelog:
- 2025-06 (T. Delahaye - thibault.delahaye@ird.fr): Refactored and reorganized code structure for clarity and modularity.
"""

# --- Dependencies ---------------------------------------------------------
import numpy as np
import os, sys

# os.environ['ETS_TOOLKIT'] = 'wx'
sys.path.append("./Modules/")
sys.path.append("./Readers/")


from croco_class import CROCO
from tools_make_grid import *
from tools_create_grids import create_classic_grid
from tools_grid_inputs import load_namelist

# ---Code - body ----------------------------------------------------------

# ============================
# DATA LOADING
# ============================

# Load namelist in a dictionnary
config = load_namelist("grid.nml")

# Data assiociated to variables from the '.ini' namelist
tra_lon = config["tra_lon"]
tra_lat = config["tra_lat"]
size_x = config["size_x"]
size_y = config["size_y"]
nx = config["nx"]
ny = config["ny"]
rot = config["rot"]
hmin = config["hmin"]
hmax = config["hmax"]
interp_rad = config["interp_rad"]
rfact = config["rfact"]
smooth_meth = config["smooth_meth"]
topofile = config["topofile"]
shp_file = config["shp_file"]
output_file = config["output_file"]
sgl_connect = [config["sgl_connect"], config["sgl_index1"], config["sgl_index2"]]

# ============================
# GRID CREATION
# ============================

# Merging topo/bathy,coastline mask and grid size and mesh data
grid, inputs = create_classic_grid(
    tra_lon,
    tra_lat,
    size_x,
    size_y,
    nx,
    ny,
    rot,
    hmin,
    hmax,
    interp_rad,
    rfact,
    smooth_meth,
    topofile,
    shp_file,
    sgl_connect,
)

# --- Save netcdf -------------------------------------------------
print("Writing Topography")
CROCO.create_grid_nc(None, output_file, inputs, grid)
