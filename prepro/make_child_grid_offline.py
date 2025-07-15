__author__ = "Mathieu Le Corre"
__email__ = "mathieu.le.corre@shom.fr"
__date__ = "2022-09"
__license__ = "GPL3"

"""
===========================================================================
Further Information:  
  http://www.croco-ocean.org

This file is part of CROCOTOOLS

Create a CROCO child grid file for OFFLINE nesting.

This script builds a child grid based on a parent grid.
It reuses the projection and domain configuration and extracts the relevant
topography using:
    - etopo (5,2,1)
    - srtm30
    - gebco

The script reads the topography and applies smoothing in the child domain.
The land-sea mask is updated using a shapefile (.shp, default is GSHHS).

Smoothing uses Fortran routines for better performance.

---------------------------------------------------------------------------
Changelog:
- 2025-06 (T. Delahaye - thibault.delahaye@ird.fr): Refactored and reorganized code structure for clarity and modularity.
"""

# --- Dependencies ---------------------------------------------------------
import numpy as np
import os, sys

sys.path.append("./Modules/")
sys.path.append("./Readers/")

from croco_class import CROCO
from tools_make_grid import *  # Importation des fonctions nécessaires de tools_make_grid
from tools_create_grids import create_child_grid_offline
from tools_grid_inputs import load_namelist


# ---Code - body ----------------------------------------------------------

# ============================
# DATA LOADING
# ============================

# Load namelist in a dictionnary
config = load_namelist("zoom_offline.nml", parent_grid=True)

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
parent_grid = config["parent_grid"]
open_boundary = {
    "NORTH": config["north"],
    "SOUTH": config["south"],
    "WEST": config["west"],
    "EAST": config["east"],
    "MERGING_AREA": config["merging_area"],
    "dirs": config["dirs"],
}

# ============================
# GRID CREATION
# ============================

chd_grid, inputs, prt = create_child_grid_offline(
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
    open_boundary,
    parent_grid,
)

# --- Save netcdf -------------------------------------------------
print("Writing Topography")
CROCO.create_grid_nc(None, output_file, inputs, chd_grid)
