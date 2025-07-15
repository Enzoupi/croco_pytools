__author__ = "Mathieu Le Corre"
__email__ = "mathieu.le.corre@shom.fr"
__date__ = "2022-09"
__license__ = "GPL3"

"""
===========================================================================
Further Information:  
  http://www.croco-ocean.org

This file is part of CROCOTOOLS

Create a CROCO child grid file for AGRIF nesting.

This script generates a child grid embedded in a parent grid using AGRIF specifications.
Topography is extracted from the available dataset:
    - etopo (5,2,1)
    - srtm30
    - gebco

It inherits the projection from the parent and performs localized smoothing.
Land-sea mask is regenerated in the child domain using a shapefile (.shp, default GSHHS).

Smoothing is performed via optimized Fortran routines.

---------------------------------------------------------------------------
Changelog:
- 2025-06 (T. Delahaye - thibault.delahaye@ird.fr): Refactored and reorganized code structure for clarity and modularity.
"""

# --- Dependencies ---------------------------------------------------------
import numpy as np
import os, sys

sys.path.append("./Modules/")
sys.path.append("./Readers/")
# ----------------------------------------------#

import tools_make_grid  # Importation des fonctions depuis tools_make_grid
from tools_make_grid import GetMask, GetTopo, topo_prt, Inputs_smth_c2c, Inputs_c2c
from croco_class import CROCO
from Modules.map_tools.map_tools import plot_grid, plot_outline, plot_topo

from scipy.spatial import distance
import matplotlib.pyplot as plt
import ipywidgets as widgets
from ipywidgets import interact_manual, FloatText, VBox
from IPython.display import display, clear_output

from matplotlib.widgets import RectangleSelector

from tools_create_grids import create_child_grid_AGRIF
from tools_grid_inputs import load_namelist_agrif

# ---Code - body ----------------------------------------------------------

# ============================
# DATA LOADING
# ============================

# Load namelist in a dictionnary
config = load_namelist_agrif("zoom_agrif.nml")

coef = config["coef"]
imin = config["imin"]
imax = config["imax"]
jmin = config["jmin"]
jmax = config["jmax"]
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

chd_grid, inputs, prt = create_child_grid_AGRIF(
    coef,
    imin,
    imax,
    jmin,
    jmax,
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

prt_grd = [True, parent_grid, coef, imin, imax, jmin, jmax]
CROCO.create_grid_nc(None, output_file, inputs, chd_grid, prt_grd)
