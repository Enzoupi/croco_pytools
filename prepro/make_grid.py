#!/usr/bin/env python3
# -*- coding: utf-8 -*-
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


Author: Mathieu Le Corre
Email: mathieu.le.corre@shom.fr
Date: 2022-09
License: GPL3
---------------------------------------------------------------------------
Changelog:
- 2025-06 (T. Delahaye - thibault.delahaye@ird.fr): Refactored and reorganized code structure for clarity and modularity.
"""

# --- Dependencies ---------------------------------------------------------
from Modules.croco_class import CROCO
from Modules.tools_create_grids import create_classic_grid
from Modules.tools_grid_inputs import load_namelist, prepare_variables


# Load namelist in a dictionnary
config = load_namelist("grid.nml")


variables = prepare_variables(config)
# Merging topo/bathy,coastline mask and grid size and mesh data
grid, inputs = create_classic_grid(
    **{k: v for k, v in variables.items() if k != "output_file"}
)

# --- Save netcdf -------------------------------------------------
print("Writing Topography")
CROCO.create_grid_nc(None, config["Files"]["output_file"], inputs, grid)
