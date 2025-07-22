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

# Dependencies
import argparse
from Modules.nml_tools import load_namelist
from Modules.croco_class import CROCO
from Modules.grid_tools import create_mask_and_topo
from Modules.easygrid import create_grid


def main():
    # Parse command-line arguments
    parser = argparse.ArgumentParser(
        description="Generate CROCO grid NetCDF from a namelist file."
    )
    parser.add_argument(
        "filePath",
        nargs="?",  # Makes it optional
        default="grid.nml",  # Default value
        type=str,
        help="Path to the grid.nml file (default: grid.nml)",
    )
    args = parser.parse_args()

    # Load namelist
    config = load_namelist(args.filePath)

    # Create lon/lat grid
    grid = create_grid(config)

    # Build mask and topo
    grid = create_mask_and_topo(config, grid)

    # Save netcdf
    if "Agrif" in config:
        prt_grd = [
            True,
            config["Files"]["parent_grid"],
            config["Agrif"]["coef"],
            config["Agrif"]["imin"],
            config["Agrif"]["imax"],
            config["Agrif"]["jmin"],
            config["Agrif"]["jmax"],
        ]
    else:
        prt_grd = None

    CROCO.create_grid_nc(None, config, grid, prt_grd)


if __name__ == "__main__":
    main()
