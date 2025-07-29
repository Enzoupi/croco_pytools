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
Changelog:
- 2025-06 (T. Delahaye): Refactored and reorganized code structure for clarity and modularity.
- 2025-07 (S. Jullien, S. Le Gac): refacto classes, config ini files, notebooks
===========================================================================
"""

# Dependencies
import argparse
from Modules.croco_class import CROCO


def main():
    # Parse command-line arguments
    parser = argparse.ArgumentParser(
        description="Generate CROCO grid NetCDF from a config file."
    )
    parser.add_argument(
        "filePath",
        nargs="?",  # Makes it optional
        default="grid.ini",  # Default value
        type=str,
        help="Path to the grid.ini file (default: grid.ini)",
    )
    args = parser.parse_args()

    # Load config file
    croco = CROCO(args.filePath)

    # Create lon/lat grid
    croco.create_grid()

    # Build mask and topo
    croco.create_mask_and_topo()

    # Save netcdf
    croco.save_grid_nc()


if __name__ == "__main__":
    main()
