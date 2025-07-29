#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
===========================================================================
Further Information:
  http://www.croco-ocean.org

This file is part of CROCOTOOLS

Create a CROCO initial file
In the current state the script can handle:
    - mercator (glorys)
    - soda
    - eccov4  (V4.3)

To add a new dataset you just have to go in Readers/ibc_readers.py and
create a dico with correspondance between croco_var(ssh,u,v,temp,salt)
and dataset variable names.

The periodicity of a dataset (if it is -180/180 or 0/360) is handle by the
script. Just download the dataset and it should be fine

The script works as follow:
    - reads croco_grd
    - reads input data and restricts the area of spatial coverage
    - creates croco_ini.nc
    - Loop on var with:
        * horizontal interpolation
        * vertical interpolation
    - Writes data in netcdf

Author: Mathieu Le Corre
Email: mathieu.le.corre@shom.fr
Date: 2022-09
License: GPL3
Changelog:
- 2025-07 (S. Jullien, S. Le Gac): refacto classes, config ini files, notebooks
===========================================================================
"""

# Dependencies
import argparse
from Modules.croco_class import CROCO

def main():
    # Parse command-line arguments
    parser = argparse.ArgumentParser(
        description="Generate CROCO initial condition NetCDF file from a config file."
    )
    parser.add_argument(
        "filePath",
        nargs="?",  # Makes it optional
        default="ibc.ini",  # Default value
        type=str,
        help="Path to the ibc.ini file (default: ibc.ini)",
    )
    args = parser.parse_args()

    # Load config file
    croco = CROCO(args.filePath)

    # Create lon/lat grid
    croco.create_ini()

    # Save netcdf
    croco.save_ini_nc()


if __name__ == "__main__":
    main()



