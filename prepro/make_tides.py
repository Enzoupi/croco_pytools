#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
===========================================================================
Further Information:
  http://www.croco-ocean.org

This file is part of CROCOTOOLS

Create a CROCO forcing file for tides
In the current state the script can handle:
    - TPXO (raw data)
    - FES2014

To add a new dataset you just have to go in readers.jsonc and
create a dico.

The periodicity of a dataset (if it is -180/180 or 0/360) is handle by the
script. Just download the dataset and it should be fine

===========================================================================
"""

# --- Dependencies ---------------------------------------------------------
import argparse
from Modules.croco_class import CROCO


def main():
    # Parse command-line arguments
    parser = argparse.ArgumentParser(
        description="Generate CROCO tidal forcing NetCDF from a configuration file."
    )
    parser.add_argument(
        "filePath",
        nargs="?",  # Makes it optional
        default="tides.ini",  # Default value
        type=str,
        help="Path to the configuration file (default: tides.ini)",
    )
    args = parser.parse_args()

    # Load config file
    croco = CROCO(args.filePath)

    # Create tide
    croco.create_tide_nc()


if __name__ == "__main__":
    main()
