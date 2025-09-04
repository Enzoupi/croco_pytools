#!/usr/bin/env python3 
# -*- coding: utf-8 -*-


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
        default="namelist_era.ini",  # Default value
        type=str,
        help="Path to the aforc.ini file (default: aforc.ini)",
    )
    args = parser.parse_args()

    # Load config file
    croco = CROCO(args.filePath)

    # Create lon/lat grid
    croco.create_aforc()


if __name__ == "__main__":
    main()

