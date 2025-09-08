#!/usr/bin/env python3
# merge_bathy.py

import argparse

# from Modules.bathy2merge import Bathy2Merge
import Modules.bathy2merge as bathy2merge
from Modules.bathy2merge import Bathy2Merge

print("Bathy2Merge is loaded from:", bathy2merge.__file__)


def main():
    """
    Launches the bathymetry merging workflow using the provided ini file.
    By default, it uses 'bathy2merge.ini'.
    """
    # Argument parser
    parser = argparse.ArgumentParser(
        description="Merge high- and low-resolution bathymetries with smooth transition."
    )
    parser.add_argument(
        "filePath",
        nargs="?",
        default="bathy2merge.ini",
        type=str,
        help="Path to the .ini configuration file (default: bathy2merge.ini)",
    )
    args = parser.parse_args()

    # Initialize the Bathy2Merge class with the ini file
    bathy_cfg = Bathy2Merge(args.filePath)

    # Run the full merge workflow
    bathy_cfg.merge()


if __name__ == "__main__":
    main()
