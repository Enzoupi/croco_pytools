#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Download monthly files of daily river discharges from CMEMS-GLOFAS
https://ewds.climate.copernicus.eu/datasets/cems-glofas-historical?tab=overview

Require ECMWF CDS API for data request
https://ewds.climate.copernicus.eu/how-to-api
"""

import cdsapi
import os
import argparse
import numpy as np
from Modules.crocogrid import CrocoGrid
from Modules.config_tools import load_ini


def main():
    # Parse command-line arguments
    parser = argparse.ArgumentParser(
        description="""
Download monthly files of daily river discharges from CMEMS-GLOFAS
https://ewds.climate.copernicus.eu/datasets/cems-glofas-historical?tab=overview

Require ECMWF CDS API for data request
https://ewds.climate.copernicus.eu/how-to-api
""",
        formatter_class=argparse.RawTextHelpFormatter,
    )
    parser.add_argument(
        "filePath",
        nargs="?",  # Makes it optional
        default="download_glofas_river.ini",  # Default value
        type=str,
        help="""
        Path to the download_glofas_river.ini file
        (default: download_glofas_river.ini)
        Example : 

        [Download_glofas]
        Ystart = 2013 
            # Requested start year (integer of 4 digits)
        Mstart = 1 
            # Requested start month (integer)
        Yend = 2013 
            # Requested end year (integer of 4 digits)
        Mend = 1 
            # Requested end month  (integer)
        dataset = cems-glofas-historical 
            # Name of the dataset requested
        grd_file = ../results/CROCO_FILES/croco_grd.nc 
            # Croco grid file use for request extend (with 1 degree buffer)
        output_dir = ../data/DATA_RIVER/ 
            # Path to the output directory
        output_name = cems_glofas 
            # Output prefix
        """,
    )
    args = parser.parse_args()

    config = load_ini(args.filePath)
    Ystart = config["Download_glofas"]["Ystart"]
    Mstart = config["Download_glofas"]["Mstart"]
    Yend = config["Download_glofas"]["Yend"]
    Mend = config["Download_glofas"]["Mend"]
    dataset = config["Download_glofas"]["dataset"]
    croco_grd = config["Download_glofas"]["grd_file"]
    output_dir = config["Download_glofas"]["output_dir"]
    output_name = config["Download_glofas"]["output_name"]

    # === INITIALISATION ===
    os.makedirs(output_dir, exist_ok=True)

    grd = CrocoGrid()
    grd.read(croco_grd)
    dl = 1.0
    area = [
        np.min([90.0, np.ceil(grd.latmax() + dl)]),
        np.max([-180.0, np.floor(grd.lonmin() - dl)]),
        np.max([-90.0, np.floor(grd.latmin() - dl)]),
        np.min([360.0, np.ceil(grd.lonmax() + dl)]),
    ]

    client = cdsapi.Client()
    print("Client connected")

    # === MAIN LOOP  ===
    for Y in range(Ystart, Yend + 1):
        mo_min = Mstart if Y == Ystart else 1
        mo_max = Mend if Y == Yend else 12

        for M in range(mo_min, mo_max + 1):
            outfile_nc = f"{output_dir}/{output_name}_Y{Y}_M{M:02d}.nc"

            request = {
                "system_version": ["version_4_0"],
                "hydrological_model": ["lisflood"],
                "product_type": ["consolidated"],
                "variable": ["river_discharge_in_the_last_24_hours"],
                "hyear": [str(Y)],
                "hmonth": [f"{M:02d}"],
                "hday": [f"{d:02d}" for d in range(1, 32)],
                "data_format": "netcdf",
                "download_format": "unarchived",
                "area": area,
            }

            print(f"Requesting GLOFAS data for {Y}-{M:02d}, please wait...")
            client.retrieve(dataset, request, outfile_nc)

    print("GLOFAS download done.")


if __name__ == "__main__":
    main()
