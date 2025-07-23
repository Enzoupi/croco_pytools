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
        """
    )
    parser.add_argument(
        "filePath",
        nargs="?",  # Makes it optional
        default="download_glofas_river.ini",  # Default value
        type=str,
        help="Path to the download_glofas_river.ini file (default: download_glofas_river.ini)",
    )
    args = parser.parse_args()

    config = load_ini(args.filePath)
    year_start = config["Download_glofas"]["year_start"]
    month_start = config["Download_glofas"]["month_start"]
    year_end = config["Download_glofas"]["year_end"]
    month_end = config["Download_glofas"]["month_end"]
    dataset = config["Download_glofas"]["dataset"]
    croco_grd = config["Download_glofas"]["croco_grd"]
    output_dir = config["Download_glofas"]["output_dir"]
    output_name = config["Download_glofas"]["output_name"]

    # === INITIALISATION ===
    os.makedirs(output_dir, exist_ok=True)

    grd = CrocoGrid()
    grd.read(croco_grd)
    area = [
        grd.latmax() + 1.0,
        grd.lonmin() - 1.0,
        grd.latmin() - 1.0,
        grd.lonmax() + 1.0,
    ]

    client = cdsapi.Client()
    print("Client connected")

    # === MAIN LOOP  ===
    for Y in range(year_start, year_end + 1):
        mo_min = month_start if Y == year_start else 1
        mo_max = month_end if Y == year_end else 12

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


if __name__ == "__main__":
    main()
