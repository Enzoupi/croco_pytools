#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
    Download ocean files to build IBC from HYCOM
    http://tds.hycom.org/thredds/dodsC/GLBy0.08/expt_93.0
"""

import os
import argparse
from Modules.crocogrid import CrocoGrid
from Modules.config_tools import load_ini
import xarray as xr
from datetime import datetime, timedelta

def main():
    # Parse command-line arguments
    parser = argparse.ArgumentParser(
        description="""
            Download ocean files to build IBC from HYCOM
            http://tds.hycom.org/thredds/dodsC/GLBy0.08/expt_93.0
        """
    )
    parser.add_argument(
        "filePath",
        nargs="?",  # Makes it optional
        default="download_hycom.ini",  # Default value
        type=str,
        help="Path to the download_hycom.ini file (default: download_hycom.ini)",
    )
    args = parser.parse_args()

    config = load_ini(args.filePath)
    Ystart = config["Download_hycom"]["Ystart"]
    Mstart = config["Download_hycom"]["Mstart"]
    Yend = config["Download_hycom"]["Yend"]
    Mend = config["Download_hycom"]["Mend"]
    dataset = config["Download_hycom"]["dataset"]
    croco_grd = config["Download_hycom"]["grd_file"]
    output_dir = config["Download_hycom"]["output_dir"]
    output_name = config["Download_hycom"]["output_name"]

    # === INITIALISATION ===
    os.makedirs(output_dir, exist_ok=True)

    grd = CrocoGrid()
    grd.read(croco_grd)
    lonmin = grd.lonmin() - 1.0
    lonmax = grd.lonmax() + 1.0
    latmin = grd.latmin() - 1.0
    latmax = grd.latmax() + 1.0

    ds = xr.open_dataset(dataset)

    # === MAIN LOOP  ===
    for Y in range(Ystart, Yend + 1):
        mo_min = Mstart if Y == Ystart else 1
        mo_max = Mend if Y == Yend else 12

        for M in range(mo_min, mo_max + 1):
            outfile_nc = f"{output_dir}/{output_name}_Y{Y}_M{M:02d}.nc"

            start_date = datetime(Y, M, 1)
            if M == 12:
                end_date = datetime(Y + 1, 1, 1) - timedelta(hours=3)
            else:
                end_date = datetime(Y, M + 1, 1) - timedelta(hours=3)

            subset = ds[["water_temp", "salinity", "surf_el", "water_v", "water_u"]].sel(
                time=slice(start_date, end_date),
                lat=slice(latmin, latmax),
                lon=slice(lonmin, lonmax)
            )

            # Save as NetCDF
            subset.to_netcdf(outfile_nc)
            print(f"Saved {outfile_nc}")

if __name__ == "__main__":
    main()
