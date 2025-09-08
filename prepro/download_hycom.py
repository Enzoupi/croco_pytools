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
import cftime
import numpy as np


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
    Dstart = config["Download_hycom"]["Dstart"]
    Yend = config["Download_hycom"]["Yend"]
    Mend = config["Download_hycom"]["Mend"]
    Dend = config["Download_hycom"]["Dend"]
    dataset = config["Download_hycom"]["dataset"]
    croco_grd = config["Download_hycom"]["grd_file"]
    output_dir = config["Download_hycom"]["output_dir"]
    output_name = config["Download_hycom"]["output_name"]

    # === INITIALISATION ===
    os.makedirs(output_dir, exist_ok=True)

    grd = CrocoGrid()
    grd.read(croco_grd)
    dl = 1.0
    latmax = np.min([90.0, np.ceil(grd.latmax() + dl)])
    lonmin = np.max([-180.0, np.floor(grd.lonmin() - dl)])
    latmin = np.max([-90.0, np.floor(grd.latmin() - dl)])
    lonmax = np.min([360.0, np.ceil(grd.lonmax() + dl)])

    ds = xr.open_dataset(dataset, decode_times=False)
    ds = ds.drop_vars("tau")
    units = ds["time"].attrs["units"]
    calendar = ds["time"].attrs.get("calendar", "standard")
    time_vals = cftime.num2date(ds["time"].values, units=units, calendar=calendar)

    ds = ds.assign_coords(time=("time", time_vals))

    # === MAIN LOOP  ===
    for Y in range(Ystart, Yend + 1):
        mo_min = Mstart if Y == Ystart else 1
        mo_max = Mend if Y == Yend else 12

        for M in range(mo_min, mo_max + 1):
            outfile_nc = f"{output_dir}/{output_name}_Y{Y}_M{M:02d}.nc"
            print(f"Processing {outfile_nc}")

            if M == mo_min:
                start_date = datetime(Y, M, Dstart)
            else:
                start_date = datetime(Y, M, 1)
            if M == mo_max:
                end_date = datetime(Yend, Mend, Dend)
            elif M == 12:
                end_date = datetime(Y + 1, 1, 1) - timedelta(hours=3)
            else:
                end_date = datetime(Y, M + 1, 1) - timedelta(hours=3)

            print("start date is: ", start_date)
            print("end date is: ", end_date)

            # collect daily subsets to avoid DAP error
            day = start_date
            daily_subsets = []

            while day <= end_date:
                try:
                    subset_day = ds[
                        ["water_temp", "salinity", "surf_el", "water_v", "water_u"]
                    ].sel(
                        time=slice(day, day),  # one day
                        lat=slice(latmin, latmax),
                        lon=slice(lonmin, lonmax),
                    )
                    daily_subsets.append(subset_day)
                    print(f"Got {day.strftime('%Y-%m-%d')}")
                except Exception as e:
                    print(f"Failed {day.strftime('%Y-%m-%d')}: {e}")

                day += timedelta(days=1)

            # concatenate along time
            if daily_subsets:
                month_subset = xr.concat(daily_subsets, dim="time")
                month_subset.to_netcdf(outfile_nc)
                print(f"Saved {outfile_nc}")
            else:
                print(f"No data for {outfile_nc}")


if __name__ == "__main__":
    main()
