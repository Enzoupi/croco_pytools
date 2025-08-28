#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Download monthly subsets of GLORYS12V1 ocean reanalysis from Copernicus Marine Service
https://data.marine.copernicus.eu/product/GLOBAL_MULTIYEAR_PHY_001_030/description

Requires Copernicus Marine Python API:
https://pypi.org/project/copernicusmarine/
"""

import os
import argparse
import configparser
from datetime import datetime, timedelta
import xarray as xr
import copernicusmarine
from pathlib import Path


def load_ini(filePath):
    """Load configuration file and return ConfigParser object"""
    config = configparser.ConfigParser()
    config.read(filePath)
    return config


def main():
    # ---------------------------------------------
    # Check if Copernicus Marine credentials exist
    # ---------------------------------------------
    creds_file = Path.home() / ".copernicusmarine" / ".copernicusmarine-credentials"

    if creds_file.exists():
        print("🔑 Credentials detected → no login required.")
    else:
        choice = (
            input("⚠️ No credentials found. Do you want to log in now? [y/N]: ")
            .strip()
            .lower()
        )
        if choice == "y":
            copernicusmarine.login()
            print("✅ Logged in successfully.")
        else:
            print("❌ No credentials available, download will likely fail.")
            raise SystemExit("Exiting due to missing credentials.")

    # -----------------------------
    # Parse command-line arguments
    # -----------------------------
    parser = argparse.ArgumentParser(
        description="""
            Download monthly subsets of GLORYS12V1 from Copernicus Marine Service
            Allows variable and depth selection, automatic east/west split at the antimeridian
        """
    )
    parser.add_argument(
        "filePath",
        nargs="?",
        default="download_glorys.ini",
        type=str,
        help="Path to the download_glorys.ini file (default: download_glorys.ini)",
    )
    args = parser.parse_args()

    # -----------------------------
    # Load configuration
    # -----------------------------
    config = load_ini(args.filePath)
    cfg = config["Download_glorys"]

    Ystart = int(cfg["Ystart"])
    Mstart = int(cfg["Mstart"])
    Yend = int(cfg["Yend"])
    Mend = int(cfg["Mend"])

    dataset_id = cfg["dataset"]

    bbox = list(
        map(float, cfg["bbox"].split(","))
    )  # [min_lon, min_lat, max_lon, max_lat]

    output_dir = cfg["output_dir"]
    output_name = cfg["output_name"]

    # Variables
    var_cfg = cfg.get("variables", "all").strip()
    variables = (
        [v.strip() for v in var_cfg.split(",")] if var_cfg.lower() != "all" else None
    )

    # Depths
    depth_cfg = cfg.get("depths", "all").strip()
    if depth_cfg.lower() != "all":
        depth_min, depth_max = map(float, depth_cfg.split(","))
    else:
        depth_min, depth_max = None, None

    os.makedirs(output_dir, exist_ok=True)

    # -----------------------------
    # Detect antimeridian crossing
    # -----------------------------
    if bbox[0] > bbox[2]:  # e.g. 170 → -170
        crosses_antimeridian = True
        bboxes = {
            "east": [bbox[0], bbox[1], 180, bbox[3]],
            "west": [-180, bbox[1], bbox[2], bbox[3]],
        }
        print("⚠️ Antimeridian detected → splitting into east/west boxes")
    else:
        crosses_antimeridian = False
        bboxes = {"full": bbox}
        print("✅ No antimeridian crossing → single bbox")

    # -----------------------------
    # Main loop over months
    # -----------------------------
    for year in range(Ystart, Yend + 1):
        mo_min = Mstart if year == Ystart else 1
        mo_max = Mend if year == Yend else 12

        for month in range(mo_min, mo_max + 1):
            start_date = datetime(year, month, 1)
            end_date = (
                datetime(year, month + 1, 1) - timedelta(hours=1)
                if month < 12
                else datetime(year, 12, 31, 23)
            )

            start_str = start_date.strftime("%Y-%m-%dT%H:%M:%S")
            end_str = end_date.strftime("%Y-%m-%dT%H:%M:%S")

            files_to_merge = []

            for label, box in bboxes.items():
                part_filename = f"{output_name}_{year}_{month:02d}_{label}.nc"
                part_filepath = os.path.join(output_dir, part_filename)

                copernicusmarine.subset(
                    dataset_id=dataset_id,
                    minimum_longitude=box[0],
                    maximum_longitude=box[2],
                    minimum_latitude=box[1],
                    maximum_latitude=box[3],
                    start_datetime=start_str,
                    end_datetime=end_str,
                    variables=variables,
                    minimum_depth=depth_min,
                    maximum_depth=depth_max,
                    output_filename=part_filepath,
                    output_directory=output_dir,
                )

                files_to_merge.append(part_filepath)
                print(
                    f"[{label.upper()}] Month {month:02d} downloaded → {part_filename}"
                )

            # If only one bbox: no merge needed
            if not crosses_antimeridian:
                os.rename(
                    files_to_merge[0],
                    os.path.join(output_dir, f"{output_name}_{year}_{month:02d}.nc"),
                )
                print(f"✅ Saved {output_name}_{year}_{month:02d}.nc")
                print("=" * 60)
                continue

            # Otherwise: merge east/west
            east_ds = xr.open_dataset(
                files_to_merge[0], chunks={"longitude": 200, "time": 10}
            )
            west_ds = xr.open_dataset(
                files_to_merge[1], chunks={"longitude": 200, "time": 10}
            )

            # Remove duplicate longitude 180°
            if (180.0 in east_ds.longitude.values) and (
                -180.0 in west_ds.longitude.values
            ):
                east_ds = east_ds.sel(longitude=east_ds.longitude != 180.0)
                print(f"Month {month:02d}: removed longitude 180° from east_ds")

            ds_merged = xr.concat([east_ds, west_ds], dim="longitude")

            merged_filename = f"{output_name}_{year}_{month:02d}_merged.nc"
            merged_filepath = os.path.join(output_dir, merged_filename)
            ds_merged.to_netcdf(merged_filepath, engine="netcdf4", compute=True)

            east_ds.close()
            west_ds.close()
            ds_merged.close()

            # Cleanup
            for f in files_to_merge:
                os.remove(f)

            print(f"✅ Saved merged file: {merged_filepath}")
            print("=" * 60)

    print("Download completed.")


if __name__ == "__main__":
    main()
