#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Merge bathymetries: adding a high resolution bathymetry to a "low-resolution" dataset,
filling holes and ensuring a smooth transition thanks to a custom buffer layer.

"""

import os
import argparse
from Modules.config_tools import load_ini

from Modules.merge_bathy_tools import merge_smooth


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
        default="merge_bathy.ini",  # Default value
        type=str,
        help="Path to the merge_bathy.ini file (default: merge_bathy.ini)",
    )
    args = parser.parse_args()

    cfg = load_ini(args.filePath)

    # === Required from [general] ===
    general = cfg.get("general", {})
    high_res = general.get("high_res")
    low_res = general.get("low_res")
    buffer_width = general.get("buffer_width")
    output_file = general.get("output_file")
    target_epsg = general.get("target_epsg", "EPSG:4326")

    # === Optional from [options] ===
    options = cfg.get("options", {})
    coarsen_factor = options.get("coarsen_factor", None)
    downscale_bounds = options.get("downscale_bounds", None)

    # Convert downscale_bounds tuple -> list if present
    if isinstance(downscale_bounds, tuple):
        downscale_bounds = list(downscale_bounds)

    # === Optional [params] only if high_res is a .txt file ===
    params = None
    if high_res and high_res.lower().endswith(".txt"):
        raw_params = cfg.get("params", {})
        if raw_params:
            # Convert tuple bounds -> lists
            for key in ["lat_bounds", "lon_bounds"]:
                if key in raw_params and isinstance(raw_params[key], tuple):
                    raw_params[key] = list(raw_params[key])
            params = raw_params

    # === Assemble argument dict ===
    args_inputs = dict(
        high_res=high_res,
        low_res=low_res,
        buffer_width=buffer_width,
        output_file=output_file,
        target_epsg=target_epsg,
        coarsen_factor=coarsen_factor,
        downscale_bounds=downscale_bounds,
        params=params,
    )

    merge_smooth(**args_inputs)
