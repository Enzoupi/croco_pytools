import cdsapi
import os
from Modules.croco_class import CROCO_grd

"""
Download monthly files of daily river discharges from CMEMS-GLOFAS
https://ewds.climate.copernicus.eu/datasets/cems-glofas-historical?tab=overview

Require ECMWF CDS API for data request
https://ewds.climate.copernicus.eu/how-to-api
"""

# === USER CONFIGURATION ===
# TODO : create an ini file and pass this file in executable with argument
Ystart, Mstart = 2013, 1
Yend, Mend = 2013, 1

dataset = "cems-glofas-historical"

croco_dir = "../results/CROCO_FILES"
croco_grd = "croco_grd.nc"

output_dir = "../data/DATA_RIVER/"
output_name = "cems_glofas"

# === INITIALISATION ===
os.makedirs(output_dir, exist_ok=True)

grd = CROCO_grd(f"{croco_dir}/{croco_grd}")
area = [grd.latmax() + 1.0, grd.lonmin() - 1.0, grd.latmin() - 1.0, grd.lonmax() + 1.0]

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
