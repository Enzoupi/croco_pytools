import cdsapi
import datetime
import os
import subprocess
    
ENV_CP = os.path.dirname(__file__)
ENV_MOD = os.path.join(ENV_CP, "./Modules")
import sys

sys.path.append(ENV_MOD)
from Modules.croco_class import CROCO, CROCO_grd


"""
download_glofas_river.py
========================

Download monthly grib files of daily river discharges from CMEMS-GLOFAS
https://ewds.climate.copernicus.eu/datasets/cems-glofas-historical?tab=overview
Tranform each grib file into a netcdf file

Require ECMWF CDS API for data request
https://ewds.climate.copernicus.eu/how-to-api
Require CDO for grib to netcdf conversions

Once the files are dowloaded a mean file should be computed with ncra

"""


#
################################################################################
################################################################################
#
#
#
# Main Program
#
#
#
################################################################################
###########################  USER DATA  ########################################
################################################################################

Ystart, Mstart = 2013, 1  # Starting month
Yend, Mend = 2013, 1  # Ending month

# product = 'cems-glofas-historical'
dataset = "cems-glofas-historical"

croco_dir = "../results/CROCO_FILES"
croco_grd = "croco_grd.nc"

###
output_dir = "../data/DATA_RIVER/"
output_name = "cems_glofas"

#
################################################################################
###########################  END OF USER DATA  #################################
################################################################################
#

if not os.path.exists(output_dir):
    os.makedirs(output_dir)

grd = CROCO_grd(f"{croco_dir}/{croco_grd}")
area = [grd.latmax() + 1.0, grd.lonmin() - 1.0, grd.latmin() - 1.0, grd.lonmax() + 1.0]
months = ["01", "02", "03", "04", "05", "06", "07", "08", "09", "10", "11", "12"]

#
# Start the CDS API
#
client = cdsapi.Client()
print("client connected")
#
# Loop on the years and months
#
for Y in range(Ystart, Yend + 1):
    if Y == Ystart:
        mo_min = Mstart
    else:
        mo_min = 1

    if Y == Yend:
        mo_max = Mend
    else:
        mo_max = 12

    for M in range(mo_min, mo_max + 1):
        outfile_grib = f"{output_dir}/{output_name}_Y{Y}_M{M:02d}.grb"
        outfile_nc = f"{output_dir}/{output_name}_Y{Y}_M{M:02d}.nc"

        #
        # Define the request
        #

        dataset = "cems-glofas-historical"
        request = {
            "system_version": ["version_4_0"],
            "hydrological_model": ["lisflood"],
            "product_type": ["consolidated"],
            "variable": ["river_discharge_in_the_last_24_hours"],
            "hyear": [str(Y)],
            "hmonth": [months[M - 1]],
            "hday": [
                "01",
                "02",
                "03",
                "04",
                "05",
                "06",
                "07",
                "08",
                "09",
                "10",
                "11",
                "12",
                "13",
                "14",
                "15",
                "16",
                "17",
                "18",
                "19",
                "20",
                "21",
                "22",
                "23",
                "24",
                "25",
                "26",
                "27",
                "28",
                "29",
                "30",
                "31",
            ],
            "data_format": "netcdf",
            "download_format": "unarchived",
            "area": area,
        }

        # Printing message on screen
        #

        print(request)
        info_time_clock = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        print("                                                           ")
        print("-----------------------------------------------------------")
        print("" + info_time_clock)
        print(" GLOFAS data request, please wait...                       ")
        print("-----------------------------------------------------------")
        print("Request options: ")

        client.retrieve(dataset, request, outfile_nc)



#     ncrename_cmd = ["ncrename", "-v", "old_var,new_var", outfile_nc]
# subprocess.run(ncrename_cmd, check=True)
