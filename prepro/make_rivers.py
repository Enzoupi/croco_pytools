__author__ = "Mathieu Le Corre"
__email__ = "mathieu.le.corre@shom.fr"
__date__ = "2023-01"
__license__ = "GPL3"

# Re-used by T. Delahaye (thibault.delahaye@ird.fr), code belowed has been re-organized

"""
===========================================================================
Further Information:  
  http://www.croco-ocean.org
  
This file is part of CROCOTOOLS

Create a CROCO river file
In the current state the script can handle:
    - 2D NETCDF reanalysis (https://cds.climate.copernicus.eu/cdsapp!/dataset/cems-glofas-historical )
    - Multiple/single station NETCDF (http://www.marineinsitu.eu/dashboard/)
    - .txt or .dat file for each rivers


To use this script you need a .txt or .dat file following the format:
    river.txt     lon   lat  # river data to put at lon/lat
    river.nc      lon   lat  # read river netcdf on put it at lon/lat, works for 1 river
    river.nc       X     X   # read rivers in netcdf and look for lon/lat in it
    river_2d.nc    x    Qmin # Read a 2D river map and will automatically place rivers
                             # with flow>=Qmin 

If river data is in format .txt or .dat it needs to follow the standart:
%d/%m/%Y %H:%M:%S     lon     lat   
or
%Y/%m/%d %H:%M:%S     lon     lat

In the current state the script can not handle temperature time series for rivers and will put a constant value for each rivers. Feel free to change this value in for_croco_in.txt output file.

The script is only working for interranual data but you can create a cycle to build your own climatology.

The script works ad follow:
    - reads input text file 
    - reads river data and restrictis to temporal coverage
    - interpolates data on the same time axis
    - reads croco_grd
    - positions rivers on croco_grd (with eventually manual edition)
    - creates croco_runoff and fills it 
    - creates text file to fill croco.in
    - summaries river positions

Thanks to Pierrick Penven and Guillaume Charria for their help
"""

# CF NOTEBOOK make_rivers.ipynb
