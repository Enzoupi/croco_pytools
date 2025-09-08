__author__ = 'Enzo Farc'
__email__  = 'enzo.farc@inria.fr'
__date__   = '2025-08-29'
__license__='GPL3'

'''
===========================================================================
This script creates CROCO atmospheric forcing files (bulk and forcing) 
from ERA5 reanalysis data. It is a Python replacement for the legacy 
MATLAB scripts (make_ERA5.m, interp_ERA5.m, make_bry_wkb_ERA5.m).

Main functions:
- Reads CROCO grid and ERA5 data for a specified period.
- Performs spatial interpolation from the ERA5 grid to the CROCO grid.
- Computes derived variables (e.g., relative humidity, wind speed).
- Rotates wind vectors to align with the CROCO grid.
- Optionally, processes and includes wave data for boundary forcing.
- Writes data into CROCO-compliant NetCDF files.
===========================================================================
'''

#--- Dependencies ---------------------------------------------------------
import netCDF4
import numpy as np
from datetime import datetime
from dateutil.relativedelta import relativedelta
import sys
import pylab as plt
import cftime

sys.path.append("./Modules/")
sys.path.append("./Readers/")

import Cgrid_transformation_tools as grd_tools
import croco_class as Croco
from era5_class import ERA5Data
import interp_tools

#--- USER-DEFINED VARIABLES -----------------------------------------------

# 1. Time configuration
Ystart, Mstart = 2023, 10
Yend, Mend = 2023, 10
Yorig, Morig, Dorig = '2000', '01', '01'

# 2. Input data configuration
ERA5_dir = '/home/enzo/Documents/croco_runs/configs/cap/DATA/ERA5_cap/'

# 3. CROCO grid and file configuration
croco_dir = '/home/enzo/Documents/croco_runs/configs/cap/'
croco_grd = 'CROCO_FILES/croco_grd.nc'
sigma_params = dict(theta_s=7, theta_b=2, N=32, hc=200)
obc_cond = [1,1,1,1] # S, E, N, W

# 4. Output file configuration
frc_prefix = 'croco_frc'
blk_prefix = 'croco_blk'
wkb_prefix = 'croco_wkb' # For wave boundary file
makeblk = True
makefrc = True
makebry_wkb = True # Set to True to create wave boundary file

# 5. Wave data processing (optional)
add_waves = True

#--- END OF USER-DEFINED VARIABLES ----------------------------------------

def qsat(T):
    """Computes specific humidity at saturation."""
    es = 6.112 * np.exp(17.67 * T / (T + 243.5))
    P = 1013.25
    qs = 0.622 * es / (P - 0.378 * es)
    return qs

if __name__ == '__main__':
    croco_obj = Croco.CROCO()
    crocogrd = Croco.CROCO_grd(f'{croco_dir}{croco_grd}', sigma_params)
    day_zero_num = plt.date2num(datetime(int(Yorig), int(Morig), int(Dorig)))

    for Y in range(Ystart, Yend + 1):
        mo_min = Mstart if Y == Ystart else 1
        mo_max = Mend if Y == Yend else 12
        for M in range(mo_min, mo_max + 1):
            print(f'\nProcessing Year: {Y}, Month: {M}')

            era5_vars = ['T2M', 'Q', 'TP', 'SSR', 'STRD', 'U10M', 'V10M']
            if add_waves or makebry_wkb:
                era5_vars.extend(['SWH', 'MWD', 'PP1D'])
            
            inpdat = ERA5Data(ERA5_dir, Y, M, crocogrd, era5_vars)
            if not inpdat.time.size:
                print("No time data found, skipping month.")
                continue

            time_in_days = (plt.date2num(inpdat.time) - day_zero_num)

            blkname = f"{croco_dir}{blk_prefix}_Y{Y}M{str(M).zfill(2)}.nc"
            frcname = f"{croco_dir}{frc_prefix}_Y{Y}M{str(M).zfill(2)}.nc"
            wkbname = f"{croco_dir}{wkb_prefix}_Y{Y}M{str(M).zfill(2)}.nc"

            if makeblk: croco_obj.create_bulk_nc(blkname, crocogrd, 'CROCO bulk file', time_in_days)
            if makefrc: croco_obj.create_forcing_nc(frcname, crocogrd, 'CROCO forcing file', time_in_days, add_waves=add_waves)
            if makebry_wkb: croco_obj.create_wkb_nc(wkbname, crocogrd, 'CROCO WKB file', time_in_days)

            nc_blk = netCDF4.Dataset(blkname, 'a') if makeblk else None
            nc_frc = netCDF4.Dataset(frcname, 'a') if makefrc else None
            nc_wkb = netCDF4.Dataset(wkbname, 'a') if makebry_wkb else None

            for tndx in range(len(time_in_days)):
                if tndx % 6 == 0: print(f"  Processing timestep {tndx+1}/{len(time_in_days)}")

                tair, _ = interp_tools.interp_tracers(inpdat, 'T2M', -1, crocogrd, tndx, tndx)
                tair -= 273.15
                shum, _ = interp_tools.interp_tracers(inpdat, 'Q', -1, crocogrd, tndx, tndx)
                rhum = shum / qsat(tair)
                prate, _ = interp_tools.interp_tracers(inpdat, 'TP', -1, crocogrd, tndx, tndx)
                prate *= 864000
                radsw, _ = interp_tools.interp_tracers(inpdat, 'SSR', -1, crocogrd, tndx, tndx)
                radlw_in, _ = interp_tools.interp_tracers(inpdat, 'STRD', -1, crocogrd, tndx, tndx)
                uwnd, _ = interp_tools.interp_tracers(inpdat, 'U10M', -1, crocogrd, tndx, tndx)
                vwnd, _ = interp_tools.interp_tracers(inpdat, 'V10M', -1, crocogrd, tndx, tndx)
                
                wspd = np.sqrt(uwnd**2 + vwnd**2)
                u10 = grd_tools.rho2u(uwnd * np.cos(crocogrd.angle) + vwnd * np.sin(crocogrd.angle))
                v10 = grd_tools.rho2v(vwnd * np.cos(crocogrd.angle) - uwnd * np.sin(crocogrd.angle))

                if nc_blk:
                    nc_blk.variables['tair'][tndx,:,:] = tair * crocogrd.maskr
                    nc_blk.variables['rhum'][tndx,:,:] = rhum * crocogrd.maskr
                    nc_blk.variables['prate'][tndx,:,:] = prate * crocogrd.maskr
                    nc_blk.variables['wspd'][tndx,:,:] = wspd * crocogrd.maskr
                    nc_blk.variables['radlw_in'][tndx,:,:] = radlw_in * crocogrd.maskr
                    nc_blk.variables['radsw'][tndx,:,:] = radsw * crocogrd.maskr
                    nc_blk.variables['uwnd'][tndx,:,:] = u10 * crocogrd.umask
                    nc_blk.variables['vwnd'][tndx,:,:] = v10 * crocogrd.vmask

                if add_waves and nc_frc:
                    swh, _ = interp_tools.interp_tracers(inpdat, 'SWH', -1, crocogrd, tndx, tndx)
                    mwd, _ = interp_tools.interp_tracers(inpdat, 'MWD', -1, crocogrd, tndx, tndx)
                    pp1d, _ = interp_tools.interp_tracers(inpdat, 'PP1D', -1, crocogrd, tndx, tndx)
                    nc_frc.variables['Awave'][tndx,:,:] = (1/(2*np.sqrt(2))) * swh * crocogrd.maskr
                    nc_frc.variables['Dwave'][tndx,:,:] = mwd * crocogrd.maskr
                    nc_frc.variables['Pwave'][tndx,:,:] = pp1d * crocogrd.maskr

                if makebry_wkb and nc_wkb:
                    g = 9.81
                    boundaries = {'south': 0, 'east': 1, 'north': 2, 'west': 3}
                    for i, (boundary, obc) in enumerate(zip(boundaries.keys(), obc_cond)):
                        if obc == 1:
                            if boundary == 'south':
                                hrm = 2 * swh[0, :]
                                cdir = 3 * np.pi / 2 - np.deg2rad(mwd[0, :]) - crocogrd.angle[0, :]
                                cfrq = 2 * np.pi / pp1d[0, :]
                                Dstp = crocogrd.h[0, :]
                            # Similar logic for other boundaries
                            khd = Dstp * cfrq**2 / g
                            kh = np.sqrt(khd**2 + khd / (1.0 + khd * (0.6666666666 + khd * (0.3555555555 + khd * (0.1608465608 + khd * (0.0632098765 + khd * (0.0217540484 + khd * 0.0065407983)))))))
                            kw = kh / Dstp
                            wac = 0.125 * g * (hrm**2) /cfrq
                            wkx = kw * np.cos(cdir)
                            wke = kw * np.sin(cdir)
                            nc_wkb.variables[f'wac_{boundary}'][tndx,:] = wac
                            nc_wkb.variables[f'wkx_{boundary}'][tndx,:] = wkx
                            nc_wkb.variables[f'wke_{boundary}'][tndx,:] = wke

            if nc_blk: nc_blk.close()
            if nc_frc: nc_frc.close()
            if nc_wkb: nc_wkb.close()
            inpdat.close()

    print("\nProcessing complete.")
