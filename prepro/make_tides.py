#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
===========================================================================
Further Information:
  http://www.croco-ocean.org

This file is part of CROCOTOOLS

Create a CROCO forcing file for tides
In the current state the script can handle:
    - TPXO (raw data)
    - FES2014

To add a new dataset you just have to go in Readers/tides_readers.py and
create a dico. Follow information given inside the file to fill it properly

The periodicity of a dataset (if it is -180/180 or 0/360) is handle by the
script. Just download the dataset and it should be fine

The script works as follow:
    - reads croco_grd
    - reads input data and restricts the area of spatial coverage
    - creates croco_frc.nc
    - Loop on choosen waves
    - Writes data in netcdf

Author: Mathieu Le Corre
Email: mathieu.le.corre@shom.fr
Date: 2022-09
License: GPL3
===========================================================================
"""

# --- Dependencies ---------------------------------------------------------

import netCDF4 as netcdf
import cftime
import numpy as np
import sys
from os import path
import argparse
import configparser

import Modules.interp_tools as interp_tools
import Modules.croco_class as Croco
import Modules.tides_class as Inp


def main():
    # Parse command-line arguments
    parser = argparse.ArgumentParser(
        description="Generate CROCO tidal forcing NetCDF from a namelist file."
    )
    parser.add_argument(
        "filePath",
        nargs="?",  # Makes it optional
        default="tides.nml",  # Default value
        type=str,
        help="Path to the tides.nml file (default: tides.nml)",
    )
    args = parser.parse_args()

    # Load config file
    config = configparser.ConfigParser()
    config.read(args.filePath)  # args.filePath should be a string path to the .ini file

    # Dates
    Yini = int(config["Dates"]["Yini"])
    Mini = int(config["Dates"]["Mini"])
    Dini = int(config["Dates"]["Dini"])
    Yorig = int(config["Dates"]["Yorig"])
    Morig = int(config["Dates"]["Morig"])
    Dorig = int(config["Dates"]["Dorig"])

    # Input
    inputdata = config["Input"]["inputdata"]
    input_dir = config["Input"]["input_dir"]
    input_file = config["Input"]["input_file"]
    input_type = config["Input"]["input_type"]
    multi_files = config.getboolean("Input", "multi_files")

    # Multi-files
    if multi_files:
        waves_separated = config.getboolean("multi_files", "waves_separated")
        elev_file = config["multi_files"]["elev_file"]
        u_file = config["multi_files"]["u_file"]
        v_file = config["multi_files"]["v_file"]

    # CROCO grid
    croco_dir = config["CROCO"]["croco_dir"]
    croco_grd = config["CROCO"]["croco_grd"]

    # Tides
    croco_filename = config["Tides"]["croco_filename"]
    tides = [t.strip() for t in config["Tides"]["tides"].split(",")]

    # Options
    cur = config.getboolean("Options", "cur")
    pot = config.getboolean("Options", "pot")
    Correction_ssh = config.getboolean("Options", "Correction_ssh")
    Correction_uv = config.getboolean("Options", "Correction_uv")

    # --- START MAIN SCRIPT ----------------------------------------------------

    # read tides and periods
    tides_param = np.loadtxt(
        "./Modules/tides.txt", skiprows=3, comments="^", usecols=(0, 4), dtype=str
    )
    tides_names = tides_param[:, 0].tolist()
    tides_periods = tides_param[:, 1].tolist()
    tides_names = [x.lower() for x in tides_names]
    tides_names = np.array(tides_names)

    # Load croco_grd
    sigma_params = dict(theta_s=0, theta_b=0, N=1, hc=1)  # no needs as 2d
    crocogrd = Croco.CROCO_grd("".join((croco_dir, croco_grd)), sigma_params)

    # --- Load input (restricted to croco_grd) ----------------------------

    if multi_files:
        if waves_separated:
            input_file_ssh = []
            input_file_u = []
            input_file_v = []
            for inp in tides:
                if path.isfile(input_dir + elev_file.replace("<tides>", inp)):
                    input_file_ssh += [input_dir + elev_file.replace("<tides>", inp)]
                elif path.isfile(input_dir + elev_file.replace("<tides>", inp.lower())):
                    input_file_ssh += [
                        input_dir + elev_file.replace("<tides>", inp.lower())
                    ]
                else:
                    sys.exit(
                        "Elevation file %s for wave %s is missing"
                        % (input_dir + elev_file.replace("<tides>", inp), inp)
                    )

                if cur:
                    if path.isfile(input_dir + u_file.replace("<tides>", inp)):
                        input_file_u += [input_dir + u_file.replace("<tides>", inp)]
                    elif path.isfile(
                        input_dir + u_file.replace("<tides>", inp.lower())
                    ):
                        input_file_u += [
                            input_dir + u_file.replace("<tides>", inp.lower())
                        ]
                    else:
                        sys.exit("Eastward current file for wave %s is missing" % inp)

                    if path.isfile(input_dir + v_file.replace("<tides>", inp)):
                        input_file_v += [input_dir + v_file.replace("<tides>", inp)]
                    elif path.isfile(
                        input_dir + v_file.replace("<tides>", inp.lower())
                    ):
                        input_file_v += [
                            input_dir + v_file.replace("<tides>", inp.lower())
                        ]
                    else:
                        sys.exit("Northward current file for wave %s is missing" % inp)

            input_file_ssh = list(input_file_ssh)
            if cur:
                input_file_u = list(input_file_u)
                input_file_v = list(input_file_v)
            else:
                input_file_u = None
                input_file_v = None
        else:
            input_file_ssh = list(input_dir + elev_file)
            if cur:
                input_file_u = list(input_dir + u_file)
                input_file_v = list(input_dir + v_file)
            else:
                input_file_u = None
                input_file_v = None
    else:
        input_file_ssh = list([input_dir + input_file])
        if cur:
            input_file_u = list([input_dir + input_file])
            input_file_v = list([input_dir + input_file])
        else:
            input_file_u = None
            input_file_v = None

    inpdat = Inp.getdata(
        inputdata,
        input_file_ssh,
        crocogrd,
        input_type,
        tides,
        input_file_u,
        input_file_v,
    )

    # --- Create the initial file -----------------------------------------

    Croco.CROCO.create_tide_nc(
        None, "".join((croco_dir + croco_filename)), crocogrd, cur=cur, pot=pot
    )

    if Correction_ssh or Correction_uv:
        date = cftime.datetime(Yini, Mini, Dini)
        date_orig = cftime.datetime(Yorig, Morig, Dorig)

    todo = ["H"]

    if cur:
        todo += ["cur"]
    if pot:
        todo += ["pot"]
        coslat2 = np.cos(np.deg2rad(crocogrd.lat)) ** 2
        sin2lat = np.sin(2.0 * np.deg2rad(crocogrd.lat))

    # --- Start loop on waves --------------------------------------------
    nc = netcdf.Dataset(croco_dir + croco_filename, "a")

    if Correction_ssh or Correction_uv:
        nc.Nodal_Correction = "".join(("Origin time is ", str(date_orig)))
    else:
        nc.Nodal_Correction = "No nodal correction"

    for i, tide in enumerate(tides):
        print("\nProcessing *%s* wave" % (tide))
        print("-----------------------")
        index = np.argwhere(tides_names == tide.lower())
        if len(index) > 0:
            print("  tides %s is in the list" % (tide))
            # get period
            index = index[0][0]
            period = float(tides_periods[index])
            print("  Period of the wave %s is %f" % (tide, period))

            nc.variables["tide_period"][i] = period
        if multi_files:
            # In this case waves had been concatenated in the order they appear in the list
            tndx = i
        else:
            # read ntime/periods dimension and find the closest wave
            tndx = np.argwhere(abs(inpdat.ntides - period) < 1e-3)
            if len(tndx) == 0:
                sys.exit("  Did not find wave %s in input file" % tide)
            elif len(tndx) > 1:  # increase the precision
                tndx = np.argwhere(abs(inpdat.ntides - period) < 1e-4)
                if len(tndx) == 0:
                    sys.exit("  Did not find wave %s in input file" % tide)
                else:
                    tndx = tndx[0]
            else:
                tndx = tndx[0]

        [pf, pu, mkB] = inpdat.egbert_correction(tide, date)
        # For phase shift time should be in seconds relatively Jan 1 1992
        # As mkB is the wave phase at this date
        t0 = cftime.date2num(date_orig, "seconds since 1992-01-01:00:00:00")
        if Correction_ssh or Correction_uv:
            correc_amp = pf
            correc_phase = mkB + np.deg2rad(t0 / (period * 10)) + pu
            #              |--- phase at origin time ---|  |nodal cor at ini time|
        else:
            correc_amp = 1
            correc_phase = mkB + np.deg2rad(t0 / (period * 10))

        # --- Start loop on var ------------------------------------------
        for vars in todo:
            # get data
            if vars == "H":
                print("\n  Processing tidal elevation")
                print("  -------------------------")
                (tide_complex, NzGood) = interp_tools.interp_tides(
                    inpdat, vars, -1, crocogrd, tndx, tndx, input_type
                )
                if Correction_ssh:
                    tide_amp = np.ma.abs(tide_complex) * correc_amp
                    if "tpxo" in inputdata:
                        tide_phase = np.mod(
                            np.ma.angle(tide_complex) * -180 / np.pi
                            - correc_phase * 180 / np.pi,
                            360,
                        )
                    else:
                        tide_phase = np.mod(
                            np.ma.angle(tide_complex) * 180.0 / np.pi
                            - correc_phase * 180 / np.pi,
                            360,
                        )
                else:
                    tide_amp = np.ma.abs(tide_complex)
                    if "tpxo" in inputdata:
                        tide_phase = np.mod(
                            np.ma.angle(tide_complex) * -180 / np.pi, 360
                        )
                    else:
                        tide_phase = np.mod(
                            np.ma.angle(tide_complex) * 180.0 / np.pi, 360
                        )

                nc.variables["tide_Ephase"][i, :] = tide_phase * crocogrd.maskr
                nc.variables["tide_Eamp"][i, :] = tide_amp * crocogrd.maskr

            #########################
            elif vars == "cur":
                print("\n  Processing tidal currents")
                print("  -------------------------")
                (u_tide_complex, v_tide_complex, NzGood) = interp_tools.interp_tides(
                    inpdat, vars, -1, crocogrd, tndx, tndx, input_type
                )

                if Correction_uv:
                    u_tide_amp = np.ma.abs(u_tide_complex) * correc_amp
                    v_tide_amp = np.ma.abs(v_tide_complex) * correc_amp

                    if "tpxo" in inputdata:
                        u_tide_phase = np.mod(
                            np.ma.angle(u_tide_complex) * -180 / np.pi
                            - correc_phase * 180 / np.pi,
                            360,
                        )
                        v_tide_phase = np.mod(
                            np.ma.angle(v_tide_complex) * -180 / np.pi
                            - correc_phase * 180 / np.pi,
                            360,
                        )
                    else:
                        u_tide_phase = np.mod(
                            np.ma.angle(u_tide_complex) * 180.0 / np.pi
                            - correc_phase * 180 / np.pi,
                            360,
                        )
                        v_tide_phase = np.mod(
                            np.ma.angle(v_tide_complex) * 180.0 / np.pi
                            - correc_phase * 180 / np.pi,
                            360,
                        )
                else:
                    u_tide_amp = np.ma.abs(u_tide_complex)
                    v_tide_amp = np.ma.abs(v_tide_complex)

                    if "tpxo" in inputdata:
                        u_tide_phase = np.mod(
                            np.ma.angle(u_tide_complex) * -180 / np.pi, 360
                        )
                        v_tide_phase = np.mod(
                            np.ma.angle(v_tide_complex) * -180 / np.pi, 360
                        )
                    else:
                        u_tide_phase = np.mod(
                            np.ma.angle(u_tide_complex) * 180.0 / np.pi, 360
                        )
                        v_tide_phase = np.mod(
                            np.ma.angle(v_tide_complex) * 180.0 / np.pi, 360
                        )

                major, eccentricity, inclination, phase = inpdat.ap2ep(
                    u_tide_amp, u_tide_phase, v_tide_amp, v_tide_phase
                )

                nc.variables["tide_Cmin"][i, :, :] = (
                    major[:, :] * eccentricity[:, :] * crocogrd.maskr
                )
                nc.variables["tide_Cmax"][i, :, :] = major[:, :] * crocogrd.maskr
                nc.variables["tide_Cangle"][i, :, :] = (
                    inclination[:, :] * crocogrd.maskr
                )
                nc.variables["tide_Cphase"][i, :, :] = phase[:, :] * crocogrd.maskr
            #########################
            elif vars == "pot":
                print("\n  Processing equilibrium tidal potential")
                print("  --------------------------------------")
                try:
                    coef = eval("".join(("inpdat.pot_tide.", tide.lower())))
                except AttributeError:
                    try:
                        # some waves start with a number (ex: 2N2) and python does not like it
                        coef = eval("".join(("inpdat.pot_tide._", tide.lower())))
                    except AttributeError:
                        print(f"No potential parameter defined for wave {tide}")
                        coef = [1, 0]

                if period < 13:  # semidiurnal
                    Pamp = correc_amp * coef[0] * coef[1] * coslat2
                    Ppha = np.mod(-2 * crocogrd.lon - correc_phase * 180 / np.pi, 360)
                elif period < 26:  # diurnal
                    Pamp = correc_amp * coef[0] * coef[1] * sin2lat
                    Ppha = np.mod(-crocogrd.lon - correc_phase * 180 / np.pi, 360)
                else:  # long-term
                    Pamp = correc_amp * coef[0] * coef[1] * (1 - 1.5 * coslat2)
                    Ppha = np.mod(-correc_phase * 180 / np.pi, 360.0)

                nc.variables["tide_Pamp"][i, :, :] = Pamp * crocogrd.maskr
                nc.variables["tide_Pphase"][i, :, :] = Ppha * crocogrd.maskr

    nc.close()


if __name__ == "__main__":
    main()
