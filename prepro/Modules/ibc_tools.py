import numpy as np
import xarray as xr
from datetime import datetime
from pylab import date2num
import Modules.readers as readers
from Modules.crocogrid import CrocoGrid
from Modules.crocoibc import CrocoIBC
from Modules.input_class import InputData
from Modules.interp_tools import interp_horiz, interp_horiz_var3D
import Modules.sigmagrid_tools as sig_tools
import Modules.Cgrid_transformation_tools as grd_tools


def create_ini(config):
    """
    Function to create croco initial file. It is based on settings provided in a config dict.

    Manage initial conditions for : ssh, tracers, u and v.

    What it does:
         - reads the croco grid and the input data from input_reader,
         - extract input data around croco grid,
         - for each z level, first interpolate variables on croco horizontal grid,
         - concatenate all levels and add 2 levels (above and under) to avoid vertical extrapolation
         - for u and v: move to u, v grids
         - then interpolate from z to sigma levels the 3D fields
         - for u and v: compute integrated velocities, and eventually correct the horizontal transport
           i.e. remove the intergrated tranport and add the OGCM transport
    """

    # Create CROCO variables class for IBC variables
    crocovars = CrocoIBC()

    # Read and append croco grid
    crocovars.grid = CrocoGrid()
    crocovars.grid.read(config["IBC_Files"]["grd_file"])

    # Create class and add sigma parameters
    print(
        "  Read sigma grid parameters from [Sigma_params] : ",
        config["IBC_Sigma_params"],
    )
    for key, value in config["IBC_Sigma_params"].items():
        if isinstance(value, int):
            setattr(crocovars, key, value)
        elif isinstance(value, str) and value.isdigit():
            setattr(crocovars, key, int(value))
        else:
            setattr(crocovars, key, float(value))
    crocovars.Cs_r()
    crocovars.Cs_w()

    # Read chosen OGCM reader dictionnary
    print("  Read data type " + config["IBC_Options"]["input_reader"])
    dico = readers.lookvar("IBC", config["IBC_Options"]["input_reader"])

    # First deal with SSH
    input_file = select_file(config, var="ssh")
    myds = read_ds(input_file, dico, crocogrd=crocovars.grid)
    crocovars.zeta = get_ssh(myds, crocovars.grid, time=config["IBC_Options"]["tndx"])

    # Compute depth (z) of sigma coords for vertical interpolations (needs SSH)
    print(
        "  Compute depth of sigma coordinates (will be used for vertical interpolations)"
    )
    crocovars.z_rho = crocovars.scoord2z_r(zeta=crocovars.zeta)
    crocovars.z_w = crocovars.scoord2z_w(zeta=crocovars.zeta)

    # Deal with tracers
    for tracer in config["IBC_Options"]["tracers"]:
        input_file_tmp = select_file(config, var=tracer)
        # Check if the file is the same, and dataset is already open or open it
        if input_file_tmp != input_file:
            myds = read_ds(input_file_tmp, dico, crocogrd=crocovars.grid)
        # Get tracer
        _, mytracer = get_3dfield(
            myds,
            crocovars,
            tracer,
            Nzgoodmin=config["IBC_Options"]["Nzgoodmin"],
            time=config["IBC_Options"]["tndx"],
        )
        setattr(crocovars, tracer, mytracer)

    # Deal with u, v (vectors)
    for vel in ["u", "v"]:
        input_file_tmp = select_file(config, var=vel)
        # Check if the file is the same, and dataset is already open or open it
        if input_file_tmp != input_file:
            myds = read_ds(input_file_tmp, dico, crocogrd=crocovars.grid)
        # Get variable
        myvel, vel_sigma = get_3dfield(
            myds,
            crocovars,
            vel,
            Nzgoodmin=config["IBC_Options"]["Nzgoodmin"],
            time=config["IBC_Options"]["tndx"],
        )
        # Compute vertical integral of myvel on OGCM grid
        print("-- Compute " + vel + " integrated value over the water column from OGCM")
        depth_3d = myvel["depth"].broadcast_like(myvel)
        # Compute dz and pad to match shape
        dz = depth_3d.diff(dim="depth", label="lower")
        dz = dz.pad({"depth": (0, 1)}, mode="edge")
        # Force coordinate alignment
        dz = dz.assign_coords(depth=myvel["depth"])
        # Apply nan mask
        dz_masked = xr.where(myvel.isnull(), 0, dz)
        myvel_masked = myvel.fillna(0)
        # Weighted average
        velbar_ogcm = (myvel_masked * dz_masked).sum(dim="depth") / dz_masked.sum(
            dim="depth"
        )
        # Interpolate ubar, vbar from OGCM to CROCO grid
        velbar_ogcm_interp, Ngood = interp_horiz(velbar_ogcm, crocovars.grid)
        if vel == "u":
            u_ok = vel_sigma
            ubar_ogcm = velbar_ogcm_interp
        elif vel == "v":
            v_ok = vel_sigma
            vbar_ogcm = velbar_ogcm_interp
        # Correct horizontal velocities according to OGCM transport
        # i.e. remove the intergrated sigma tranport and add the OGCM transport
        if config["IBC_Options"]["conserv"] == 1:
            # compute integrated usigma, vsigma
            velbar_croco, _ = (
                sig_tools.vintegr(
                    vel_sigma,
                    crocovars.z_w,
                    crocovars.z_rho,
                    np.nan,
                    np.nan,
                )
                / crocovars.grid.h
            )
            # correct velocity according to transport in OGCM
            vel_corrected = (
                vel_sigma
                - velbar_croco
                + np.tile(velbar_ogcm_interp, (crocovars.z_rho.shape[0], 1, 1))
            )
            if vel == "u":
                u_ok = vel_corrected
                ubar_ogcm = velbar_ogcm_interp
            elif vel == "v":
                v_ok = vel_corrected
                vbar_ogcm = velbar_ogcm_interp

    # Rotation and put to u-points and v-points
    print("-- Eventually rotate according to grid angle, and put on u-v-points")
    cosa3d = np.tile(np.cos(crocovars.grid.angle), (np.shape(u_ok)[0], 1, 1))
    sina3d = np.tile(np.sin(crocovars.grid.angle), (np.shape(u_ok)[0], 1, 1))
    crocovars.u = grd_tools.rho2u(u_ok * cosa3d + v_ok * sina3d)
    crocovars.v = grd_tools.rho2v(v_ok * cosa3d - u_ok * sina3d)

    crocovars.ubar = grd_tools.rho2u(
        ubar_ogcm * np.cos(crocovars.grid.angle)
        + vbar_ogcm * np.sin(crocovars.grid.angle)
    )
    crocovars.vbar = grd_tools.rho2v(
        vbar_ogcm * np.cos(crocovars.grid.angle)
        - ubar_ogcm * np.sin(crocovars.grid.angle)
    )

    # Handle initial time
    crocovars.scrumt, crocovars.oceant, crocovars.tstart, crocovars.tend = (
        handle_time_ini(config)
    )

    return crocovars


def select_file(config, var=None):
    """
    Function to read select OGCM file to read

    Inputs :
        - config   : the config dict
    """
    # Select file to read
    input_prefix = (
        f"{config['IBC_Files']['input_dir']}{config['IBC_Files']['input_prefix']}"
    )
    input_dates = f"Y{config['IBC_Dates']['Yini']}M{config['IBC_Dates']['Mini']:02d}"
    if config["IBC_Files"]["multi_files"]:
        attr = "input_file_" + var
        input_file = (
            input_prefix
            + config["IBC_Files"][attr]
            + "."
            + input_dates
            + config["IBC_Files"]["input_extension"]
        )
    else:
        input_file = input_prefix + input_dates + config["IBC_Files"]["input_extension"]

    return input_file


def read_ds(input_file, dico, crocogrd=None):
    """
    Function to read an OGCM dataset, extract area around CROCO grid
    and put it in an InputData object

    Inputs :
        - input_file: the file where to read the data
        - dico      : the OGCM reader dict
        - crocogrd  : croco grid (to select the area of interest)
    Outputs :
        - An InputData object
    """
    # Read dataset and select area
    myds = InputData(dico=dico, input_file=input_file)
    myds.select_area(crocogrd)

    return myds


def get_var(myds, crocogrd=None, var=None, time=0):
    """
    Function to read an OGCM dataset, extract area around CROCO grid
    and put a variable in an InputData object

    Inputs :
        - myds      : the InputData object containing the data
        - crocogrd  : croco grid (to select the area of interest)
        - var       : the variable name
    Outputs :
        - An xarray dataarray containing the variables and lon, lat, (depth) coordinates
    """
    print("-- Get " + var + " from " + myds.input_file)
    # Read the data
    myvar = getattr(myds.ds, myds.dico[var]).isel(time=time)

    # Check the masked values within netcdf _FillValue, otherwise assume 0 is fill value
    if (
        "_FillValue" not in myvar.encoding
    ):  # If no FillValue in netcdf, assume 0 as value for the mask
        myvar = myvar.where(myvar != 0)
    else:
        fill_val = myvar.encoding["_FillValue"]
        myvar = myvar.where(myvar != fill_val)

    # Change dim names
    coord_names = list(myvar.drop_vars(myds.dico["time"]).coords)
    for key in coord_names:
        if key in (myds.dico["lonr"], myds.dico["lonu"], myds.dico["lonv"]):
            lonname = key
        elif key in (myds.dico["latr"], myds.dico["latu"], myds.dico["latv"]):
            latname = key
    if myvar.ndim == 3:
        depthname = myds.dico["depth"]
        myvar = myvar.rename({lonname: "lon", latname: "lat", depthname: "depth"})
    else:
        myvar = myvar.rename({lonname: "lon", latname: "lat"})
    myvar["lon"].attrs["units"] = "degrees_east"
    myvar["lat"].attrs["units"] = "degrees_north"

    return myvar


def get_ssh(myds, grid, time=0):
    """
    Manage ssh interpolation onto croco grid:
         - extract input data around croco grid,
         - interpolate ssh on croco horizontal grid
    """
    # Get ssh
    myvar = get_var(myds, crocogrd=grid, var="ssh", time=time)
    # Interpolate ssh
    print("-- Interpolate ssh")
    ssh, Ngood = interp_horiz(myvar, grid)

    return ssh


def get_3dfield(myds, crocovars, field, Nzgoodmin=4, time=0):
    """
    Manage tracer interpolation onto croco grid:
         - extract input data around croco grid,
         - for each z level, first interpolate tracer on croco horizontal grid,
         - concatenate all levels and add 2 levels (above and under) to avoid vertical extrapolation
         - then interpolate from z to sigma levels the 3D fields
    """
    # Get tracer
    myvar = get_var(myds, crocogrd=crocovars.grid, var=field, time=time)
    # Interpolate horizontally on each z level
    print("-- Interpolate " + field + " from OGCM to CROCO grid on each z level")
    vertvar, Z = interp_horiz_var3D(myvar, crocovars.grid, Nzgoodmin=Nzgoodmin)
    # z to sigma interpolation
    print("--Interpolate " + field + " on sigma levels")
    field_ok = sig_tools.ztosigma(vertvar, Z, crocovars.z_rho)
    # if field == "u":
    #     field_ok = sig_tools.ztosigma(vertvar, Z, grd_tools.rho2u(crocovars.z_rho))
    # elif field =="v":
    #     field_ok = sig_tools.ztosigma(vertvar, Z, grd_tools.rho2v(crocovars.z_rho))
    # else:
    #     field_ok = sig_tools.ztosigma(vertvar, Z, crocovars.z_rho)

    return myvar, field_ok


def handle_time_ini(config):
    ini_date_num = datetime(
        int(config["IBC_Dates"]["Yini"]),
        int(config["IBC_Dates"]["Mini"]),
        int(config["IBC_Dates"]["Dini"]),
        int(config["IBC_Dates"]["Hini"]),
    )
    ini_date_num = date2num(ini_date_num) + 0.5
    day_zero_num = datetime(
        int(config["IBC_Time_origin"]["Yorig"]),
        int(config["IBC_Time_origin"]["Morig"]),
        int(config["IBC_Time_origin"]["Dorig"]),
        int(config["IBC_Time_origin"]["Horig"]),
    )
    day_zero_num = date2num(day_zero_num)
    tstart = 0
    if ini_date_num != day_zero_num:
        tstart = ini_date_num - day_zero_num  # days
    scrumt = tstart * 3600 * 24  # convert in second
    oceant = tstart * 3600 * 24
    tend = 0.0
    return scrumt, oceant, tstart, tend
