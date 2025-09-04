import numpy as np
import xarray as xr
from datetime import datetime, timedelta
from dateutil.relativedelta import relativedelta
import glob as glob
import Modules.readers as readers
from Modules.crocogrid import CrocoGrid
from Modules.crocoibc import CrocoIBC
from Modules.input_class import InputData
from Modules.interp_tools import interp_horiz, interp_horiz_var3D
import Modules.sigmagrid_tools as sig_tools
import Modules.Cgrid_transformation_tools as grd_tools
import time
import copy
import gc
import psutil
import os


def print_memory():
    process = psutil.Process(os.getpid())
    print(f"Memory usage: {process.memory_info().rss / 1024**2:.2f} MB")


def create_ini(config):
    """
    Function to create croco initial file. It is based on settings provided in a config dict.

    Manage initial conditions for : ssh, tracers, u and v.

    What it does:
         - reads the croco grid and the input data from input_reader,
         - extract input data around croco grid,
         - for each z level, first interpolate variables on croco horizontal grid,
         - concatenate all levels and add 2 levels (above and under) to avoid vertical extrapolation
         - then interpolate from z to sigma levels the 3D fields
         - for u and v: compute integrated velocities, and eventually correct the horizontal transport
           i.e. remove the intergrated tranport and add the OGCM transport
         - for u and v: move to u, v grids
    """

    start_time = time.time()

    # Read chosen OGCM reader dictionnary
    print("  Read data type " + config["IBC_Options"]["input_reader"])
    dico = readers.lookvar("IBC", config["IBC_Options"]["input_reader"])

    # Read croco grid
    crocogrd = CrocoGrid()
    crocogrd.read(config["IBC_Files"]["grd_file"])

    # Create reference time that will be used in croco_bry.nc
    reftime = np.datetime64(
        datetime(
            config["IBC_Time_origin"]["Yorig"],
            config["IBC_Time_origin"]["Morig"],
            config["IBC_Time_origin"]["Dorig"],
            config["IBC_Time_origin"]["Horig"],
        )
    )

    # Create the list of files (if multi files)
    list_files = read_input_file_list(config, ibc="ini")
    print("files list is: ", list_files)

    # Create CROCO class for IBC variables
    crocovars = create_CrocoIBC(config)
    crocovars.grid = crocogrd
    crocovars.Cs_r()
    crocovars.Cs_w()

    # Compute all variables: ssh, tracers, u and v
    crocovars, _ = compute_ibc_core(
        config,
        list_files[0],
        dico,
        crocovars.grid,
        crocovars,
        extrapolators=None,
        time=config["IBC_Options"]["ini_idx"],
    )

    ini_time = np.datetime64(
        datetime(
            int(config["IBC_Dates"]["Yini"]),
            int(config["IBC_Dates"]["Mini"]),
            int(config["IBC_Dates"]["Dini"]),
            int(config["IBC_Dates"]["Hini"]),
        )
    )

    # Compute tstart in days
    crocovars.tstart = (ini_time - reftime).astype("timedelta64[D]").astype(int)
    # Convert to seconds
    crocovars.scrumt.append(crocovars.tstart * 86400)
    crocovars.oceant.append(crocovars.tstart * 86400)
    crocovars.tend = 0.0

    # Save file
    datename = f"Y{config['IBC_Dates']['Yini']}M{config['IBC_Dates']['Mini']:02d}"
    filename = config["IBC_Files"]["ini_file"]
    filename = filename.replace(
        ".nc", f"_{config['IBC_Options']['input_reader']}_{datename}.nc"
    )

    crocovars.create_file(crocogrd, config, filename, ibc="ini")
    crocovars.fill_file(filename, config, ibc="ini")

    end_time = time.time()
    elapsed = end_time - start_time
    print(f"create ini took {elapsed:.4f} seconds")

    return crocovars


def create_bry(config):
    """
    Function to create croco boundary file. It is based on settings provided in a config dict.

    Manage boundary conditions for : ssh, tracers, u and v.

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

    start_time = time.time()

    # Read chosen OGCM reader dictionnary
    print("  Read data type " + config["IBC_Options"]["input_reader"])
    dico = readers.lookvar("IBC", config["IBC_Options"]["input_reader"])

    # Read croco grid
    crocogrd = CrocoGrid()
    crocogrd.read(config["IBC_Files"]["grd_file"])

    # Create reference time that will be used in croco_bry.nc
    reftime = np.datetime64(
        datetime(
            config["IBC_Time_origin"]["Yorig"],
            config["IBC_Time_origin"]["Morig"],
            config["IBC_Time_origin"]["Dorig"],
            config["IBC_Time_origin"]["Horig"],
        )
    )

    # Create the list of datasets
    list_files = read_input_file_list(config, ibc="bry")
    # print("files list is: ", list_files)

    # Read the full times available
    # The data will then be read, then for each file to avoid memory issues.
    time_per_file = []
    file_per_time = []

    for file in list_files[
        0
    ]:  # only takes the first variable list if variables in separate files
        with xr.open_dataset(file, decode_times=True) as ds:
            times_file = ds[dico["time"]].values
            time_per_file.append(times_file)
            file_per_time.extend([file] * len(times_file))

    all_times = np.concatenate(time_per_file)
    sorted_indices = np.argsort(all_times)
    times = all_times[sorted_indices]
    files_for_times = np.array(file_per_time)[sorted_indices]

    # Define time segments to be processed
    segments, segments_indices, segments_times = define_time_segments(config, times)
    print("  Time segments are: ")
    for s, s_indx in zip(segments, segments_indices):
        print(f"    {s}, {s_indx}")

    # Loop on boundaries
    indx_bry = 0
    for boundary, is_open in zip(
        config["IBC_Options"]["obc_dict"].keys(),
        config["IBC_Options"]["obc_dict"].values(),
    ):
        if is_open:
            print("\n  Processing boundary: ", boundary)

            print("\n  Memory check before loop on segments")
            print_memory()

            # Loop through each segment
            indx_seg = 0
            extrapolators = None
            for start, end in segments:
                print(f"\n  Processing: {start} → {end}")

                # Create CROCO class for IBC variables
                crocovars = create_CrocoIBC(config)
                crocogrd_copy = copy.deepcopy(crocogrd)
                crocovars.grid = crocogrd_copy.select_boundary(boundary)
                crocovars.Cs_r()
                crocovars.Cs_w()

                # Loop on each time
                indx_tt = 0
                for tt in segments_indices[indx_seg]:
                    readable_dt = times[tt].astype("M8[ms]").astype(datetime)
                    print(
                        "\n  Computing time:", readable_dt.strftime("%Y-%m-%d %H:%M:%S")
                    )

                    # select extrapolators if already computed in the previous time
                    if indx_seg == 0 and indx_tt == 0:
                        extrap = None
                    else:
                        extrap = extrapolators

                    myfile = files_for_times[tt]
                    # Compute all variables: ssh, tracers, u and v
                    crocovars, extrapolators = compute_ibc_core(
                        config,
                        myfile,
                        dico,
                        crocovars.grid,
                        crocovars,
                        extrapolators=extrap,
                        time=times[tt],
                    )

                    # put time in days
                    mytime = (
                        segments_times[indx_seg][indx_tt] - reftime
                    ) / np.timedelta64(1, "D")
                    crocovars.oceant.append(mytime)
                    indx_tt += 1

                # put var as numpy arrays
                varlist = config["IBC_Options"]["tracers"].copy()
                for var in ["zeta", "u", "v", "ubar", "vbar"]:
                    varlist.append(var)
                for var in varlist:
                    setattr(crocovars, var, np.stack(getattr(crocovars, var), axis=0))

                # Generate filename
                date_fmt = config["IBC_Files"]["bry_file_format"]
                if date_fmt.upper() == "MONTHLY":
                    datename = f"Y{start.year}M{start.month:02d}"
                elif date_fmt.upper() == "YEARLY":
                    datename = f"Y{start.year}"
                elif date_fmt.upper() == "FULL":
                    datename = ""
                else:
                    raise ValueError(
                        f"Invalid date_fmt: {date_fmt}. Choose from MONTHLY, YEARLY, FULL."
                    )

                # Save file
                print("\n  Writing boundary: ", boundary)
                filename = config["IBC_Files"]["bry_file"]
                filename = filename.replace(
                    ".nc", f"_{config['IBC_Options']['input_reader']}_{datename}.nc"
                )
                # create file at first bry
                if indx_bry == 0:
                    print("\n  Create bry file at first bry")
                    crocovars.create_file(crocogrd, config, filename, ibc=boundary)
                # fill file
                crocovars.fill_file(filename, config, ibc=boundary)

                indx_seg += 1
                del crocovars
                gc.collect()
                # print("crocovars temp : ", crocovars.temp)
                # exit()

                print("\n  Memory check end loop on segment")
                print_memory()

            indx_bry += 1

        else:
            print(f"\n  Boundary {boundary} is closed, skipping it.")

        print("\n  Memory check end loop on bdy")
        print_memory()

    print("\n  Boundary creation done.")
    end_time = time.time()
    elapsed = end_time - start_time
    print(f"boundary creation took {elapsed:.4f} seconds")


def compute_ibc_core(
    config, input_file, dico, crocogrd, crocovars, extrapolators=None, time=0
):
    input_files_trac = []
    if config["IBC_Files"]["multi_files"]:
        input_file_ssh = input_file
        indx_trac = 1
        for tracer in config["IBC_Options"]["tracers"]:
            input_trac = "input_file_" + tracer
            new_filename = input_file.replace(
                config["IBC_Files"]["input_file_ssh"], config["IBC_Files"][input_trac]
            )
            input_files_trac.append(new_filename)
            indx_trac += 1
        filename_u = input_file.replace(
            config["IBC_Files"]["input_file_ssh"], config["IBC_Files"]["input_file_u"]
        )
        filename_v = input_file.replace(
            config["IBC_Files"]["input_file_ssh"], config["IBC_Files"]["input_file_v"]
        )
        input_files_uv = [filename_u, filename_v]
    else:
        input_file_ssh = input_file
        for tracer in config["IBC_Options"]["tracers"]:
            input_files_trac.append(input_file)
        input_files_uv = [input_file, input_file]

    if extrapolators is None:
        extrapolator_zeta = None
        extrapolator_trac = None
        extrapolators_uv = None
    else:
        extrapolator_zeta = extrapolators[0]
        extrapolator_trac = extrapolators[1]
        extrapolators_uv = extrapolators[2]

    # Deal with SSH
    myvar = get_var(input_file_ssh, dico, "ssh", crocogrd, time=time)
    print("  Interpolate ssh")
    zeta, extrapolator_zeta = interp_horiz(
        myvar, crocogrd, prep_extrapolator=extrapolator_zeta
    )
    crocovars.zeta.append(zeta)

    # Compute depth (z) of sigma coords for vertical interpolations (needs SSH)
    z_rho = crocovars.scoord2z_r(zeta=zeta)
    z_w = crocovars.scoord2z_w(zeta=zeta)

    # Deal with tracers
    indx_trac = 0
    for tracer in config["IBC_Options"]["tracers"]:
        if extrapolator_trac is None:
            extrapolator_z = None
            extrapolator_trac = []
        elif len(extrapolator_trac) <= indx_trac:
            extrapolator_z = None
        else:
            extrapolator_z = extrapolator_trac[indx_trac]

        _, mytracer, extrapolator_z = get_3dfield(
            input_files_trac[indx_trac],
            dico,
            z_rho,
            crocogrd,
            tracer,
            Nzgoodmin=config["IBC_Options"]["Nzgoodmin"],
            extrapolator=extrapolator_z,
            time=time,
        )

        getattr(crocovars, tracer).append(mytracer)
        if extrapolator_trac is None:
            extrapolator_trac.append(extrapolator_z)
        elif len(extrapolator_trac) <= indx_trac:
            extrapolator_trac.append(extrapolator_z)

        indx_trac += 1

    # Deal with u, v (vectors)
    u, v, ubar, vbar, extrapolators_uv = get_uv(
        config,
        input_files_uv,
        dico,
        z_rho,
        z_w,
        crocogrd,
        extrapolators=extrapolators_uv,
        time=time,
    )
    crocovars.u.append(u)
    crocovars.v.append(v)
    crocovars.ubar.append(ubar)
    crocovars.vbar.append(vbar)

    extrapolators = (extrapolator_zeta, extrapolator_trac, extrapolators_uv)

    return crocovars, extrapolators


def create_CrocoIBC(config):
    """
    Common function to ini and bry to initiate CrocoIBC class:
      - initialize
      - add Sigma Params
    """
    crocovars = CrocoIBC()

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

    return crocovars


def read_input_file_list(config, ibc=None):
    """
    Function to select OGCM file to read

    Inputs :
        - config   : the config dict
    Returns:
        - a list of path/file names.
        If variables are stored in different files,
        returns a list of lists per variable of path/file names
    """

    def select_file(config, ibc=ibc, var=None):
        input_prefix = (
            f"{config['IBC_Files']['input_dir']}{config['IBC_Files']['input_prefix']}"
        )
        if config["IBC_Files"]["multi_files"]:
            attr = "input_file_" + var
            input_prefix = input_prefix + config["IBC_Files"][attr] + "."

        if ibc == "ini":
            # input_dates = (
            #     f"Y{config['IBC_Dates']['Yini']}M{config['IBC_Dates']['Mini']:02d}"
            # )
            input_file = (
                input_prefix
                + config["IBC_Options"]["ini_filedate"]
                + config["IBC_Files"]["input_extension"]
            )
        elif ibc == "bry":
            input_file = sorted(
                glob.glob(input_prefix + "*" + config["IBC_Files"]["input_extension"])
            )
        else:
            raise ValueError("Unrecognized ibc key")

        return input_file

    list_files = []
    list_files.append(select_file(config, ibc=ibc, var="ssh"))
    if config["IBC_Files"]["multi_files"]:
        for tracer in config["IBC_Options"]["tracers"]:
            list_files.append(select_file(config, ibc=ibc, var=tracer))
        for vel in ["u", "v"]:
            list_files.append(select_file(config, ibc=ibc, var=vel))

    return list_files


def read_ds(input_file, dico, crocogrd, bry=None):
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
    myds.select_area(crocogrd, bry=bry)

    return myds


def get_var(input_file, dico, var, crocogrd, time=0):
    """
    Function to read one variable in the area of interest, at one time step, and put it with standard coordinates.
    In details, the funciton:
        - read an OGCM file, put it in an InputData object,
        - extract area around CROCO grid,
        - extract one variable for one time,
        - rename coordinates

    Inputs :
        - input_file: the OGCM input file to read
        - dico      : the dictionnary (reader) to retrieve var/coord names
        - var       : the variable name
        - crocogrd  : croco grid (to select the area of interest)
        - time      : time to extract

    Outputs :
        - An xarray data array containing the variable and lon, lat, (depth) coordinates
    """
    print("-- Get " + var + " from " + input_file)

    # Read dataset over the area and time slice of interest
    my_inp = InputData(dico=dico, input_file=input_file)
    my_inp.select_area(crocogrd)
    if isinstance(time, int):
        # if time==0:
        myvar = getattr(my_inp.ds, dico[var]).isel({dico["time_dim"]: time})
    else:
        myvar = getattr(my_inp.ds, dico[var]).sel({dico["time"]: time})

    # Check the masked values within netcdf _FillValue, otherwise assume 0 is fill value
    if (
        "_FillValue" not in myvar.encoding
    ):  # If no FillValue in netcdf, assume 0 as value for the mask
        myvar = myvar.where(myvar != 0)
    else:
        fill_val = myvar.encoding["_FillValue"]
        myvar = myvar.where(myvar != fill_val)

    # Change dim names
    coord_names = list(myvar.drop_vars(dico["time"]).coords)
    for key in coord_names:
        if key in (dico["lonr"], dico["lonu"], dico["lonv"]):
            lonname = key
        elif key in (dico["latr"], dico["latu"], dico["latv"]):
            latname = key
    if myvar.ndim == 3:
        depthname = dico["depth"]
        myvar = myvar.rename({lonname: "lon", latname: "lat", depthname: "depth"})
    else:
        myvar = myvar.rename({lonname: "lon", latname: "lat"})
    myvar["lon"].attrs["units"] = "degrees_east"
    myvar["lat"].attrs["units"] = "degrees_north"

    return myvar


def get_3dfield(
    input_file, dico, z_rho, crocogrd, field, Nzgoodmin=4, extrapolator=None, time=0
):
    """
    Manage tracer interpolation onto croco grid:
         - extract input data around croco grid,
         - for each z level, first interpolate tracer on croco horizontal grid,
         - concatenate all levels and add 2 levels (above and under) to avoid vertical extrapolation
         - then interpolate from z to sigma levels the 3D fields
    """
    # Get tracer
    myvar = get_var(input_file, dico, field, crocogrd, time=time)

    # Interpolate horizontally on each z level
    print("  Interpolate " + field + " from OGCM to CROCO grid on each z level")
    vertvar, Z, extrapolator_z = interp_horiz_var3D(
        myvar, crocogrd, Nzgoodmin=Nzgoodmin, prep_extrapolator=extrapolator
    )

    # z to sigma interpolation
    print("  Interpolate " + field + " on sigma levels")
    field_ok = sig_tools.ztosigma(vertvar, Z, z_rho)

    # OLD VERSION # TODO to be discussed... if shift to  u/v should be done before/after interp
    # if field == "u":
    #     field_ok = sig_tools.ztosigma(vertvar, Z, grd_tools.rho2u(crocovars.z_rho))
    # elif field =="v":
    #     field_ok = sig_tools.ztosigma(vertvar, Z, grd_tools.rho2v(crocovars.z_rho))
    # else:
    #     field_ok = sig_tools.ztosigma(vertvar, Z, crocovars.z_rho)

    return myvar, field_ok, extrapolator_z


def get_uv(config, input_files, dico, z_rho, z_w, crocogrd, extrapolators=None, time=0):
    """
    Function to interpolate u and v from OGCM to CROCO grid.
    What it doed:
        - for each z level, first interpolate variables on croco horizontal grid,
        - concatenate all levels and add 2 levels (above and under) to avoid vertical extrapolation
        - then interpolate from z to sigma levels the 3D fields
        - for u and v: compute integrated velocities, and eventually correct the horizontal transport
        i.e. remove the intergrated tranport and add the OGCM transport
        - move to u, v grids
    """

    def compute_velbar_ogcm(myvel):
        # Compute vertical integral of myvel on OGCM grid
        print("  Compute integrated value over the water column from OGCM")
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

        return velbar_ogcm

    if extrapolators is None:
        extrapolator_uv = None
        extrapolator_velbar = None
    else:
        extrapolator_uv = extrapolators[0]
        extrapolator_velbar = extrapolators[-1]

    indx_u = 0
    for vel in ["u", "v"]:
        # Get variable
        myvel, vel_sigma, extrapolator_uv = get_3dfield(
            input_files[indx_u],
            dico,
            z_rho,
            crocogrd,
            vel,
            Nzgoodmin=config["IBC_Options"]["Nzgoodmin"],
            extrapolator=None,  # extrapolator_uv, # TODO here extrapolator forced to None, otherwise issues... probably due to extrap on 0
            time=time,
        )

        # Compute ubar_ogcm
        velbar_ogcm = compute_velbar_ogcm(myvel)

        # Interpolate ubar, vbar from OGCM to CROCO grid
        velbar_ogcm_interp, extrapolator_velbar = interp_horiz(
            velbar_ogcm, crocogrd, prep_extrapolator=extrapolator_velbar
        )

        # Correct horizontal velocities according to OGCM transport
        # i.e. remove the intergrated sigma tranport and add the OGCM transport
        if config["IBC_Options"]["conserv"] == 1:
            # compute integrated usigma, vsigma
            velbar_croco, _ = (
                sig_tools.vintegr(
                    vel_sigma,
                    z_w,
                    z_rho,
                    np.nan,
                    np.nan,
                )
                / crocogrd.h
            )
            # correct velocity according to transport in OGCM
            vel_corrected = (
                vel_sigma
                - velbar_croco
                + np.tile(velbar_ogcm_interp, (z_rho.shape[0], 1, 1))
            )
            if vel == "u":
                u_ok = vel_corrected
                ubar_ogcm = velbar_ogcm_interp
            elif vel == "v":
                v_ok = vel_corrected
                vbar_ogcm = velbar_ogcm_interp
        else:
            if vel == "u":
                u_ok = vel_sigma
                ubar_ogcm = velbar_ogcm_interp
            elif vel == "v":
                v_ok = vel_sigma
                vbar_ogcm = velbar_ogcm_interp
        indx_u += 1

    # Rotation and put to u-points and v-points
    print("  Eventually rotate according to grid angle, and put on u-v-points")
    cosa3d = np.tile(np.cos(crocogrd.angle), (np.shape(u_ok)[0], 1, 1))
    sina3d = np.tile(np.sin(crocogrd.angle), (np.shape(u_ok)[0], 1, 1))
    u_final = grd_tools.rho2u(u_ok * cosa3d + v_ok * sina3d)
    v_final = grd_tools.rho2v(v_ok * cosa3d - u_ok * sina3d)

    ubar_final = grd_tools.rho2u(
        ubar_ogcm * np.cos(crocogrd.angle) + vbar_ogcm * np.sin(crocogrd.angle)
    )
    vbar_final = grd_tools.rho2v(
        vbar_ogcm * np.cos(crocogrd.angle) - ubar_ogcm * np.sin(crocogrd.angle)
    )

    extrapolators = (extrapolator_uv, extrapolator_velbar)

    return u_final, v_final, ubar_final, vbar_final, extrapolators


# TODO : old version with variables first put to u,v grid and then integrated.
# in the end it gives very close results.
# I suggest to keep the new version, that avoids several grid transformations
def get_uv_old(
    config, input_files, dico, z_rho, z_w, crocogrd, extrapolators=None, time=0
):
    """
    Function to interpolate u and v from OGCM to CROCO grid.
    What it doed:
        - for each z level, first interpolate variables on croco horizontal grid,
        - concatenate all levels and add 2 levels (above and under) to avoid vertical extrapolation
        - then interpolate from z to sigma levels the 3D fields
        - for u and v: compute integrated velocities, and eventually correct the horizontal transport
        i.e. remove the intergrated tranport and add the OGCM transport
        - move to u, v grids
    """

    def compute_velbar_ogcm(myvel):
        # Compute vertical integral of myvel on OGCM grid
        print("  Compute integrated value over the water column from OGCM")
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

        return velbar_ogcm

    if extrapolators is None:
        extrapolator_uv = None
        extrapolator_velbar = None
    else:
        extrapolator_uv = extrapolators[0]
        extrapolator_velbar = extrapolators[-1]

    indx_u = 0
    for vel in ["u", "v"]:
        myvar = get_var(input_files[indx_u], dico, vel, crocogrd, time=time)

        # Compute ubar_ogcm
        velbar_ogcm = compute_velbar_ogcm(myvar)
        # Interpolate ubar, vbar from OGCM to CROCO grid
        velbar_ogcm_interp, extrapolator_velbar = interp_horiz(
            velbar_ogcm, crocogrd, prep_extrapolator=extrapolator_velbar
        )

        # Interpolate horizontally on each z level
        print("  Interpolate " + vel + " from OGCM to CROCO grid on each z level")
        vertvar, Z, extrapolator_z = interp_horiz_var3D(
            myvar,
            crocogrd,
            Nzgoodmin=config["IBC_Options"]["Nzgoodmin"],
            prep_extrapolator=None,
        )

        if vel == "u":
            u_z = vertvar
            ubar_ogcm = velbar_ogcm_interp
        elif vel == "v":
            v_z = vertvar
            vbar_ogcm = velbar_ogcm_interp

        indx_u += 1

    # to u,v grid and angle
    ubar_ogcm_uv = grd_tools.rho2u(
        ubar_ogcm * np.cos(crocogrd.angle) + vbar_ogcm * np.sin(crocogrd.angle)
    )
    vbar_ogcm_uv = grd_tools.rho2v(
        vbar_ogcm * np.cos(crocogrd.angle) - ubar_ogcm * np.sin(crocogrd.angle)
    )

    cosa3d = np.tile(np.cos(crocogrd.angle), (np.shape(u_z)[0], 1, 1))
    sina3d = np.tile(np.sin(crocogrd.angle), (np.shape(u_z)[0], 1, 1))

    u_ok = grd_tools.rho2u(u_z * cosa3d + v_z * sina3d)
    v_ok = grd_tools.rho2v(v_z * cosa3d - u_z * sina3d)

    # z to sigma interpolation
    print("  Interpolate on sigma levels")
    u_sigma = sig_tools.ztosigma(u_ok, Z, grd_tools.rho2u(z_rho))
    v_sigma = sig_tools.ztosigma(v_ok, Z, grd_tools.rho2v(z_rho))

    print("verif swen conserv : ", config["IBC_Options"]["conserv"])
    if config["IBC_Options"]["conserv"] == 1:
        print("verif swen in loop")
        ubar, _ = sig_tools.vintegr(
            u_sigma, grd_tools.rho2u(z_w), grd_tools.rho2u(z_rho), np.nan, np.nan
        ) / grd_tools.rho2u(crocogrd.h)
        vbar, _ = sig_tools.vintegr(
            v_sigma, grd_tools.rho2v(z_w), grd_tools.rho2v(z_rho), np.nan, np.nan
        ) / grd_tools.rho2v(crocogrd.h)

        u_sigma = u_sigma - ubar
        u_sigma = u_sigma + np.tile(ubar_ogcm_uv, (z_rho.shape[0], 1, 1))
        v_sigma = v_sigma - vbar
        v_sigma = v_sigma + np.tile(vbar_ogcm_uv, (z_rho.shape[0], 1, 1))

    extrapolators = (extrapolator_uv, extrapolator_velbar)

    return u_sigma, v_sigma, ubar_ogcm_uv, vbar_ogcm_uv, extrapolators


def define_time_segments(config, times):
    def search_realtimes(times, start, end):
        # Convert to np.datetime64
        start_np = np.datetime64(start)
        end_np = np.datetime64(end)
        # Find indices in the time array
        start_idx = np.searchsorted(times, start_np, side="left")
        end_idx = np.searchsorted(times, end_np, side="left") - 1
        # Use the actual timestamps from the array
        segment_start = times[start_idx].astype("M8[ms]").astype(datetime)
        segment_end = times[end_idx].astype("M8[ms]").astype(datetime)

        return segment_start, segment_end

    # Define start and end datetime
    date_start = datetime(
        config["IBC_Dates"]["Ystart"],
        config["IBC_Dates"]["Mstart"],
        config["IBC_Dates"]["Dstart"],
        config["IBC_Dates"]["Hstart"],
    )
    date_end = datetime(
        config["IBC_Dates"]["Yend"],
        config["IBC_Dates"]["Mend"],
        config["IBC_Dates"]["Dend"],
        config["IBC_Dates"]["Hend"],
    )

    # Convert times to (year, month) for checking
    times_years = (
        times.astype("datetime64[Y]").astype(int) + 1970
    )  # astype(int)), returns number of years since 1970 (the Unix epoch).
    times_months = times.astype("datetime64[M]").astype(int) % 12 + 1
    available_pairs = set(zip(times_years, times_months))

    print(
        "\n  Time range to be processed: ",
        np.datetime64(date_start),
        "-",
        np.datetime64(date_end),
    )
    print(
        "  Years/months available are: ",
        ", ".join(f"{y:04d}-{m:02d}" for y, m in available_pairs),
    )

    # Determine time step (assuming regular spacing)
    if len(times) > 1:
        dt64 = times[1] - times[0]
        dt_seconds = int(dt64 / np.timedelta64(1, "s"))
        dt = timedelta(seconds=dt_seconds)
        print(f"  dt of input data is: {dt}")
        # days, rem = divmod(dt_seconds, 86400)
        # hours, rem = divmod(rem, 3600)
        # minutes, seconds = divmod(rem, 60)
        # print(f"  dt of input data is: {days}d {hours}h {minutes}m {seconds}s")
    else:
        dt = timedelta(days=1)  # fallback default if unknown
        print("  Only one record, default dt = 1 day")

    # Generate time slices based on format
    date_fmt = config["IBC_Files"]["bry_file_format"].upper()
    print("  Requested output format is: ", date_fmt)
    segments = []

    if date_fmt == "MONTHLY":
        current = date_start.replace(day=1, hour=config["IBC_Dates"]["Hstart"])
        while current <= date_end:
            year, month = current.year, current.month
            if (year, month) not in available_pairs:
                raise ValueError(f"  Missing data for {year}-{month:02d}")

            next_month = current + relativedelta(months=1)
            segment_start, segment_end = search_realtimes(times, current, next_month)
            segments.append((segment_start, segment_end))
            current = next_month

    elif date_fmt == "YEARLY":
        current = datetime(date_start.year, 1, 1, config["IBC_Dates"]["Hstart"])
        while current <= date_end:
            year = current.year
            months_available = [m for (y, m) in available_pairs if y == year]
            if not months_available:
                raise ValueError(f"  No data available for year {year}")

            next_year = datetime(year + 1, 1, 1, config["IBC_Dates"]["Hstart"])
            segment_start, segment_end = search_realtimes(times, current, next_year)
            segments.append((segment_start, segment_end))
            current = next_year

    elif date_fmt == "FULL":
        # check all months from start to end exist
        mydate = date_start.replace(day=1)
        while mydate <= date_end:
            if (mydate.year, mydate.month) not in available_pairs:
                raise ValueError(f"  Missing data for {mydate.year}-{mydate.month:02d}")
            mydate += relativedelta(months=1)

        segment_start, segment_end = search_realtimes(times, date_start, date_end)
        segments = [(segment_start, segment_end)]

    else:
        raise ValueError(
            f"  Invalid date_fmt: {date_fmt}. Choose from MONTHLY, YEARLY, FULL."
        )

    # Build final list of segments with indices
    segments_indices = []
    segments_times = []
    for start, end in segments:
        start_np = np.datetime64(start)
        end_np = np.datetime64(end)

        start_idx = np.searchsorted(times, start_np)
        end_idx = np.searchsorted(times, end_np)

        full_indices = np.arange(start_idx, end_idx + 1)
        # Add one step before if possible, else duplicate first timestep
        if start_idx == 0:
            print(f"  No earlier time step for time {start}: duplicating {start}")
            full_indices = np.concatenate(([0], full_indices))
        else:
            full_indices = np.concatenate(([start_idx - 1], full_indices))

        # Add one step after if possible, else duplicate last timestep
        if end_idx >= len(times) - 1:
            print(f"  No later time step for time {end}: duplicating {end}")
            full_indices = np.concatenate((full_indices, [full_indices[-1]]))
        else:
            full_indices = np.concatenate((full_indices, [end_idx + 1]))

        segments_indices.append(full_indices)

        # finally get the wanted times
        dt_np = np.timedelta64(
            int(dt.total_seconds()), "s"
        )  # if dt was datetime.timedelta
        seg_times = []
        for ind in full_indices:
            seg_times.append(times[ind].astype("datetime64[ms]"))
        # Adjust first time if it's a duplicate of the next one
        if full_indices[0] == full_indices[1]:
            seg_times[0] = seg_times[1] - dt_np
        # Adjust last time if it's a duplicate of the previous one
        if full_indices[-1] == full_indices[-2]:
            seg_times[-1] = seg_times[-2] + dt_np

        segments_times.append(seg_times)

    return segments, segments_indices, segments_times
