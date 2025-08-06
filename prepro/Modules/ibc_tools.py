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
from collections import defaultdict
import sys

def print_memory():
    process = psutil.Process(os.getpid())
    print(f"Memory usage: {process.memory_info().rss / 1024 ** 2:.2f} MB")

def summarize_large_objects(min_size_mb=10, top_n=10):
    size_dict = defaultdict(float)
    for obj in gc.get_objects():
        try:
            size = sys.getsizeof(obj)
            if size > min_size_mb * 1024 ** 2:
                size_dict[type(obj).__name__] += size
        except Exception:
            pass
    sorted_sizes = sorted(size_dict.items(), key=lambda x: -x[1])
    print(f"\n🧠 Top {top_n} largest object types > {min_size_mb} MB:")
    for obj_type, total_bytes in sorted_sizes[:top_n]:
        print(f"{obj_type:20s}: {total_bytes / (1024 ** 2):.2f} MB")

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

    # Read croco grid
    crocogrd = CrocoGrid()
    crocogrd.read(config["IBC_Files"]["grd_file"])

    # Read chosen OGCM reader dictionnary
    print("  Read data type " + config["IBC_Options"]["input_reader"])
    dico = readers.lookvar("IBC", config["IBC_Options"]["input_reader"])

    # Create the list of datasets (if multi_files)
    list_datasets = []
    list_datasets.append(read_input_dataset_list(config, ibc="ini"))
    print("list datasets ", list_datasets)

    # Read datasets over the area of interest
    myds = []
    for input_file in list_datasets:
        myds.append(read_ds(input_file, dico, crocogrd, bry=None))

    # Create CROCO class for IBC variables
    crocovars = create_CrocoIBC(config)
    crocovars.grid = crocogrd
    crocovars.Cs_r()
    crocovars.Cs_w()

    start_time = time.time()
    # Compute all variables: ssh, tracers, u and v
    crocovars, _ = compute_ibc_core(
        config, myds, crocogrd, crocovars, time=config["IBC_Options"]["tndx"]
    )

    end_time = time.time()
    elapsed = end_time - start_time
    print(f"compute_ibc_core took {elapsed:.4f} seconds")

    # Create reference time
    reftime = np.datetime64(
        datetime(
            config["IBC_Time_origin"]["Yorig"],
            config["IBC_Time_origin"]["Morig"],
            config["IBC_Time_origin"]["Dorig"],
            config["IBC_Time_origin"]["Horig"],
        )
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

    # # Handle initial time
    # crocovars.scrumt, crocovars.oceant, crocovars.tstart, crocovars.tend = (
    #     handle_time_ini(config)
    # )

    # Save file
    datename = f"Y{config['IBC_Dates']['Yini']}M{config['IBC_Dates']['Mini']:02d}"
    filename = config["IBC_Files"]["ini_file"]
    filename = filename.replace(
        ".nc", f"_{config['IBC_Options']['input_reader']}_{datename}.nc"
    )

    crocovars.create_file(crocogrd, config, filename, ibc="ini")
    crocovars.fill_file(filename, config, ibc="ini")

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

    # Read croco grid
    crocogrd = CrocoGrid()
    crocogrd.read(config["IBC_Files"]["grd_file"])

    # Read chosen OGCM reader dictionnary
    print("  Read data type " + config["IBC_Options"]["input_reader"])
    dico = readers.lookvar("IBC", config["IBC_Options"]["input_reader"])

    # Create reference time
    # TODO read the time origin directly in the netcdf file no?? + if data are read with xarray, time origin is already correctly read....
    reftime = np.datetime64(
        datetime(
            config["IBC_Time_origin"]["Yorig"],
            config["IBC_Time_origin"]["Morig"],
            config["IBC_Time_origin"]["Dorig"],
            config["IBC_Time_origin"]["Horig"],
        )
    )

    # Create the list of datasets (if multi_files)
    list_datasets = read_input_dataset_list(config, ibc="bry")

    print('\n  Memory check before loop on bdy')
    print_memory()

    # Loop on boundaries
    obc_dict = config["IBC_Options"]["obc_dict"]
    indx_bry = 0
    for boundary, is_open in zip(obc_dict.keys(), obc_dict.values()):
        start_time = time.time()
        if is_open:
            print("\n  Processing boundary: ", boundary)
            # Read datasets over the area of interest
            myds_area = []
            for ds in list_datasets:
                myds_area.append(read_ds(ds, dico, crocogrd, bry=boundary))

            # Create time segments according to choice in bry_file_format
            timename = dico["time"]
            timedim = dico["time_dim"]
            segments, times = define_time_segments(config, myds_area[0].ds, timename)

            print('\n  Memory check before loop on segment')
            print_memory()

            # Loop through each segment
            indx_seg = 0
            for start, end in segments:
                print(f"\n  Processing: {start} → {end}")

                # Extract time slice of interest
                print("  Loading data...")
                #start_time = time.time()
                myds = []
                for ds in myds_area:
                    ds_tmp = extract_dataset_timeslice(
                        ds.ds, start, end, times, timename, timedim
                    )
                    myds.append(
                        InputData(
                            dico=ds.dico, input_file=ds.input_file, ds=ds_tmp #.load()
                        )
                    )
                
                print('\n  Memory check after loading data')
                print_memory()

                # checking time
                #end_time = time.time()
                #elapsed = end_time - start_time
                #print(f"loading data took {elapsed:.4f} seconds")

                # Create CROCO class for IBC variables
                crocovars = create_CrocoIBC(config)
                crocogrd_copy = copy.deepcopy(crocogrd)
                crocovars.grid = crocogrd_copy.select_boundary(boundary)
                crocovars.Cs_r()
                crocovars.Cs_w()

                print('\n  Memory check before loop on tt')
                print_memory()

                # Loop on each time
                timeline = getattr(getattr(myds[0].ds, dico["ssh"]), timename)
                for tt in range(len(timeline)):
                    readable_dt = timeline[tt].values.astype('M8[ms]').astype(datetime)
                    print("\n  Computing time:", readable_dt.strftime("%Y-%m-%d %H:%M:%S"))

                    # time checking
                    #start_time = time.time()

                    # select extrapolators if already computed in the previous time
                    if indx_seg == 0 and tt == 0:
                        extrap = None
                    else:
                        extrap = extrapolators

                    # Compute all variables: ssh, tracers, u and v
                    crocovars, extrapolators = compute_ibc_core(
                        config,
                        myds,
                        crocovars.grid,
                        crocovars,
                        extrapolators=extrap,
                        time=tt,
                    )

                    # time checking
                    #end_time = time.time()
                    #elapsed = end_time - start_time
                    #print(f"compute_ibc_core took {elapsed:.4f} seconds")

                    # put time in days
                    mytime = (
                        getattr(getattr(myds[0].ds, dico["ssh"]), timename)[tt]
                        - reftime
                    ) / np.timedelta64(1, "D")
                    crocovars.oceant.append(mytime)

                    print('\n  Memory check end of loop on tt')
                    print_memory()
                    print('\n  Top 5 large objects')
                    summarize_large_objects(10, 5)   # Top 5 types > 10 MB
                    print('\n  Objects larger than 50')
                    for name, obj in globals().items():
                        try:
                            size = sys.getsizeof(obj) / (1024 ** 2)
                            if size > 50:
                                print(f"{name:30s} | {type(obj).__name__:20s} | {size:.2f} MB")
                        except Exception:
                            pass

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
                if indx_bry == 0:
                    crocovars.create_file(crocogrd, config, filename, ibc=boundary)
                crocovars.fill_file(filename, config, ibc=boundary)
                indx_seg += 1

                print('\n  Memory check before cleaning')
                print_memory()
                
                for ds in myds:
                    del ds.ds
                del myds
                for var in ["zeta", "u", "v", "ubar", "vbar"] + config["IBC_Options"]["tracers"]:
                    if hasattr(crocovars, var):
                        delattr(crocovars, var)
                gc.collect()

                #del myds 
                #del crocovars
                #gc.collect()

                print('\n  Memory check after cleaning, end of loop on segment')
                print_memory()
                print('\n  Top 5 large objects')
                summarize_large_objects(10, 5)   # Top 5 types > 10 MB
                print('\n  Objects larger than 50')
                for name, obj in globals().items():
                    try:
                        size = sys.getsizeof(obj) / (1024 ** 2)
                        if size > 50:
                            print(f"{name:30s} | {type(obj).__name__:20s} | {size:.2f} MB")
                    except Exception:
                        pass

        indx_bry += 1
        end_time = time.time()
        elapsed = end_time - start_time
        print(f"boundary {boundary} took {elapsed:.4f} seconds")
    print("\n  Boundary creation done.")


def compute_ibc_core(config, myds, crocogrd, crocovars, extrapolators=None, time=0):

    if extrapolators is None:
        extrapolator_zeta = None
        extrapolator_trac = None
        extrapolators_uv = None
    else:
        extrapolator_zeta = extrapolators[0]
        extrapolator_trac = extrapolators[1]
        extrapolators_uv = extrapolators[2]

    indx_var = 0
    # Deal with SSH
    zeta, extrapolator_zeta = get_ssh(
        myds[indx_var], crocogrd, extrapolator=extrapolator_zeta, time=time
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
  
        mytracer, extrapolator_z = get_tracer(
            config,
            myds,
            z_rho,
            crocogrd,
            tracer,
            extrapolator=extrapolator_z,
            indx=indx_var,
            time=time,
        )

        getattr(crocovars, tracer).append(mytracer)
        if extrapolator_trac is None :
            extrapolator_trac.append(extrapolator_z)
        elif len(extrapolator_trac) <= indx_trac:
            extrapolator_trac.append(extrapolator_z)

        indx_trac += 1
        indx_var += 1

    # Deal with u, v (vectors)
    u, v, ubar, vbar, extrapolators_uv = get_uv(
        config,
        myds,
        z_rho,
        z_w,
        crocogrd,
        extrapolators=extrapolators_uv,
        indx=indx_var,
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


def read_input_dataset_list(config, ibc=None):
    def select_file(config, ibc=ibc, var=None):
        """
        Function to read select OGCM file to read

        Inputs :
            - config   : the config dict
        """
        # Select file(s) to read
        input_prefix = (
            f"{config['IBC_Files']['input_dir']}{config['IBC_Files']['input_prefix']}"
        )
        if config["IBC_Files"]["multi_files"]:
            attr = "input_file_" + var
            input_prefix = input_prefix + config["IBC_Files"][attr] + "."

        if ibc == "ini":
            input_dates = (
                f"Y{config['IBC_Dates']['Yini']}M{config['IBC_Dates']['Mini']:02d}"
            )
            input_file = (
                input_prefix + input_dates + config["IBC_Files"]["input_extension"]
            )
        elif ibc == "bry":
            input_file = sorted(
                glob.glob(input_prefix + "*" + config["IBC_Files"]["input_extension"])
            )
        else:
            raise ValueError("Unrecognized ibc key")

        return input_file

    list_datasets = []
    list_datasets.append(select_file(config, ibc=ibc, var="ssh"))
    if config["IBC_Files"]["multi_files"]:
        for tracer in config["IBC_Options"]["tracers"]:
            list_datasets.append(select_file(config, ibc=ibc, var=tracer))
        for vel in ["u", "v"]:
            list_datasets.append(select_file(config, ibc=ibc, var=vel))

    return list_datasets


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
    print("-- Get " + var)  # + " from " + myds.input_file)
    # Read the data
    myvar = getattr(myds.ds, myds.dico[var]).isel(time=time).load()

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


def get_ssh(myds, grid, extrapolator=None, time=0):
    """
    Manage ssh interpolation onto croco grid:
         - extract input data around croco grid,
         - interpolate ssh on croco horizontal grid
    """
    # Get ssh
    myvar = get_var(myds, crocogrd=grid, var="ssh", time=time)

    # Interpolate ssh
    print("  Interpolate ssh")
    ssh, nearest = interp_horiz(myvar, grid, prep_extrapolator=extrapolator)

    return ssh, nearest


def get_3dfield(myds, z_rho, crocogrd, field, Nzgoodmin=4, extrapolator=None, time=0):
    """
    Manage tracer interpolation onto croco grid:
         - extract input data around croco grid,
         - for each z level, first interpolate tracer on croco horizontal grid,
         - concatenate all levels and add 2 levels (above and under) to avoid vertical extrapolation
         - then interpolate from z to sigma levels the 3D fields
    """
    # Get tracer
    myvar = get_var(myds, crocogrd=crocogrd, var=field, time=time)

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


def get_tracer(
    config, myds, z_rho, crocogrd, tracer, extrapolator=None, indx=0, time=0
):
    """
    Function to interpolate tracers from OGCM to CROCO grid.
    What it doed:
        - for each z level, first interpolate variables on croco horizontal grid,
        - concatenate all levels and add 2 levels (above and under) to avoid vertical extrapolation
        - then interpolate from z to sigma levels the 3D fields
    """
    if len(myds) > 1:
        myds_trac = myds[indx]
    else:
        myds_trac = myds[0]
    # Get tracer
    _, mytracer, extrapolator_z = get_3dfield(
        myds_trac,
        z_rho,
        crocogrd,
        tracer,
        Nzgoodmin=config["IBC_Options"]["Nzgoodmin"],
        extrapolator=extrapolator,
        time=time,
    )

    return mytracer, extrapolator_z


def get_uv(config, myds, z_rho, z_w, crocogrd, extrapolators=None, indx=3, time=0):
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

    for vel in ["u", "v"]:
        indx += 1
        if len(myds) > 1:
            myds_uv = myds[indx]
        else:
            myds_uv = myds[0]

        # Get variable
        myvel, vel_sigma, extrapolator_uv = get_3dfield(
            myds_uv,
            z_rho,
            crocogrd,
            vel,
            Nzgoodmin=config["IBC_Options"]["Nzgoodmin"],
            extrapolator=extrapolator_uv,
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


def define_time_segments(config, ds, timename):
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

    # Extract dataset time axis
    times = getattr(ds, timename).values
    if not np.issubdtype(times.dtype, np.datetime64):
        raise ValueError("Dataset time coordinate is not datetime64")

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
            # segment: from 1st to last day of current month
            next_month = current + relativedelta(months=1)
            segment_end = next_month - timedelta(hours=1)
            segments.append((current, min(segment_end, date_end)))
            current = next_month

    elif date_fmt == "YEARLY":
        current = datetime(date_start.year, 1, 1, config["IBC_Dates"]["Hstart"])
        while current <= date_end:
            year = current.year
            months_available = [m for (y, m) in available_pairs if y == year]
            if not months_available:
                raise ValueError(f"  No data available for year {year}")
            segment_end = datetime(year, 12, 31, config["IBC_Dates"]["Hstart"])
            segments.append((current, min(segment_end, date_end)))
            current = current.replace(year=year + 1)
    elif date_fmt == "FULL":
        # check all months from start to end exist
        dt = date_start.replace(day=1)
        while dt <= date_end:
            if (dt.year, dt.month) not in available_pairs:
                raise ValueError(f"  Missing data for {dt.year}-{dt.month:02d}")
            dt += relativedelta(months=1)
        segments = [(date_start, date_end)]

    else:
        raise ValueError(
            f"  Invalid date_fmt: {date_fmt}. Choose from MONTHLY, YEARLY, FULL."
        )

    return segments, times


def extract_dataset_timeslice(myds, start, end, times, timename, timedim):
    # Convert start and end to numpy.datetime64 for consistency
    start_np = np.datetime64(start)
    end_np = np.datetime64(end)

    # Time slice selection
    sel = myds.sel({timename: slice(start_np, end_np)})
    times_sel = getattr(sel, timename).values
    if len(times_sel) == 0:
        raise ValueError(f"  No data found for segment {start} → {end}")

    #print("check swen times_sel", times_sel)
    
    # Determine time step (assuming regular spacing)
    if len(times) > 1:
        dt = times[1] - times[0]
        total_seconds = int(dt / np.timedelta64(1, 's'))
        days, rem = divmod(total_seconds, 86400)
        hours, rem = divmod(rem, 3600)
        minutes, seconds = divmod(rem, 60)
        print(f"  dt of input data is: {days}d {hours}h {minutes}m {seconds}s")
    else:
        dt = np.timedelta64(1, "m")  # fallback default if unknown
        total_seconds = int(dt / np.timedelta64(1, 's'))
        days, rem = divmod(total_seconds, 86400)
        hours, rem = divmod(rem, 3600)
        minutes, seconds = divmod(rem, 60)
        print(f"  Only one record in input data, dt is considered to be: {days}d {hours}h {minutes}m {seconds}s")

    # Find index of the start and end in the full times array
    #print("swen check start_np", start_np)
    #print("swen check end_np", end_np)

    start_idx = np.searchsorted(times, np.datetime64(start_np))
    end_idx = np.searchsorted(times, np.datetime64(end_np)) - 1

    #print("swen check start_idx", start_idx)
    #print("swen check end_idx", end_idx)

    # Add one step before if possible, else duplicate first timestep
    if start_idx == 0:
        print("  No earlier time step: duplicating first timestep")
        before = sel.isel({timedim: 0}).expand_dims(timedim)
        before[timename] = [times_sel[0] - dt]
    else:
        before = myds.isel({timedim: start_idx - 1}).expand_dims(timedim)

    # Add one step after if possible, else duplicate last timestep
    if end_idx > len(times) - 1:
        print("  No later time step: duplicating last timestep")
        after = sel.isel({timedim: -1}).expand_dims(timedim)
        after[timename] = [times_sel[-1] + dt]
    else:
        after = myds.isel({timedim: end_idx + 1}).expand_dims(timedim)

    print("swen check start_idx", before)
    print("swen check end_idx", after)

    # Combine and create final segment
    result = xr.concat([before, sel, after], dim=timedim)

    return result


# def handle_time_ini(config):
#     ini_date_num = datetime(
#         int(config["IBC_Dates"]["Yini"]),
#         int(config["IBC_Dates"]["Mini"]),
#         int(config["IBC_Dates"]["Dini"]),
#         int(config["IBC_Dates"]["Hini"]),
#     )
#     ini_date_num = date2num(ini_date_num) + 0.5
#     day_zero_num = datetime(
#         int(config["IBC_Time_origin"]["Yorig"]),
#         int(config["IBC_Time_origin"]["Morig"]),
#         int(config["IBC_Time_origin"]["Dorig"]),
#         int(config["IBC_Time_origin"]["Horig"]),
#     )
#     day_zero_num = date2num(day_zero_num)
#     tstart = 0
#     if ini_date_num != day_zero_num:
#         tstart = ini_date_num - day_zero_num  # days
#     scrumt = tstart * 3600 * 24  # convert in second
#     oceant = tstart * 3600 * 24
#     tend = 0.0
#     return scrumt, oceant, tstart, tend
