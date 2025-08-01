import numpy as np
import xarray as xr
from datetime import datetime, timedelta
from pylab import date2num
from dateutil.relativedelta import relativedelta
import glob as glob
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

    # Compute all variables: ssh, tracers, u and v
    print("myds is ", myds)
    print("myds[0] is ", myds[0])
    crocovars = compute_ibc_core(
        config, myds, crocogrd, crocovars, time=config["IBC_Options"]["tndx"]
    )

    # Handle initial time
    crocovars.scrumt, crocovars.oceant, crocovars.tstart, crocovars.tend = (
        handle_time_ini(config)
    )

    datename = f"Y{config['IBC_Dates']['Yini']}M{config['IBC_Dates']['Mini']:02d}"
    crocovars.save(config, datename, ibc="ini")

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

    # Loop on boundaries
    obc_dict = config["IBC_Options"]["obc_dict"]
    print(obc_dict)
    for boundary, is_open in zip(obc_dict.keys(), obc_dict.values()):
        if is_open:
            # Read datasets over the area of interest
            myds_area = []
            for ds in list_datasets:
                myds_area.append(read_ds(ds, dico, crocogrd, bry=boundary))

            # Create time segments according to choice in bry_file_format
            timename = dico["time"]
            timedim = dico["time_dim"]
            segments, times = define_time_segments(config, myds_area[0].ds, timename)

            # Loop through each segment
            for start, end in segments:
                print(f"  Processing: {start} → {end}")

                # Extract time slice of interest
                myds = []
                for ds in myds_area:
                    myds.append(
                        extract_dataset_timeslice(
                            ds.ds, start, end, times, timename, timedim
                        )
                    )

                # Create CROCO class for IBC variables
                crocovars = create_CrocoIBC(config)
                crocovars.grid = crocogrd
                crocovars.Cs_r()
                crocovars.Cs_w()

                # Loop on each time
                for tt in range(len(getattr(getattr(myds[0], dico["ssh"]), timename))):
                    # Compute all variables: ssh, tracers, u and v
                    crocovars = compute_ibc_core(
                        config,
                        myds,
                        crocogrd,
                        crocovars,
                        time=config["IBC_Options"]["tndx"],
                    )

                    mytime = (getattr(getattr(myds[0], dico["ssh"]), timename)[tt] - reftime) / np.timedelta64(
                        1, "D"
                    )
                    crocovars.oceant.append(mytime)

                varlist = config["IBC_Options"]["tracers"]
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

                # Handle time
                crocovars.scrumt, crocovars.oceant, crocovars.tstart, crocovars.tend = (
                    handle_time_ini(config)
                )
                crocovars.save(config, datename, ibc="bry")


def compute_ibc_core(config, myds, crocogrd, crocovars, time=0):
    # Deal with SSH
    indx = 0
    zeta = get_ssh(myds[indx], crocogrd, time=time)
    crocovars.zeta.append(zeta)

    # Compute depth (z) of sigma coords for vertical interpolations (needs SSH)
    z_rho = crocovars.scoord2z_r(zeta=zeta)
    z_w = crocovars.scoord2z_w(zeta=zeta)

    # Deal with tracers
    for tracer in config["IBC_Options"]["tracers"]:
        indx += 1
        mytracer = get_tracer(
            config, myds, z_rho, crocogrd, tracer, indx=indx, time=time
        )
        getattr(crocovars, tracer).append(mytracer)

    # Deal with u, v (vectors)
    u, v, ubar, vbar = get_uv(config, myds, z_rho, z_w, crocogrd, indx=indx, time=time)
    crocovars.u.append(u)
    crocovars.v.append(v)
    crocovars.ubar.append(ubar)
    crocovars.vbar.append(vbar)

    return crocovars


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


def get_3dfield(myds, z_rho, crocogrd, field, Nzgoodmin=4, time=0):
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
    print("-- Interpolate " + field + " from OGCM to CROCO grid on each z level")
    vertvar, Z = interp_horiz_var3D(myvar, crocogrd, Nzgoodmin=Nzgoodmin)
    # z to sigma interpolation
    print("--Interpolate " + field + " on sigma levels")
    field_ok = sig_tools.ztosigma(vertvar, Z, z_rho)
    # if field == "u":
    #     field_ok = sig_tools.ztosigma(vertvar, Z, grd_tools.rho2u(crocovars.z_rho))
    # elif field =="v":
    #     field_ok = sig_tools.ztosigma(vertvar, Z, grd_tools.rho2v(crocovars.z_rho))
    # else:
    #     field_ok = sig_tools.ztosigma(vertvar, Z, crocovars.z_rho)

    return myvar, field_ok


def get_tracer(config, myds, z_rho, crocogrd, tracer, indx=0, time=0):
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
    _, mytracer = get_3dfield(
        myds_trac,
        z_rho,
        crocogrd,
        tracer,
        Nzgoodmin=config["IBC_Options"]["Nzgoodmin"],
        time=time,
    )

    return mytracer


def get_uv(config, myds, z_rho, z_w, crocogrd, indx=3, time=0):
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
        print("-- Compute integrated value over the water column from OGCM")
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

    for vel in ["u", "v"]:
        indx += 1
        if len(myds) > 1:
            myds_uv = myds[indx]
        else:
            myds_uv = myds[0]

        # Get variable
        myvel, vel_sigma = get_3dfield(
            myds_uv,
            z_rho,
            crocogrd,
            vel,
            Nzgoodmin=config["IBC_Options"]["Nzgoodmin"],
            time=time,
        )

        # Compute ubar_ogcm
        velbar_ogcm = compute_velbar_ogcm(myvel)

        # Interpolate ubar, vbar from OGCM to CROCO grid
        velbar_ogcm_interp, Ngood = interp_horiz(velbar_ogcm, crocogrd)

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
    print("-- Eventually rotate according to grid angle, and put on u-v-points")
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

    return u_final, v_final, ubar_final, vbar_final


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
        "  Time range requested is: ",
        np.datetime64(date_start),
        "-",
        np.datetime64(date_start),
    )
    print(
        "  Years/months available are: ",
        ", ".join(f"{y:04d}-{m:02d}" for y, m in available_pairs),
    )

    # Generate time slices based on format
    date_fmt = config["IBC_Files"]["bry_file_format"].upper()
    segments = []

    if date_fmt == "MONTHLY":
        current = date_start.replace(day=1, hour=config["IBC_Dates"]["Hstart"])
        while current <= date_end:
            year, month = current.year, current.month
            if (year, month) not in available_pairs:
                raise ValueError(f"Missing data for {year}-{month:02d}")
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
                raise ValueError(f"No data available for year {year}")
            segment_end = datetime(year, 12, 31, config["IBC_Dates"]["Hstart"])
            segments.append((current, min(segment_end, date_end)))
            current = current.replace(year=year + 1)
    elif date_fmt == "FULL":
        # check all months from start to end exist
        dt = date_start.replace(day=1)
        while dt <= date_end:
            if (dt.year, dt.month) not in available_pairs:
                raise ValueError(f"Missing data for {dt.year}-{dt.month:02d}")
            dt += relativedelta(months=1)
        segments = [(date_start, date_end)]

    else:
        raise ValueError(
            f"Invalid date_fmt: {date_fmt}. Choose from MONTHLY, YEARLY, FULL."
        )

    # # Check range availability
    # print("Time range requested is: ", np.datetime64(date_start), '-', np.datetime64(date_start))
    # print("Time range available is: ", np.min(times), '-', np.max(times))
    # if not (
    #     np.min(times) <= np.datetime64(date_start)
    #     and np.max(times) >= np.datetime64(date_end)
    # ):
    #     raise ValueError("Requested date range not fully available")

    # current = date_start.replace(day=1, hour=config["IBC_Dates"]["Hstart"])
    # if date_fmt == "MONTHLY":
    #     while current <= date_end:
    #         seg_end = current + relativedelta(
    #             months=1, days=-1, hours=config["IBC_Dates"]["Hstart"]
    #         )
    #         segments.append((current, min(seg_end, date_end)))
    #         current += relativedelta(months=1)
    # elif date_fmt == "YEARLY":
    #     current = datetime(
    #         config["IBC_Dates"]["Ystart"], 1, 1, config["IBC_Dates"]["Hstart"]
    #     )
    #     while current <= date_end:
    #         seg_end = datetime(current.year, 12, 31, config["IBC_Dates"]["Hstart"])
    #         segments.append((current, min(seg_end, date_end)))
    #         current += relativedelta(years=1)
    # elif date_fmt == "FULL":
    #     segments = [(date_start, date_end)]
    # else:
    #     raise ValueError(
    #         f"Invalid date_fmt: {date_fmt}. Choose from MONTHLY, YEARLY, FULL."
    #     )

    return segments, times


def extract_dataset_timeslice(myds, start, end, times, timename, timedim):
    # Time slice selection
    sel = myds.sel({timename: slice(start, end)})
    times_sel = getattr(sel, timename).values
    if len(times_sel) == 0:
        raise ValueError(f"No data found for segment {start} → {end}")

    # Find index of the start and end in the full times array
    start_idx = np.searchsorted(times, np.datetime64(start))
    end_idx = np.searchsorted(times, np.datetime64(end))

    # Add one step before if possible, else duplicate first timestep
    if start_idx == 0:
        print("  No earlier time step: duplicating first timestep")
        before = sel.isel({timedim: 0}).expand_dims(timedim)
    else:
        before = myds.isel({timedim: start_idx - 1}).expand_dims(timedim)

    # Add one step after if possible, else duplicate last timestep
    if end_idx >= len(times) - 1:
        print("  No later time step: duplicating last timestep")
        after = sel.isel({timedim: -1}).expand_dims(timedim)
    else:
        after = myds.isel({timedim: end_idx + 1}).expand_dims(timedim)

    # Combine and create final segment
    result = xr.concat([before, sel, after], dim=timedim)

    return result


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
