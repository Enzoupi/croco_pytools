import cftime
import xarray as xr
import numpy as np
import os
import sys
import glob
import Modules.readers as readers
from Modules.crocogrid import CrocoGrid
import pyinterp.backends.xarray
import scipy.interpolate as itp


def make_xarray(data, lon2D, lat2D):
    data_array = xr.DataArray(
        data,
        dims=["lat", "lon"],
        coords=[lat2D[:, 0].astype(np.float64), lon2D[0, :].astype(np.float64)],
    )
    data_array.lon.attrs["units"] = "degrees_east"
    data_array.lat.attrs["units"] = "degrees_north"
    return data_array


def indx_bound(x, x0):
    """
    Conversion of fortran tools indx_bound
    """
    n = x.shape[0]
    if x0 < x[0]:
        i = -1  # if x0 is outside the full range
    elif x0 > x[-1]:
        i = n
    else:
        i = int((x[-1] - x0 + (n - 1) * (x0 - x[0])) / (x[-1] - x[0]))
        if x[i + 1] < x0:
            while x[i + 1] < x0:
                i = i + 1
        elif x[i] > x0:
            while x[i] > x0:
                i = i - 1

        if x[i + 1] - x0 < 0 or x0 - x[i] < 0:
            print(
                "### ERROR: indx_bound :: ",
                x[i],
                x0,
                x[i + 1],
                x0 - x[i],
                x[i + 1] - x0,
            )
            sys.exit()
    return i


class TidesData:
    def __init__(self, config):
        self.config = config

        self.input_data = self.config["Tides_Input"]["input_data"]
        self.input_dir = self.config["Tides_Input"]["input_dir"]
        self.input_single_file = self.config["Tides_Input"]["input_single_file"]
        self.input_type = self.config["Tides_Input"]["input_type"]
        self.multi_files = self.config["Tides_Input"]["multi_files"]
        self.multi_files = self.config["Tides_Input"]["multi_files"]
        self.multi_files_waves_separated = self.config["Tides_Input"][
            "multi_files_waves_separated"
        ]
        self.multi_files_elev_file = self.config["Tides_Input"]["multi_files_elev_file"]
        self.multi_files_u_file = self.config["Tides_Input"]["multi_files_u_file"]
        self.multi_files_v_file = self.config["Tides_Input"]["multi_files_v_file"]
        self.tides_list = [
            t.strip() for t in self.config["Tides_Options"]["tides_waves"].split(",")
        ]

        self.cur = self.config["Tides_Options"]["cur"]
        self.pot = self.config["Tides_Options"]["pot"]

        tmp_tides_param = np.loadtxt(
            "./Modules/tides.txt", skiprows=3, comments="^", usecols=(0, 4), dtype=str
        )
        tmp_tides_names = tmp_tides_param[:, 0].tolist()
        self.available_tides_periods = tmp_tides_param[:, 1].tolist()
        tmp_tides_names = [x.lower() for x in tmp_tides_names]
        self.available_tides_names = np.array(tmp_tides_names)

        if self.multi_files:
            if self.multi_files_waves_separated:
                input_file_ssh = []
                input_file_u = []
                input_file_v = []
                for inp in self.tides_list:
                    if os.path.isfile(
                        self.input_dir
                        + self.multi_files_elev_file.replace("<tides>", inp)
                    ):
                        input_file_ssh += [
                            self.input_dir
                            + self.multi_files_elev_file.replace("<tides>", inp)
                        ]
                    elif os.path.isfile(
                        self.input_dir
                        + self.multi_files_elev_file.replace("<tides>", inp.lower())
                    ):
                        input_file_ssh += [
                            self.input_dir
                            + self.multi_files_elev_file.replace("<tides>", inp.lower())
                        ]
                    else:
                        sys.exit(
                            "Elevation file %s for wave %s is missing"
                            % (
                                self.input_dir
                                + self.multi_files_elev_file.replace("<tides>", inp),
                                inp,
                            )
                        )

                    if self.cur:
                        if os.path.isfile(
                            self.input_dir
                            + self.multi_files_u_file.replace("<tides>", inp)
                        ):
                            input_file_u += [
                                self.input_dir
                                + self.multi_files_u_file.replace("<tides>", inp)
                            ]
                        elif os.path.isfile(
                            self.input_dir
                            + self.multi_files_u_file.replace("<tides>", inp.lower())
                        ):
                            input_file_u += [
                                self.input_dir
                                + self.multi_files_u_file.replace(
                                    "<tides>", inp.lower()
                                )
                            ]
                        else:
                            sys.exit(
                                "Eastward current file for wave %s is missing" % inp
                            )

                        if os.path.isfile(
                            self.input_dir
                            + self.multi_files_v_file.replace("<tides>", inp)
                        ):
                            input_file_v += [
                                self.input_dir
                                + self.multi_files_v_file.replace("<tides>", inp)
                            ]
                        elif os.path.isfile(
                            self.input_dir
                            + self.multi_files_v_file.replace("<tides>", inp.lower())
                        ):
                            input_file_v += [
                                self.input_dir
                                + self.multi_files_v_file.replace(
                                    "<tides>", inp.lower()
                                )
                            ]
                        else:
                            sys.exit(
                                "Northward current file for wave %s is missing" % inp
                            )

                input_file_ssh = list(input_file_ssh)
                if self.cur:
                    input_file_u = list(input_file_u)
                    input_file_v = list(input_file_v)
                else:
                    input_file_u = None
                    input_file_v = None
            else:
                input_file_ssh = list(self.input_dir + self.multi_files_elev_file)
                if self.cur:
                    input_file_u = list(self.input_dir + self.multi_files_u_file)
                    input_file_v = list(self.input_dir + self.multi_files_v_file)
                else:
                    input_file_u = None
                    input_file_v = None
        else:
            input_file_ssh = list(
                [os.path.join(self.input_dir, self.input_single_file)]
            )
            if self.cur:
                input_file_u = list(
                    [os.path.join(self.input_dir, self.input_single_file)]
                )
                input_file_v = list(
                    [os.path.join(self.input_dir, self.input_single_file)]
                )
            else:
                input_file_u = None
                input_file_v = None

        self.input_file_ssh = input_file_ssh
        self.input_file_u = input_file_u
        self.input_file_v = input_file_v

        self.crocogrd = CrocoGrid()
        self.crocogrd.read(self.config["Tides_Croco_Grid"]["grd_file"])

        self.var = readers.lookvar("Tides", self.input_data)
        inputfile = self.input_file_ssh
        currentu = self.input_file_u
        currentv = self.input_file_v
        file_format = self.input_type
        crocogrd = self.crocogrd

        if file_format == "Amp_Phase":
            part1_suf = "a"
            part2_suf = "p"
        elif file_format == "Re_Im":
            part1_suf = "r"
            part2_suf = "i"
        else:
            sys.exit(
                "input_type must be Amp_Phase or Re_Im depending on what is in your input file(s)"
            )

        # Ouvrir et concaténer les fichiers de marée
        xr_list_ssh = [xr.open_dataset(inpt) for inpt in inputfile]
        dataxr_ssh = xr.concat(xr_list_ssh, dim="ntides", data_vars="different")

        ssh_varname = self.var["H_" + part1_suf]
        ssh_part1 = dataxr_ssh[ssh_varname]
        ssh_varname = self.var["H_" + part2_suf]
        ssh_part2 = dataxr_ssh[ssh_varname]
        self.ncglo = {
            "ssh_part1": ssh_part1,
            "ssh_part2": ssh_part2,
        }

        # Traitement des courants si fournis
        if currentu is not None:
            xr_list_u = [xr.open_dataset(inpt) for inpt in currentu]
            dataxr_u = xr.concat(xr_list_u, dim="ntides", data_vars="different")
            xr_list_v = [xr.open_dataset(inpt) for inpt in currentv]
            dataxr_v = xr.concat(xr_list_v, dim="ntides", data_vars="different")

            self.ncglo["u_part1"] = dataxr_u[self.var["U_" + part1_suf]]
            self.ncglo["u_part2"] = dataxr_u[self.var["U_" + part2_suf]]
            self.ncglo["v_part1"] = dataxr_v[self.var["V_" + part1_suf]]
            self.ncglo["v_part2"] = dataxr_v[self.var["V_" + part2_suf]]

            # Correction transport -> vitesse si nécessaire (cas TPXO)
            if (
                "tpxo" in self.input_data
                and "transport" in self.ncglo["u_part1"].long_name
            ):
                print("Looking for grid file")
                grd_file = glob.glob(
                    currentu[0].replace(currentu[0].split("/")[-1], "grid*")
                )

                # Choix du coefficient selon unité
                units = self.ncglo["u_part1"].attrs.get("units", "").lower()
                if "cm" in units or "centimeter" in units:
                    coef = 100
                elif "mm" in units or "millimeter" in units:
                    coef = 1000
                else:
                    coef = 1

                try:
                    print("Found " + grd_file[0] + " for grid file")
                    xar = xr.open_dataset(grd_file[0])
                    hu = getattr(xar, self.var["topou"])
                    hv = getattr(xar, self.var["topov"])
                except Exception:
                    try:
                        hu = getattr(dataxr_u, self.var["topou"])
                        hv = getattr(dataxr_v, self.var["topov"])
                    except Exception:
                        try:
                            hu = getattr(dataxr_u, self.var["topor"])
                            hv = getattr(dataxr_v, self.var["topor"])
                        except Exception:
                            try:
                                hu = getattr(dataxr_ssh, self.var["topor"])
                                hv = getattr(dataxr_ssh, self.var["topor"])
                            except Exception:
                                sys.exit(
                                    "Need either a grid file or topo in tpxo file to correct transport."
                                )

                hu = np.ma.masked_where(hu == 0, hu)
                hv = np.ma.masked_where(hv == 0, hv)

                self.ncglo["u_part1"] = self.ncglo["u_part1"] / coef**2 / hu
                self.ncglo["u_part1"].attrs["units"] = "meter/sec"
                self.ncglo["u_part2"] = self.ncglo["u_part2"] / coef**2 / hu
                self.ncglo["u_part2"].attrs["units"] = "meter/sec"
                self.ncglo["v_part1"] = self.ncglo["v_part1"] / coef**2 / hv
                self.ncglo["v_part1"].attrs["units"] = "meter/sec"
                self.ncglo["v_part2"] = self.ncglo["v_part2"] / coef**2 / hv
                self.ncglo["v_part2"].attrs["units"] = "meter/sec"

        # Si toutes les ondes dans un fichier, lire la période le long de la dimension record
        if len(inputfile) == 1 and self.ncglo["ssh_part1"].ndim == 3:
            rcd_dim = self.ncglo["ssh_part1"].dims[0]
            self.ntides = np.array(dataxr_ssh[rcd_dim].data)

        # Ajouter une dimension dummy si dimension vague = 2
        for key in self.ncglo:
            if self.ncglo[key].ndim == 2:
                self.ncglo[key] = self.ncglo[key].expand_dims(dim={"ntides": 1}, axis=0)

        # Gestion des unités
        for key in self.ncglo:
            try:
                uni = self.ncglo[key].units
            except Exception:
                print("No units in input file.")
                uni = None

            if uni is None:
                if "part2" in key:
                    if file_format == "Amp_Phase":
                        print("looking at Phase. Assume it is in degree")
                        uni = "degrees"
                    else:
                        if "u" in key or "v" in key:
                            print("velocity Imaginary part assumed in meter.second-1")
                            uni = "meter.second-1"
                        else:
                            print("Imaginary part assumed in meter")
                            uni = "meter"
                elif "part1" in key:
                    if file_format == "Amp_Phase":
                        if "u" in key or "v" in key:
                            print("velocity amplitude assumed in meter.second-1")
                            uni = "meter.second-1"
                        elif "ssh" in key:
                            print("Elevation assumed in meter")
                            uni = "meter"
                    else:
                        if "u" in key or "v" in key:
                            print("velocity Real part assumed in meter.second-1")
                            uni = "meter.second-1"
                        else:
                            print("Real part assumed in meter")
                            uni = "meter"

            if uni is not None:
                uni_lower = uni.lower()
                if uni_lower in ["millimeters", "millimeter", "mm"]:
                    print(f"converting {uni} to meter")
                    self.ncglo[key] = self.ncglo[key] / 1000
                elif uni_lower in ["centimeters", "centimeter", "cm"]:
                    print(f"converting {uni} to meter")
                    self.ncglo[key] = self.ncglo[key] / 100
                elif uni_lower in ["degrees", "degree"]:
                    print(f"converting {uni} to radian")
                    self.ncglo[key] = self.ncglo[key] * np.pi / 180
                elif uni_lower in [
                    "centimeter.second-1",
                    "cm.s-1",
                    "centimeters/second",
                    "cm/s",
                    "centimeter/sec",
                    "centimeters/sec",
                ]:
                    print(f"converting {uni} to meter.second-1")
                    self.ncglo[key] = self.ncglo[key] / 100
                elif uni_lower in [
                    "millimeter.second-1",
                    "mm.s-1",
                    "millimeters/second",
                    "mm/s",
                    "milliimeter/sec",
                    "millimeters/sec",
                ]:
                    print(f"converting {uni} to meter.second-1")
                    self.ncglo[key] = self.ncglo[key] / 1000

        # Appel handle_periodicity (tu dois définir cette méthode)
        (
            self.lonT,
            self.latT,
            self.idmin,
            self.idmax,
            self.jdmin,
            self.jdmax,
            self.period,
        ) = self.handle_periodicity(crocogrd, dataxr_ssh, "r")

        if currentu is not None:
            (
                self.lonU,
                self.latU,
                self.idminU,
                self.idmaxU,
                self.jdminU,
                self.jdmaxU,
                self.periodU,
            ) = self.handle_periodicity(crocogrd, dataxr_u, "u")
            (
                self.lonV,
                self.latV,
                self.idminV,
                self.idmaxV,
                self.jdminV,
                self.jdmaxV,
                self.periodV,
            ) = self.handle_periodicity(crocogrd, dataxr_v, "v")

        # Vérification du format des variables [ntides, lat, lon]
        for key in self.ncglo:
            if "u" in key:
                nx = dataxr_u[self.var["lonu"]].shape[0]
                ny = dataxr_u[self.var["latu"]].shape[-1]
                if (
                    self.ncglo[key].shape[1] != ny
                    and self.ncglo[key].shape[2] != nx
                    and self.ncglo[key].shape[1] == nx
                    and self.ncglo[key].shape[2] == ny
                ):
                    print(f"{key} in format [ntides, Lon, Lat], switching Lon/Lat axes")
                    dims = self.ncglo[key].dims
                    self.ncglo[key] = self.ncglo[key].transpose(
                        dims[0], dims[2], dims[1]
                    )
            elif "v" in key:
                nx = dataxr_v[self.var["lonv"]].shape[0]
                ny = dataxr_v[self.var["latv"]].shape[-1]
                if (
                    self.ncglo[key].shape[1] != ny
                    and self.ncglo[key].shape[2] != nx
                    and self.ncglo[key].shape[1] == nx
                    and self.ncglo[key].shape[2] == ny
                ):
                    print(f"{key} in format [ntides, Lon, Lat], switching Lon/Lat axes")
                    dims = self.ncglo[key].dims
                    self.ncglo[key] = self.ncglo[key].transpose(
                        dims[0], dims[2], dims[1]
                    )
            else:
                nx = dataxr_ssh[self.var["lonr"]].shape[0]
                ny = dataxr_ssh[self.var["latr"]].shape[-1]
                if (
                    self.ncglo[key].shape[1] != ny
                    and self.ncglo[key].shape[2] != nx
                    and self.ncglo[key].shape[1] == nx
                    and self.ncglo[key].shape[2] == ny
                ):
                    print(f"{key} in format [ntides, Lon, Lat], switching Lon/Lat axes")
                    dims = self.ncglo[key].dims
                    self.ncglo[key] = self.ncglo[key].transpose(
                        dims[0], dims[2], dims[1]
                    )

    def get_index_for_tide(self, period, tide_name=None):
        matches = np.argwhere(np.abs(self.ntides - period) < 1e-3)
        if len(matches) == 0:
            raise ValueError(
                f"Wave '{tide_name or ''}' with period={period} not found in input"
            )
        if len(matches) > 1:
            closer = np.argwhere(np.abs(self.ntides - period) < 1e-4)
            if len(closer) == 0:
                raise ValueError(
                    f"Wave '{tide_name or ''}' not found after increasing precision"
                )
            return closer[0][0]
        return matches[0][0]

    def ap2ep(self, Au, PHIu, Av, PHIv):
        """
        Compute ellipse parameters from amplitude and phase of u and v components.

        Inputs:
            Au    : amplitude of u tide component
            PHIu  : phase of u tide component (degrees)
            Av    : amplitude of v tide component
            PHIv  : phase of v tide component (degrees)

        Outputs:
            SEMA  : Semi major axis (maximum speed)
            ECC   : Eccentricity
            INC   : Ellipse inclination (degrees)
            PHA   : Phase angle (degrees)
        """
        # Convert phases from degrees to radians
        PHIu = PHIu / 180 * np.pi
        PHIv = PHIv / 180 * np.pi

        # Complex amplitudes for u and v
        u = Au * np.exp(-1j * PHIu)
        v = Av * np.exp(-1j * PHIv)

        # Complex radii for anticlockwise (wp) and clockwise (wm) circles
        wp = (u + 1j * v) / 2
        wm = np.conj(u - 1j * v) / 2

        # Amplitudes and angles
        Wp = np.abs(wp)
        Wm = np.abs(wm)
        THETAp = np.angle(wp)
        THETAm = np.angle(wm)

        # Ellipse parameters
        SEMA = Wp + Wm  # Semi major axis
        SEMI = Wp - Wm  # Semi minor axis
        ECC = SEMI / SEMA  # Eccentricity

        PHA = (THETAm - THETAp) / 2  # Phase angle
        INC = (THETAm + THETAp) / 2  # Inclination

        # Convert to degrees
        PHA = PHA / np.pi * 180
        INC = INC / np.pi * 180
        THETAp = THETAp / np.pi * 180
        THETAm = THETAm / np.pi * 180

        # Normalize angles to [0, 360)
        THETAp[THETAp < 0] += 360
        THETAm[THETAm < 0] += 360
        PHA[PHA < 0] += 360
        INC[INC < 0] += 360

        return SEMA, ECC, INC, PHA

    def handle_periodicity(self, crocogrd, data, grid):
        """
        handle_periodicity checks whether domain is inside the croco file.
        If so, check if there is a need for create a periodicity between
        the last and first longitude points ( for global data).
        It is returning lon/lat/topo adapted to the desired domain
        geolim = [lonmin,lonmax,latmin,latmax]

        input: inputfile : data file
               crocogrd  : croco grid lon/lat
               grid      : which grid (rho: 'r', u: 'u', v: 'v')

        output: lon/lat of the grid
                imin/imax index min/max xaxis
                jmin/jmax index min/max yaxis
        """

        print("Reading coordinate file for grid: " + grid)
        print("-----------------------------------")

        lon = getattr(data, self.var["lon" + grid])
        lat = getattr(data, self.var["lat" + grid])

        if len(lon.shape) == 2:  # Some datasets are a bit different
            if lon[0, 1] - lon[0, 0] == 0:  # axes are swicthed
                lon = lon[:, 0]
                lat = lat[0, :]
            else:
                lon = lon[0, :]
                lat = lat[:, 0]

        for i in range(1, lon.shape[0]):  # Fix discontinuity
            if lon[i] < lon[i - 1]:  # between 180/-180 in the
                lon[i] = lon[i] + 360  # middle
        ####
        buffer_zone = np.abs(lon[-1] - lon[-2]) * 2
        print("buffer zone is ", buffer_zone)
        geolim = [
            crocogrd.lonmin() - buffer_zone,
            crocogrd.lonmax() + buffer_zone,
            crocogrd.latmin() - buffer_zone,
            crocogrd.latmax() + buffer_zone,
        ]

        jmin = indx_bound(lat.data, geolim[2])
        jmax = indx_bound(lat.data, geolim[-1])

        if -1 < jmin and jmin < lat.shape[0] and -1 < jmax and jmax < lat.shape[0]:
            if jmin > 0:
                jmin = jmin - 1
            jmax = jmax + 2
        else:
            print(
                "North-south extents of the dataset ",
                lat.data[0],
                lat.data[-1],
                " are not sufficient to cover the entire model grid.",
            )
            sys.exit()
        ####
        imin = indx_bound(lon, geolim[0])
        imax = indx_bound(lon, geolim[1])

        if -1 < imin and imin < lon.shape[0] and -1 < imax and imax < lon.shape[0]:
            if imin > 0:
                imin = imin - 1
            imax = imax + 1
            shft_west = 0
            shft_east = 0
            period = 0
            print("Single region dataset imin/imax=", imin, imax)
        else:
            ######
            ptest = lon[-1] - lon[0] - 360
            dx = (lon[-1] - lon[0]) / (lon.shape[0] - 1)
            epsil = 0.01 * abs(dx)
            if abs(ptest) < epsil:
                period = lon.shape[0] - 1
            elif abs(ptest + dx) < epsil:
                period = lon.shape[0]
            else:
                period = 0

            if period > 0:
                print(
                    "Identified periodicity domain in data of ",
                    period,
                    " points out of",
                    lon.shape[0],
                )
            else:
                print(
                    "ERROR: The data does not cover the entire grid. Change your grid definition"
                )
                sys.exit()
            ##
            shft_west = 0
            if imin == -1:
                shft_west = -1
                imin = indx_bound(lon, geolim[0] + 360)
                if imin == lon.shape[0]:
                    imin = lon.shape[0] - 1
            elif imin == lon.shape[0]:
                shft_west = +1
                imin = indx_bound(lon, geolim[0] - 360)
                if imin == -1:
                    imin = lon.shape[0] - 1
            ##
            shft_east = 0
            if imax == -1:
                shft_east = -1
                imax = indx_bound(lon, geolim[1] + 360)
                if imax == lon.shape[0]:
                    imax = 0
            elif imax == lon.shape[0]:
                shft_east = +1
                imax = indx_bound(lon, geolim[1] - 360)
                if imax == -1:
                    imax = 0

            if -1 < imin and imin < lon.shape[0] and -1 < imax and imax < lon.shape[0]:
                if imin > 0:
                    imin = imin - 1
                imax = imax + 1
            else:
                print(
                    "ERROR: Data longitude covers 360 degrees, but still cannot find  starting and ending indices."
                )
                sys.exit()

        print(
            "Bounding indices of the relevant part to be extracted from the entire dataset:\n",
            "imin,imax =",
            imin,
            imax,
            "out of",
            lon.shape[0],
            "jmin,jmax =",
            jmin,
            jmax,
            "out of",
            lat.shape[0],
        )
        ny_lat = jmax - jmin + 1
        # start2 = jmin  #unused ? TODO check
        # end2 = start2 + ny_lat  #unused ? TODO check
        # count2 = ny_lat  #unused ? TODO check
        lat_tmp = np.zeros([ny_lat])
        for j in range(0, ny_lat):
            lat_tmp[j] = lat[j + jmin]
        #####
        if imin < imax:
            nx_lon = imax - imin + 1
            # start1 = imin # unused ? TODO check
            # end1 = start1 + nx_lon #unused ? TODO check
            count1 = nx_lon

            ishft = imin
            lon_tmp = np.zeros([nx_lon])
            if shft_west > 0 and shft_east > 0:
                for i in range(0, nx_lon):
                    lon_tmp[i] = lon[i + ishft] + 360
            elif shft_west < 0 and shft_east < 0:
                for i in range(0, nx_lon):
                    lon_tmp[i] = lon[i + ishft] - 360
            elif shft_west == 0 and shft_east == 0:
                for i in range(0, nx_lon):
                    lon_tmp[i] = lon[i + ishft]
            else:
                print("Error in shifting algoritm")
                sys.exit()
            (lon, lat) = np.meshgrid(lon_tmp, lat_tmp)
        ###
        elif imin > imax:
            print(
                "Reading topography in two separate parts adjacent through 360-degree periodicity\n First..."
            )
            nx_lon = imax + period - imin + 1
            xtmp = np.zeros([nx_lon])
            # start1 = 0 # unused ? TODO check
            # end1 = start1 + imax + 1 # unused ? TODO check
            count1 = imax + 1
            ishft = nx_lon - count1
            if shft_east > 0:
                for i in range(0, count1):
                    xtmp[i + ishft] = lon[i] + 360
            elif shft_east < 0:
                for i in range(0, count1):
                    xtmp[i + ishft] = lon[i] - 360
            else:
                for i in range(0, count1):
                    xtmp[i + ishft] = lon[i]

            print("Second...")
            # start1 = imin # unused ? TODO check
            count1 = period - imin
            # end1 = start1 + count1 #unused ? TODO check
            ishft = imin
            if shft_west > 0:
                for i in range(0, count1):
                    xtmp[i] = lon[i + ishft] + 360
            elif shft_west < 0:
                for i in range(0, count1):
                    xtmp[i] = lon[i + ishft] - 360
            else:
                for i in range(0, count1):
                    xtmp[i] = lon[i + ishft]
            lon_tmp = np.zeros([xtmp.shape[0]])
            for i in range(0, nx_lon):
                lon_tmp[i] = xtmp[i]

            del lon, lat
            (lon, lat) = np.meshgrid(lon_tmp, lat_tmp)

        return lon, lat, imin, imax, jmin, jmax, period

    def var_periodicity(self, vname, data_list):
        """
        handle periodicity for tracers.
        Limits (imin,imax,jmin,jmax) are fixed before
        by running
        """
        if vname in ["u", "u_part1", "u_part2"]:
            imin = self.idminU
            imax = self.idmaxU
            jmin = self.jdminU
            jmax = self.jdmaxU
            period = self.periodU
        elif vname in ["v", "v_part1", "v_part2"]:
            imin = self.idminV
            imax = self.idmaxV
            jmin = self.jdminV
            jmax = self.jdmaxV
            period = self.periodV
        else:
            imin = self.idmin
            imax = self.idmax
            jmin = self.jdmin
            jmax = self.jdmax
            period = self.period

        try:
            mintime = min(data_list)
            maxtime = max(data_list) + 1
        except TypeError:
            mintime = data_list
            maxtime = data_list + 1

        ny_lat = jmax - jmin + 1
        start2 = jmin
        end2 = start2 + ny_lat
        count2 = ny_lat

        if imin < imax:
            nx_lon = imax - imin + 1
            start1 = imin
            end1 = start1 + nx_lon
            count1 = nx_lon
            field = np.array(
                np.squeeze(self.ncglo[vname][mintime:maxtime, start2:end2, start1:end1])
            )

        elif imin > imax:
            nx_lon = imax + period - imin + 1
            try:
                lent = data_list.shape[0]
                ftmp = np.zeros([lent, ny_lat, nx_lon])
            except AttributeError:
                ftmp = np.zeros([ny_lat, nx_lon])

            # First
            start1 = 0
            end1 = start1 + nx_lon
            count1 = imax
            field = np.array(
                np.squeeze(self.ncglo[vname][mintime:maxtime, start2:end2, start1:end1])
            )

            if len(ftmp.shape) < 3:
                for j in range(count2):
                    for i in range(count1):
                        ftmp[j, nx_lon - imax + i - 1] = field[j, i]
            else:
                for j in range(count2):
                    for i in range(count1):
                        ftmp[:, j, nx_lon - imax + i - 1] = field[:, j, i]

            del field

            # Second
            start1 = imin
            count1 = period - imin
            end1 = start1 + count1
            field = np.array(
                np.squeeze(self.ncglo[vname][mintime:maxtime, start2:end2, start1:end1])
            )

            if len(ftmp.shape) < 3:
                for j in range(count2):
                    for i in range(count1):
                        ftmp[j, i] = field[j, i]
            else:
                for j in range(count2):
                    for i in range(count1):
                        ftmp[:, j, i] = field[:, j, i]

            del field

            field = np.copy(ftmp)

        return field

    def interp_tides(self, vname, varl):
        """
        Compute Extrapolate data with pyinterp gauss_seidel and perform horizontal interpolation for tides

        Inputs:
        vname         Variable's name to interpolate
        varl          Starting index of the time series
        """
        # 0: Read input data informations
        crocogrd = self.crocogrd
        input_type = self.input_type

        if vname == "H":
            var = ["ssh"]
        elif vname == "cur":
            var = ["u", "v"]

        for field in var:
            if field == "u":
                Lon, Lat = (self.lonU, self.latU)
            elif field == "v":
                Lon, Lat = (self.lonV, self.latV)
            else:
                Lon, Lat = (self.lonT, self.latT)

            part1 = self.var_periodicity(field + "_part1", varl)
            part2 = self.var_periodicity(field + "_part2", varl)

            if input_type == "Amp_Phase":
                rpart, impart = part1 * np.cos(part2), part1 * np.sin(part2)
            else:
                rpart, impart = part1, part2

            rpart = rpart[np.newaxis, :]
            impart = impart[np.newaxis, :]

            # 2: Remove bad values (using nearest values)
            #        if "_FillValue" not in self.ncglo[field+'_part1'].encoding:# If no FillValue in netcdf, assume 0 as value for the mask
            #            rpart[rpart==0]=np.nan
            #            impart[impart==0]=np.nan

            crocolon = crocogrd.lon
            crocolat = crocogrd.lat

            Rout = np.zeros([rpart.shape[0], crocolon.shape[0], crocolon.shape[1]])
            Iout = np.zeros([impart.shape[0], crocolon.shape[0], crocolon.shape[1]])

            for tt in range(rpart.shape[0]):
                # assume rpart and impart have the same mask
                igood = np.where(~np.isnan(rpart[tt, :]))
                ibad = np.where(np.isnan(rpart[tt, :]))

                NzGood = np.size(igood)
                # Nbad = np.size(ibad) # unused TODO check

                if NzGood == 0:
                    rpart[:] = np.nan
                    impart[:] = np.nan
                elif NzGood < 10:
                    rpartfilled = np.copy(rpart[tt, :])
                    rpartfilled[:] = np.nanmean(rpartfilled[igood])
                    r_val_interpolator = pyinterp.backends.xarray.Grid2D(
                        make_xarray(rpartfilled, Lon, Lat)
                    )
                    impartfilled = np.copy(impart[tt, :])
                    impartfilled[:] = np.nanmean(impartfilled[igood])
                    i_val_interpolator = pyinterp.backends.xarray.Grid2D(
                        make_xarray(impartfilled, Lon, Lat)
                    )
                else:
                    r_spline = itp.NearestNDInterpolator(
                        (Lon[igood].ravel(), Lat[igood].ravel()),
                        rpart[tt, igood[0], igood[1]],
                    )
                    rpartfilled = np.copy(np.squeeze(rpart[tt, :]))
                    rpartfilled[ibad] = r_spline(
                        Lon[ibad[0], ibad[1]], Lat[ibad[0], ibad[1]]
                    )
                    r_val_interpolator = pyinterp.backends.xarray.Grid2D(
                        make_xarray(rpartfilled, Lon, Lat)
                    )
                    i_spline = itp.NearestNDInterpolator(
                        (Lon[igood].ravel(), Lat[igood].ravel()),
                        impart[tt, igood[0], igood[1]],
                    )
                    impartfilled = np.copy(np.squeeze(impart[tt, :]))
                    impartfilled[ibad] = i_spline(
                        Lon[ibad[0], ibad[1]], Lat[ibad[0], ibad[1]]
                    )
                    i_val_interpolator = pyinterp.backends.xarray.Grid2D(
                        make_xarray(impartfilled, Lon, Lat)
                    )
                # 3: 2D interpolation
                if NzGood == 0:
                    Rout[tt, :] = np.nan
                    Iout[tt, :] = np.nan
                else:
                    Rout[tt, :] = r_val_interpolator.bicubic(
                        coords=dict(lon=crocolon.flatten(), lat=crocolat.flatten()),
                        num_threads=1,
                    ).reshape(crocolon.shape)
                    Iout[tt, :] = i_val_interpolator.bicubic(
                        coords=dict(lon=crocolon.flatten(), lat=crocolat.flatten()),
                        num_threads=1,
                    ).reshape(crocolon.shape)

            Vout = Rout + 1j * Iout

            if field == "u":
                Uout = np.copy(Vout)

        if vname == "H":
            return Vout, NzGood

        elif vname == "cur":
            return Uout, Vout, NzGood


class PhaseMKB:
    """
    Astronomical arguments (phases) for Jan 1, 1992, 00:00 UTC,
    based on Richard Ray’s computations (corrected July 12, 2000).
    """

    phases = {
        "m2": 1.731557546,
        "s2": 0.000000000,
        "k1": 0.173003674,
        "o1": 1.558553872,
        "n2": 6.050721243,
        "p1": 6.110181633,
        "k2": 3.487600001,
        "q1": 5.877717569,
        "2n2": 4.086699633,
        "mu2": 3.463115091,
        "nu2": 5.427136701,
        "l2": 0.553986502,
        "t2": 0.052841931,
        "j1": 2.137025284,
        "m1": 2.436575100,
        "oo1": 1.929046130,
        "rho1": 5.254133027,
        "mf": 1.756042456,
        "mm": 1.964021610,
        "ssa": 3.487600001,
        "m4": 3.463115091,
        "ms4": 1.731557546,
        "mn4": 1.499093481,
        "m6": 5.194672637,
        "m8": 6.926230184,
        "mk3": 1.904561220,
        "s6": 0.000000000,
        "2sm2": 4.551627762,
        "2mk3": 3.809122439,
        "s1": 0.0,
        "2q1": 3.913707,
        "m3": 5.738991,
    }

    @classmethod
    def get(cls, name):
        """Direct Acces to constituent"""
        return cls.phases.get(name)


class PotTide:
    """
    Includes the direct astronomical contribution from the sun and moon
    (factor amp, from Schwiderski, 1978) and the contributions
    from solid Earth body tide (factor elas, from Wahr, 1981).

    More informations about potential tides (or equilibrium tides) can be found here:
    - Global Ocean Tides. Part I , Schwiderski, 1978
    - Sea-level Science,p.43-44, David Pugh and Philip Woodworth

    """

    constituents = {
        "m2": [0.242334, 0.693],
        "s2": [0.112743, 0.693],
        "k1": [0.141565, 0.736],
        "o1": [0.100661, 0.695],
        "n2": [0.046397, 0.693],
        "p1": [0.046848, 0.706],
        "k2": [0.030684, 0.693],
        "q1": [0.019273, 0.695],
        "2n2": [0.006141, 0.693],
        "mu2": [0.007408, 0.693],
        "nu2": [0.008811, 0.693],
        "l2": [0.006931, 0.693],
        "t2": [0.006608, 0.693],
        "j1": [0.007915, 0.695],
        "m1": [0.007915, 0.695],
        "oo1": [0.004338, 0.695],
        "rho1": [0.003661, 0.695],
        "mf": [0.042041, 0.693],
        "mm": [0.022191, 0.693],
        "ssa": [0.019567, 0.693],
        "m4": [0.0, 0.693],
        "ms4": [0.0, 0.693],
        "mn4": [0.0, 0.693],
        "m6": [0.0, 0.693],
        "m8": [0.0, 0.693],
        "mk3": [0.0, 0.693],
        "s6": [0.0, 0.693],
        "2sm2": [0.0, 0.693],
        "2mk3": [0.0, 0.693],
        "s1": [0.00076464, 0.693],
        "2q1": [0.002565, 0.693],
        "m3": [0.003192, 0.802],
    }

    @classmethod
    def get(cls, name, default=None):
        """Direct access to constituent with optional default."""
        return cls.constituents.get(name, default)


class EgbertCorrection:
    def __init__(self, date_ini):
        # Compute time in Modified Julian Date since Jan 1 2000 12:00:00
        self.t = (
            cftime.date2num(date_ini, "days since 1858-11-17:00:00:00") - 51544.4993
        )
        self.P = np.deg2rad(np.mod(83.3535 + 0.11140353 * self.t, 360))
        self.N = np.deg2rad(np.mod(125.0445 - 0.05295377 * self.t, 360))
        self._precompute_trig()

    def _precompute_trig(self):
        self.sinn = np.sin(self.N)
        self.cosn = np.cos(self.N)
        self.sin2n = np.sin(2 * self.N)
        self.cos2n = np.cos(2 * self.N)
        self.sin3n = np.sin(3 * self.N)
        self.tmp1 = 1.36 * np.cos(self.P) + 0.267 * np.cos(self.P - self.N)
        self.tmp2 = 0.64 * np.sin(self.P) + 0.135 * np.sin(self.P - self.N)
        self.temp1 = (
            1.0
            - 0.25 * np.cos(2 * self.P)
            - 0.11 * np.cos(2 * self.P - self.N)
            - 0.04 * self.cosn
        )
        self.temp2 = (
            0.25 * np.sin(2 * self.P)
            + 0.11 * np.sin(2 * self.P - self.N)
            + 0.04 * self.sinn
        )

    def correct(self, input_wav):
        """
        Correct phases and amplitudes for real time runs
        Use parts of pos-processing code from Egbert's & Erofeeva's (OSU)
        TPXO model. Their routines have been adapted from code by Richard Ray
        (@?) and David Cartwright.

        Inputs:
          input_wav        Tidal wave on which to apply correction
        """
        w = input_wav.lower()

        # === AMPLITUDE CORRECTION ===
        pf = self._compute_pf(w)

        # === PHASE CORRECTION ===
        pu = self._compute_pu(w)

        # === PHASE MKB VALUE ===
        mkb = PhaseMKB.get(w)

        return pf, pu, mkb

    def _compute_pf(self, w):
        if w in {
            "sa",
            "ssa",
            "msf",
            "alpha1",
            "tau1",
            "pi1",
            "p1",
            "s1",
            "psi1",
            "phi1",
            "theta1",
            "m2a",
            "m2b",
            "lambda2",
            "la2",
            "t2",
            "s2",
            "r2",
            "s3",
            "s4",
            "s5",
            "s6",
            "s7",
            "s8",
        }:
            return 1.0
        if w in {"2q1", "sigma1", "q1", "rho1"}:
            return np.hypot(1.0 + 0.188 * self.cosn, 0.188 * self.sinn)
        if w in {"2n2", "mu2", "n2", "nu2", "m2", "2sm2"}:
            a = 1.0 - 0.03731 * self.cosn + 0.00052 * self.cos2n
            b = 0.03731 * self.sinn - 0.00052 * self.sin2n
            return np.hypot(a, b)
        if w == "mm":
            return 1 - 0.130 * self.cosn
        if w == "mf":
            return 1.043 + 0.414 * self.cosn
        if w == "mt":
            return np.hypot(
                1.0 + 0.203 * self.cosn + 0.040 * self.cos2n,
                0.203 * self.sinn + 0.040 * self.sin2n,
            )
        if w == "chi1":
            return np.hypot(1.0 + 0.221 * self.cosn, 0.221 * self.sinn)
        if w == "k1":
            return np.hypot(
                1.0 + 0.1158 * self.cosn - 0.0029 * self.cos2n,
                0.1554 * self.sinn - 0.0029 * self.sin2n,
            )
        if w == "j1":
            return np.hypot(1.0 + 0.169 * self.cosn, 0.227 * self.sinn)
        if w == "oo1":
            return np.hypot(
                1.0 + 0.640 * self.cosn + 0.134 * self.cos2n,
                0.640 * self.sinn + 0.134 * self.sin2n,
            )
        if w == "k2":
            return np.hypot(
                1.0 + 0.2852 * self.cosn + 0.0324 * self.cos2n,
                0.3108 * self.sinn + 0.0324 * self.sin2n,
            )
        if w in {"mns2", "mn4", "m4", "ms4"}:
            base = self._compute_pf("m2")
            return base**2
        if w == "m6":
            base = self._compute_pf("m2")
            return base**3
        if w == "mk4":
            return self._compute_pf("m2") * self._compute_pf("k2")
        if w == "mk3":
            return self._compute_pf("k1") * self._compute_pf("m2")
        if w == "eta2":
            return np.hypot(1.0 + 0.436 * self.cosn, 0.436 * self.sinn)
        if w == "o1":
            return np.hypot(
                1.0 + 0.189 * self.cosn - 0.0058 * self.cos2n,
                0.189 * self.sinn - 0.0058 * self.sin2n,
            )
        if w == "m1":
            return np.hypot(self.tmp1, self.tmp2)
        if w == "l2":
            return np.hypot(self.temp1, self.temp2)

        print(f"No amplitude correction for wave {w}")
        return 1.0

    def _compute_pu(self, w):
        if w in {
            "sa",
            "ssa",
            "mm",
            "msf",
            "alpha1",
            "tau1",
            "pi1",
            "p1",
            "s1",
            "psi1",
            "phi1",
            "theta1",
            "m2a",
            "m2b",
            "lambda2",
            "la2",
            "t2",
            "s2",
            "r2",
            "s3",
            "s4",
            "s5",
            "s6",
            "s7",
            "s8",
        }:
            return 0.0
        if w in {"2q1", "sigma1", "q1", "rho1"}:
            return np.arctan(0.189 * self.sinn / (1.0 + 0.189 * self.cosn))
        if w in {"2n2", "mu2", "n2", "nu2", "m2", "2sm2", "ms4"}:
            return np.arctan(
                (-0.03731 * self.sinn + 0.00052 * self.sin2n)
                / (1.0 - 0.03731 * self.cosn + 0.00052 * self.cos2n)
            )
        if w in {"mns2", "mn4", "m4"}:
            return 2 * self._compute_pu("m2")
        if w == "m3":
            return 1.5 * self._compute_pu("m2")
        if w == "mk3":
            return self._compute_pu("m2") + self._compute_pu("k1")
        if w == "mk4":
            return self._compute_pu("m2") + self._compute_pu("k2")
        if w == "m6":
            return 3 * self._compute_pu("m2")
        if w == "k2":
            return np.arctan(
                -(0.3108 * self.sinn + 0.0324 * self.sin2n)
                / (1.0 + 0.2852 * self.cosn + 0.0324 * self.cos2n)
            )
        if w == "k1":
            return np.arctan(
                (-0.1554 * self.sinn + 0.0029 * self.sin2n)
                / (1.0 + 0.1158 * self.cosn - 0.0029 * self.cos2n)
            )
        if w == "eta2":
            return np.arctan(-0.436 * self.sinn / (1.0 + 0.436 * self.cosn))
        if w == "j1":
            return np.arctan(-0.227 * self.sinn / (1.0 + 0.169 * self.cosn))
        if w == "chi1":
            return np.arctan(-0.221 * self.sinn / (1.0 + 0.221 * self.cosn))
        if w == "m1":
            return np.arctan2(self.tmp2, self.tmp1)
        if w == "l2":
            return np.arctan(-self.temp2 / self.temp1)
        if w == "o1":
            return np.deg2rad(10.8 * self.sinn - 1.3 * self.sin2n + 0.2 * self.sin3n)
        if w == "mf":
            return np.deg2rad(-23.7 * self.sinn + 2.7 * self.sin2n - 0.4 * self.sin3n)
        if w == "mt":
            return np.arctan(
                -(0.203 * self.sinn + 0.040 * self.sin2n)
                / (1.0 + 0.203 * self.cosn + 0.040 * self.cos2n)
            )

        print(f"No phase correction for wave {w}")
        return 0.0
