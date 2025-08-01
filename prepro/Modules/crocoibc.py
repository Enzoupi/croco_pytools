import numpy as np
import Modules.sigmagrid_tools as sig_tools
import Modules.netcdf_tools as nc_tools
from Modules.crocogrid import CrocoGrid
import netCDF4 as netcdf
from datetime import datetime
from collections import OrderedDict


class CrocoIBC(object):
    def __init__(self, **kwargs):
        self.zeta = []
        self.temp = []
        self.salt = []
        self.u = []
        self.v = []
        self.ubar = []
        self.vbar = []
        self.theta_s = None
        self.theta_b = None
        self.hc = None
        self.N = None
        self.sc_r = None
        self.scrumt = None
        self.oceant = None
        self.tstart = None
        self.tend = None
        self.grid = CrocoGrid()

        # Override defaults with provided kwargs
        for key, value in kwargs.items():
            if hasattr(self, key):
                setattr(self, key, value)
            else:
                raise AttributeError(f"Unknown attribute: {key}")

    def read(self, filename, filegrid):
        print("Reading CROCO file: %s" % filename)
        nc = netcdf.Dataset(filename, "r")
        self.zeta = nc_tools.read_nc(filename, "zeta")
        self.temp = nc_tools.read_nc(filename, "temp")
        self.salt = nc_tools.read_nc(filename, "salt")
        self.u = nc_tools.read_nc(filename, "u")
        self.v = nc_tools.read_nc(filename, "v")
        self.ubar = nc_tools.read_nc(filename, "ubar")
        self.vbar = nc_tools.read_nc(filename, "vbar")
        self.theta_s = np.double(nc_tools.read_nc(filename, "theta_s")[0])
        self.theta_b = np.double(nc_tools.read_nc(filename, "theta_b")[0])
        self.hc = np.double(nc_tools.read_nc(filename, "hc")[0])
        self.N = np.double(len(nc_tools.read_nc(filename, "s_rho")))

        self.scrumt, self.oceant, self.tstart, self.tend = nc_tools.read_time_variables(
            filename
        )
        self.grid.read(filegrid)
        nc.close()

    def mask3d(self):
        return np.tile(self.grid.maskr, (np.int_(self.N), 1, 1))

    def umask3d(self):
        return np.tile(self.grid.umask, (np.int_(self.N), 1, 1))

    def vmask3d(self):
        return np.tile(self.grid.vmask, (np.int_(self.N), 1, 1))

    def scoord2z_r(self, zeta=0.0, bdy="", scoord="new2008"):
        """
        Depths at vertical rho points
        """
        return sig_tools.scoord2z(
            "r",
            zeta=zeta,
            topo=self.grid.h,
            theta_s=self.theta_s,
            theta_b=self.theta_b,
            N=self.N,
            hc=self.hc,
            scoord=scoord,
        )[0]

    def Cs_r(self, zeta=0.0, bdy="", scoord="new2008"):
        """
        S-coordinate stretching curves at rho points
        """
        return sig_tools.scoord2z(
            "r",
            zeta=zeta,
            topo=self.grid.h,
            theta_s=self.theta_s,
            theta_b=self.theta_b,
            N=self.N,
            hc=self.hc,
            scoord=scoord,
        )[1]

    def scoord2z_w(self, zeta=0.0, bdy="", scoord="new2008"):
        """
        Depths at vertical w points
        """
        return sig_tools.scoord2z(
            "w",
            zeta=zeta,
            topo=self.grid.h,
            theta_s=self.theta_s,
            theta_b=self.theta_b,
            N=self.N,
            hc=self.hc,
            scoord=scoord,
        )[0]

    def Cs_w(self, zeta=0.0, bdy="", scoord="new2008"):
        """
        S-coordinate stretching curves at w points
        """
        return sig_tools.scoord2z(
            "w",
            zeta=zeta,
            topo=self.grid.h,
            theta_s=self.theta_s,
            theta_b=self.theta_b,
            N=self.N,
            hc=self.hc,
            scoord=scoord,
        )[1]

    def s_rho(self):
        return ((np.arange(1, self.N + 1, dtype=np.float64)) - self.N - 0.5) / self.N

    def s_w(self):
        return (np.arange(self.N + 1, dtype=np.float64) - self.N) / self.N

    def save(self, config, datename, ibc="ini"):
        def define_global_attributes(nc, self, config, ibc):
            nc.setncatts(
                {
                    "created": datetime.now().isoformat(),
                    "type": f"CROCO file produced by make_{ibc}.py",
                    "Input_data_type": config["IBC_Options"]["input_reader"],
                    "grd_file": self.grid.grid_file,
                    "hc": self.hc,
                    "theta_s": self.theta_s,
                    "theta_b": self.theta_b,
                    "Tcline": self.hc,  # hc and Tcline are the same no??
                    "Cs_r": self.Cs_r(),
                    "Cs_w": self.Cs_w(),
                    "VertCoordType": "NEW",
                }
            )
            return nc

        def define_fixed_dimensions(nc, self):
            ny, nx = self.grid.lon.shape
            nc.createDimension("xi_rho", nx)
            nc.createDimension("xi_u", nx - 1)
            nc.createDimension("eta_rho", ny)
            nc.createDimension("eta_v", ny - 1)
            nc.createDimension("s_rho", self.N)
            nc.createDimension("s_w", self.N + 1)
            nc.createDimension("one", 1)

            return nc

        def write_vertical_coordinates(nc, self):
            zvars = {
                "s_rho": (self.s_rho(), "S-coordinate at RHO-points"),
                "Cs_rho": (self.Cs_r(), "S-coordinate stretching curves at RHO-points"),
                "Cs_w": (self.Cs_w(), "S-coordinate stretching curves at w-points"),
            }
            for name, (val, desc) in zvars.items():
                dim = ("s_rho",) if "rho" in name else ("s_w",)
                var = nc.createVariable(name, "f8", dim, zlib=True)
                var.long_name = desc
                var.units = "nondimensional"
                var.valid_min = -1.0
                var.valid_max = 0.0
                var[:] = val

            scalars = {
                "theta_s": (
                    self.theta_s,
                    "S-coordinate surface control parameter",
                    "nondimensional",
                ),
                "theta_b": (
                    self.theta_b,
                    "S-coordinate bottom control parameter",
                    "nondimensional",
                ),
                "Tcline": (
                    self.hc,
                    "S-coordinate surface/bottom layer width",
                    "meters",
                ),  # hc and Tcline are the same no??
                "hc": (self.hc, "S-coordinate parameter, critical depth", "meters"),
                "tstart": (self.tstart, "start processing day", "days"),
                "tend": (self.tend, "end processing day", "days"),
            }
            for name, (val, desc, unit) in scalars.items():
                var = nc.createVariable(name, "f8", ("one",), zlib=True)
                var.long_name = desc
                var.units = unit
                var[:] = val

            return nc

        def ini_vars(nc, self, config):
            # Define variables
            prog_vars = OrderedDict(
                {
                    "u": ["u3d", "initial u-momentum component", "meters second-1"],
                    "v": ["v3d", "initial v-momentum component", "meters second-1"],
                    "ubar": [
                        "u2d",
                        "initial vertically integrated u-momentum component",
                        "meters second-1",
                    ],
                    "vbar": [
                        "v2d",
                        "initial vertically integrated v-momentum component",
                        "meters second-1",
                    ],
                    "zeta": ["rho2d", "initial sea surface height", "meters"],
                }
            )
            for trc in config["IBC_Options"]["tracers"]:
                if trc == "temp":
                    prog_vars["temp"] = [
                        "rho3d",
                        "initial potential temperature",
                        "Celsius",
                    ]
                elif trc == "salt":
                    prog_vars["salt"] = ["rho3d", "initial salinity", "psu"]
                else:
                    prog_vars[trc] = ["rho3d", "", ""]

            # Map variable dimensions
            dim_map = {
                "rho3d": ("time", "s_rho", "eta_rho", "xi_rho"),
                "u3d": ("time", "s_rho", "eta_rho", "xi_u"),
                "v3d": ("time", "s_rho", "eta_v", "xi_rho"),
                "u2d": ("time", "eta_rho", "xi_u"),
                "v2d": ("time", "eta_v", "xi_rho"),
                "rho2d": ("time", "eta_rho", "xi_rho"),
            }

            # Create variables
            for varname, (typekey, long_name, units) in prog_vars.items():
                dims = dim_map.get(typekey)
                if dims is None:
                    raise ValueError(
                        f"Unknown grid type {typekey} for variable {varname}"
                    )
                var = nc.createVariable(varname, "f8", dims, zlib=True)
                var.long_name = long_name
                var.units = units

            # Fill variables with data
            nc.variables["zeta"][0, :, :] = self.zeta[0] * self.grid.maskr

            for tracer in config["IBC_Options"]["tracers"]:
                nc.variables[tracer][0, :, :, :] = (
                    getattr(self, tracer)[0] * self.mask3d()
                )

            nc.variables["u"][0, :, :, :] = self.u[0] * self.umask3d()
            nc.variables["v"][0, :, :, :] = self.v[0] * self.vmask3d()
            nc.variables["ubar"][0, :, :] = self.ubar[0] * self.grid.umask
            nc.variables["vbar"][0, :, :] = self.vbar[0] * self.grid.vmask

            return nc

        def bry_vars(nc, self, config):
            # Define variables
            prog_vars = OrderedDict(
                {
                    "u_": ["u2", " boundary u-momentum component", "meters second-1"],
                    "v_": ["v2", " boundary v-momentum component", "meters second-1"],
                    "ubar_": [
                        "u1",
                        " boundary vertically integrated u-momentum component",
                        "meters second-1",
                    ],
                    "vbar_": [
                        "v1",
                        " boundary vertically integrated v-momentum component",
                        "meters second-1",
                    ],
                    "zeta_": ["rho1", " boundary sea surface height", "meters"],
                }
            )
            for trc in config["IBC_Options"]["tracers"]:
                if trc == "temp":
                    prog_vars["temp_"] = [
                        "rho2",
                        " boundary potential temperature",
                        "Celsius",
                    ]
                elif trc == "salt":
                    prog_vars["salt_"] = ["rho2", "_boundary salinity", "psu"]
                else:
                    prog_vars[trc] = ["rho2", "", ""]

            # Set 2D/3D slicing indices per boundary
            slicing_map = {
                "west": {
                    "4D": (slice(None), slice(None), slice(None), 0),
                    "3D": (slice(None), slice(None), 0),
                    "2D": (slice(None), 0),
                },
                "east": {
                    "4D": (slice(None), slice(None), slice(None), -1),
                    "3D": (slice(None), slice(None), -1),
                    "2D": (slice(None), -1),
                },
                "south": {
                    "4D": (slice(None), slice(None), 0, slice(None)),
                    "3D": (slice(None), 0, slice(None)),
                    "2D": (0, slice(None)),
                },
                "north": {
                    "4D": (slice(None), slice(None), -1, slice(None)),
                    "3D": (slice(None), -1, slice(None)),
                    "2D": (-1, slice(None)),
                },
            }

            # Loop over boundaries
            obc_dict = config["IBC_Options"]["obc_dict"]
            for boundary, flag in zip(obc_dict.keys(), obc_dict.values()):
                if boundary == "east" or boundary == "west":
                    dim_map = {
                        "rho2": ("bry_time", "s_rho", "eta_rho"),
                        "u2": ("bry_time", "s_rho", "eta_rho"),
                        "v2": ("bry_time", "s_rho", "eta_v"),
                        "rho1": ("bry_time", "eta_rho"),
                        "u1": ("bry_time", "eta_rho"),
                        "v1": ("bry_time", "eta_v"),
                    }
                elif boundary == "south" or boundary == "north":
                    dim_map = {
                        "rho2": ("bry_time", "s_rho", "xi_rho"),
                        "u2": ("bry_time", "s_rho", "xi_u"),
                        "v2": ("bry_time", "s_rho", "xi_rho"),
                        "rho1": ("bry_time", "xi_rho"),
                        "u1": ("bry_time", "xi_u"),
                        "v1": ("bry_time", "xi_rho"),
                    }
                else:
                    raise ValueError("Unrecognized dimension key encountered")

                if flag:
                    varlabel = "%sern" % boundary
                    slices4D = slicing_map[boundary]["4D"]
                    slices3D = slicing_map[boundary]["3D"]
                    slices2D = slicing_map[boundary]["2D"]

                    # Create variables
                    for varname, (typekey, long_name, units) in prog_vars.items():
                        dims = dim_map.get(typekey)
                        if dims is None:
                            raise ValueError(
                                f"Unknown grid type {typekey} for variable {varname}"
                            )
                        var = nc.createVariable(varname, "f8", dims, zlib=True)
                        var.long_name = varlabel + long_name
                        var.units = units

                    # Fill variables with data
                    ntime = self.zeta.shape()[0]
                    nc.variables[f"zeta_{boundary}"][:] = self.zeta[slices3D] * np.tile(
                        self.grid.maskr[slices2D], (ntime, 1)
                    )
                    for tracer in config["IBC_Options"]["tracers"]:
                        nc.variables[f"{tracer}_{boundary}"][:] = getattr(self, tracer)[
                            slices4D
                        ] * np.tile(self.mask3d()[slices3D], (ntime, 1, 1))
                    nc.variables[f"u_{boundary}"][:] = self.u[slices4D] * np.tile(
                        self.umask3d()[slices3D], (ntime, 1, 1)
                    )
                    nc.variables[f"v_{boundary}"][:] = self.v[slices4D] * np.tile(
                        self.vmask3d()[slices3D], (ntime, 1, 1)
                    )
                    nc.variables[f"ubar_{boundary}"][:] = self.ubar[slices3D] * np.tile(
                        self.grid.umask[slices2D], (ntime, 1)
                    )
                    nc.variables[f"vbar_{boundary}"][:] = self.vbar[slices3D] * np.tile(
                        self.grid.vmask[slices2D], (ntime, 1)
                    )

            return nc

        # Format filename
        if ibc == "ini":
            filename = config["IBC_Files"]["ini_file"]
        elif ibc == "bry":
            filename = config["IBC_Files"]["bry_file"]

        filename = filename.replace(
            ".nc", f"_{config['IBC_Options']['input_reader']}_{datename}.nc"
        )

        # Start writing netcdf file
        print("Writing CROCO file: %s" % filename)
        nc = netcdf.Dataset(filename, "w", format="NETCDF4")
        # Global attributes
        nc = define_global_attributes(nc, self, config, ibc)
        # Fixed dimensions
        nc = define_fixed_dimensions(nc, self)
        # Vertical coordinates
        nc = write_vertical_coordinates(nc, self)

        # Writing time dimension and variables
        if ibc == "ini":
            timedim = "time"
            scrum_units = (
                f"seconds since {config['IBC_Time_origin']['Yorig']}-"
                f"{config['IBC_Time_origin']['Morig']:02d}-"
                f"{config['IBC_Time_origin']['Dorig']:02d} "
                f"{config['IBC_Time_origin']['Horig']:02d}:00:00"
            )
            time_vars = {
                "ocean_time": (self.oceant, "time since initialization", "seconds"),
                "scrum_time": (self.scrumt, "time since initialization", scrum_units),
            }
        elif ibc == "bry":
            timedim = "bry_time"
            bry_time_units = (
                f"days since {config['IBC_Time_origin']['Yorig']}-"
                f"{config['IBC_Time_origin']['Morig']:02d}-"
                f"{config['IBC_Time_origin']['Dorig']:02d} "
                f"{config['IBC_Time_origin']['Horig']:02d}:00:00"
            )
            time_vars = {
                "bry_time": (self.oceant, "time for boundary data", bry_time_units)
            }

        nc.createDimension(timedim, None)
        for name, (val, desc, units) in time_vars.items():
            var = nc.createVariable(name, "f8", (timedim,), zlib=True)
            var.long_name = desc
            var.units = units
            var[:] = val
            if ibc == "bry":
                nc.variables["bry_time"].cycle = config["IBC_Option"]["cycle_bry"]

        if ibc == "ini":
            nc = ini_vars(nc, self, config)
        elif ibc == "bry":
            nc = bry_vars(nc, self, config)

        nc.close()
