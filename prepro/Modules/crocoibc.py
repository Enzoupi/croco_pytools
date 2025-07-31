import numpy as np
import Modules.sigmagrid_tools as sig_tools
import Modules.netcdf_tools as nc_tools
from Modules.crocogrid import CrocoGrid
import netCDF4 as netcdf
from datetime import datetime
from collections import OrderedDict


class CrocoIBC(object):
    def __init__(self):
        self.zeta = (None,)
        self.temp = (None,)
        self.salt = (None,)
        self.u = (None,)
        self.v = (None,)
        self.ubar = (None,)
        self.vbar = (None,)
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

    def save(self, config):
        # Format filename
        ini_filename = config["IBC_Files"]["ini_file"]
        ini_date = f"Y{config['IBC_Dates']['Yini']}M{config['IBC_Dates']['Mini']:02d}"
        ini_filename = ini_filename.replace(
            ".nc", f"_{config['IBC_Options']['input_reader']}_{ini_date}.nc"
        )

        print("Writing CROCO file: %s" % ini_filename)
        # Open file with context manager
        nc = netcdf.Dataset(ini_filename, "w", format="NETCDF4")

        # === Global attributes
        nc.setncatts(
            {
                "created": datetime.now().isoformat(),
                "type": "CROCO initial file produced by make_ini.py",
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

        # === Dimensions
        ny, nx = self.grid.lon.shape
        nc.createDimension("xi_rho", nx)
        nc.createDimension("xi_u", nx - 1)
        nc.createDimension("eta_rho", ny)
        nc.createDimension("eta_v", ny - 1)
        nc.createDimension("s_rho", self.N)
        nc.createDimension("s_w", self.N + 1)
        nc.createDimension("time", None)
        nc.createDimension("one", 1)

        # === Time variables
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
        for name, (val, desc, units) in time_vars.items():
            var = nc.createVariable(name, "f8", ("time",), zlib=True)
            var.long_name = desc
            var.units = units
            var[:] = val

        # === Scalar variables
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

        # === 1D vertical structure variables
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

        # === Prognostic variables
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

        # Create and fill variables
        for varname, (typekey, long_name, units) in prog_vars.items():
            dims = dim_map.get(typekey)
            if dims is None:
                raise ValueError(f"Unknown grid type {typekey} for variable {varname}")
            var = nc.createVariable(varname, "f8", dims, zlib=True)
            var.long_name = long_name
            var.units = units

        # === Fill variables with data
        nc.variables["zeta"][0, :, :] = self.zeta * self.grid.maskr

        for tracer in config["IBC_Options"]["tracers"]:
            nc.variables[tracer][0, :, :, :] = getattr(self, tracer) * self.mask3d()

        nc.variables["u"][0, :, :, :] = self.u * self.umask3d()
        nc.variables["v"][0, :, :, :] = self.v * self.vmask3d()
        nc.variables["ubar"][0, :, :] = self.ubar * self.grid.umask
        nc.variables["vbar"][0, :, :] = self.vbar * self.grid.vmask

        nc.close()
