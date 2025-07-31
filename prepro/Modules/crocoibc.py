import numpy as np
import Modules.sigmagrid_tools as sig_tools
import Modules.netcdf_tools as nc_tools
from Modules.crocogrid import CrocoGrid
import netCDF4 as netcdf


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
        nc.close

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
