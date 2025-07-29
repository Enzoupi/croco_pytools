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
        self.grid = CrocoGrid()
        self.theta_s = None
        self.theta_b = None
        self.hc = None
        self.N = None
        self.sc_r = None

    def read(self, filename, sigma_params=None, grid=None):
        print("Reading CROCO file: %s" % filename)
        self.grid_file = filename
        nc = netcdf.Dataset(filename, "r")
        self.zeta = nc_tools.read_nc(filename, "zeta")
        self.temp = nc_tools.read_nc(filename, "temp")
        self.salt = nc_tools.read_nc(filename, "salt")
        self.u = nc_tools.read_nc(filename, "u")
        self.v = nc_tools.read_nc(filename, "v")
        self.ubar = nc_tools.read_nc(filename, "ubar")
        self.vbar = nc_tools.read_nc(filename, "vbar")
        if grid is not None:
            self.grid.lon = nc_tools.read_nc(filename, "lon_rho")
            self.grid.lat = nc_tools.read_nc(filename, "lat_rho")
            self.grid.lonu = nc_tools.read_nc(filename, "lon_u")
            self.grid.latu = nc_tools.read_nc(filename, "lat_u")
            self.grid.lonv = nc_tools.read_nc(filename, "lon_v")
            self.grid.latv = nc_tools.read_nc(filename, "lat_v")
            self.grid.lonp = nc_tools.read_nc(filename, "lon_psi")
            self.grid.latp = nc_tools.read_nc(filename, "lat_psi")
            self.grid.pm = nc_tools.read_nc(filename, "pm")
            self.grid.pn = nc_tools.read_nc(filename, "pn")
            self.grid.maskr = nc_tools.read_nc(filename, "mask_rho")
            self.grid.angle = nc_tools.read_nc(filename, "angle")
            self.grid.h = nc_tools.read_nc(filename, "h")
            self.grid.hraw = nc_tools.read_nc(filename, "hraw")
            self.grid.f = nc_tools.read_nc(filename, "f")
            self.grid.umask = self.maskr[:, 0:-1] * self.maskr[:, 1:]
            self.grid.vmask = self.maskr[0:-1, :] * self.maskr[1:, :]
            self.grid.pmask = self.umask[0:-1, :] * self.umask[1:, :]
        if sigma_params is not None:
            self.theta_s = np.double(sigma_params["theta_s"])
            self.theta_b = np.double(sigma_params["theta_b"])
            self.hc = np.double(sigma_params["hc"])
            self.N = np.double(sigma_params["N"])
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
