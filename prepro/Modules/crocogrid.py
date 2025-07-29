import numpy as np
import Modules.netcdf_tools as nc_tools
import netCDF4 as netcdf


class CrocoGrid(object):
    def __init__(self):
        self.lon = (None,)
        self.lat = (None,)
        self.lonu = (None,)
        self.latu = (None,)
        self.lonv = (None,)
        self.latv = (None,)
        self.lonp = (None,)
        self.latp = (None,)
        self.pm = (None,)
        self.pn = (None,)
        self.angle = (None,)
        self.f = (None,)
        self.h = (None,)
        self.hraw = (None,)
        self.maskr = (None,)
        self.umask = (None,)
        self.vmask = (None,)
        self.pmask = (None,)

    def read(self, filename, sigma_params=None):
        print("Reading CROCO grid: %s" % filename)
        self.grid_file = filename
        nc = netcdf.Dataset(filename, "r")
        self.lon = nc_tools.read_nc(filename, "lon_rho")
        self.lat = nc_tools.read_nc(filename, "lat_rho")
        self.lonu = nc_tools.read_nc(filename, "lon_u")
        self.latu = nc_tools.read_nc(filename, "lat_u")
        self.lonv = nc_tools.read_nc(filename, "lon_v")
        self.latv = nc_tools.read_nc(filename, "lat_v")
        self.lonp = nc_tools.read_nc(filename, "lon_psi")
        self.latp = nc_tools.read_nc(filename, "lat_psi")
        self.pm = nc_tools.read_nc(filename, "pm")
        self.pn = nc_tools.read_nc(filename, "pn")
        self.maskr = nc_tools.read_nc(filename, "mask_rho")
        self.angle = nc_tools.read_nc(filename, "angle")
        self.h = nc_tools.read_nc(filename, "h")
        self.hraw = nc_tools.read_nc(filename, "hraw")
        self.f = nc_tools.read_nc(filename, "f")
        self.umask = self.maskr[:, 0:-1] * self.maskr[:, 1:]
        self.vmask = self.maskr[0:-1, :] * self.maskr[1:, :]
        self.pmask = self.umask[0:-1, :] * self.umask[1:, :]
        nc.close

    def lonmin(self):
        return np.min(self.lon)

    def lonmax(self):
        return np.max(self.lon)

    def latmin(self):
        return np.min(self.lat)

    def latmax(self):
        return np.max(self.lat)

    def WEST_grid(self, indices="[:,0:2]"):
        """
        Defines some vars for Western grid
        """
        self.h_west = eval("".join(("self.h", indices)))
        self.lon_west = eval("".join(("self.lon", indices)))
        self.lat_west = eval("".join(("self.lat", indices)))
        self.lonu_west = eval("".join(("self.lonu", indices)))
        self.latu_west = eval("".join(("self.latu", indices)))
        self.lonv_west = eval("".join(("self.lonv", indices)))
        self.latv_west = eval("".join(("self.latv", indices)))
        self.maskr_west = eval("".join(("self.maskr", indices)))
        self.umask_west = eval("".join(("self.umask", indices)))
        self.vmask_west = eval("".join(("self.vmask", indices)))
        self.angle_west = eval("".join(("self.angle", indices)))

        return self

    def EAST_grid(self, indices="[:,-2:]"):
        """
        Defines some vars for Western grid
        """
        self.h_east = eval("".join(("self.h", indices)))
        self.lon_east = eval("".join(("self.lon", indices)))
        self.lat_east = eval("".join(("self.lat", indices)))
        self.lonu_east = eval("".join(("self.lonu", indices)))
        self.latu_east = eval("".join(("self.latu", indices)))
        self.lonv_east = eval("".join(("self.lonv", indices)))
        self.latv_east = eval("".join(("self.latv", indices)))
        self.maskr_east = eval("".join(("self.maskr", indices)))
        self.umask_east = eval("".join(("self.umask", indices)))
        self.vmask_east = eval("".join(("self.vmask", indices)))
        self.angle_east = eval("".join(("self.angle", indices)))

        return self

    def SOUTH_grid(self, indices="[0:2,:]"):
        """
        Defines some vars for Western grid
        """
        self.h_south = eval("".join(("self.h", indices)))
        self.lon_south = eval("".join(("self.lon", indices)))
        self.lat_south = eval("".join(("self.lat", indices)))
        self.lonu_south = eval("".join(("self.lonu", indices)))
        self.latu_south = eval("".join(("self.latu", indices)))
        self.lonv_south = eval("".join(("self.lonv", indices)))
        self.latv_south = eval("".join(("self.latv", indices)))
        self.maskr_south = eval("".join(("self.maskr", indices)))
        self.umask_south = eval("".join(("self.umask", indices)))
        self.vmask_south = eval("".join(("self.vmask", indices)))
        self.angle_south = eval("".join(("self.angle", indices)))

        return self

    def NORTH_grid(self, indices="[-2:,:]"):
        """
        Defines some vars for Western grid
        """
        self.h_north = eval("".join(("self.h", indices)))
        self.lon_north = eval("".join(("self.lon", indices)))
        self.lat_north = eval("".join(("self.lat", indices)))
        self.lonu_north = eval("".join(("self.lonu", indices)))
        self.latu_north = eval("".join(("self.latu", indices)))
        self.lonv_north = eval("".join(("self.lonv", indices)))
        self.latv_north = eval("".join(("self.latv", indices)))
        self.maskr_north = eval("".join(("self.maskr", indices)))
        self.umask_north = eval("".join(("self.umask", indices)))
        self.vmask_north = eval("".join(("self.vmask", indices)))
        self.angle_north = eval("".join(("self.angle", indices)))

        return self
