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
        self.grid_file = None

    def read(self, filename):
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

    def select_boundary(self, boundary, width=3):
        """
        Selects and sets attributes for a specified boundary ('north', 'south', 'east', 'west').

        Parameters:
        - boundary (str): one of 'north', 'south', 'east', 'west'
        - width (int): number of grid cells to include from the boundary
        """
        boundary = boundary.lower()
        if boundary not in ("north", "south", "east", "west"):
            raise ValueError("Boundary must be one of: 'north', 'south', 'east', 'west'")

        if boundary == "north":
            indices = np.s_[-width:, :]
        elif boundary == "south":
            indices = np.s_[:width, :]
        elif boundary == "east":
            indices = np.s_[:, -width:]
        elif boundary == "west":
            indices = np.s_[:, :width]

        for var in ["h", "lon", "lat", "lonu", "latu", "lonv", "latv", "maskr", "umask", "vmask", "angle"]:
            setattr(self, var, getattr(self, var)[indices])

        return self

    def WEST_grid(self, indices=np.s_[:, 0:2]):
        """Defines some vars for Western grid
        Indices use numpy object slice to avoid eval.
        """
        self.h_west = self.h[indices]
        self.lon_west = self.lon[indices]
        self.lat_west = self.lat[indices]
        self.lonu_west = self.lonu[indices]
        self.latu_west = self.latu[indices]
        self.lonv_west = self.lonv[indices]
        self.latv_west = self.latv[indices]
        self.maskr_west = self.maskr[indices]
        self.umask_west = self.umask[indices]
        self.vmask_west = self.vmask[indices]
        self.angle_west = self.angle[indices]

        return self

    def EAST_grid(self, indices=np.s_[:, -2:]):
        """Defines vars for Eastern grid
        Indices use numpy object slice to avoid eval.
        """
        self.h_east = self.h[indices]
        self.lon_east = self.lon[indices]
        self.lat_east = self.lat[indices]
        self.lonu_east = self.lonu[indices]
        self.latu_east = self.latu[indices]
        self.lonv_east = self.lonv[indices]
        self.latv_east = self.latv[indices]
        self.maskr_east = self.maskr[indices]
        self.umask_east = self.umask[indices]
        self.vmask_east = self.vmask[indices]
        self.angle_east = self.angle[indices]
        return self

    def SOUTH_grid(self, indices=np.s_[0:2, :]):
        """Defines vars for Southern grid
        Indices use numpy object slice to avoid eval.
        """
        self.h_south = self.h[indices]
        self.lon_south = self.lon[indices]
        self.lat_south = self.lat[indices]
        self.lonu_south = self.lonu[indices]
        self.latu_south = self.latu[indices]
        self.lonv_south = self.lonv[indices]
        self.latv_south = self.latv[indices]
        self.maskr_south = self.maskr[indices]
        self.umask_south = self.umask[indices]
        self.vmask_south = self.vmask[indices]
        self.angle_south = self.angle[indices]
        return self

    def NORTH_grid(self, indices=np.s_[-2:, :]):
        """Defines vars for Northern grid
        Indices use numpy object slice to avoid eval.
        """
        self.h_north = self.h[indices]
        self.lon_north = self.lon[indices]
        self.lat_north = self.lat[indices]
        self.lonu_north = self.lonu[indices]
        self.latu_north = self.latu[indices]
        self.lonv_north = self.lonv[indices]
        self.latv_north = self.latv[indices]
        self.maskr_north = self.maskr[indices]
        self.umask_north = self.umask[indices]
        self.vmask_north = self.vmask[indices]
        self.angle_north = self.angle[indices]
        return self
