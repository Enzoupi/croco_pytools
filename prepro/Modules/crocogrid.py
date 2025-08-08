import numpy as np
import Modules.netcdf_tools as nc_tools
import netCDF4 as netcdf


def get_lon_convention(lonvals):
    lonmax = np.nanmax(lonvals)
    return "0_360" if lonmax > 180 else "-180_180"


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
            raise ValueError(
                "Boundary must be one of: 'north', 'south', 'east', 'west'"
            )

        if boundary == "north":
            indices = np.s_[-width:, :]
        elif boundary == "south":
            indices = np.s_[:width, :]
        elif boundary == "east":
            indices = np.s_[:, -width:]
        elif boundary == "west":
            indices = np.s_[:, :width]

        for var in [
            "h",
            "lon",
            "lat",
            "lonu",
            "latu",
            "lonv",
            "latv",
            "maskr",
            "umask",
            "vmask",
            "angle",
        ]:
            setattr(self, var, getattr(self, var)[indices])

        return self

    def lon_conv(self):
        # Detect croco grid longitude convention
        croco_convention = get_lon_convention(self.lon)
        # print(f"  CROCO longitude convention: {croco_convention}")
        # Information about the domain
        if croco_convention == "-180_180":
            crosses_0 = self.lonmin() < 0 and self.lonmax() > 0
            # print(f"  CROCO grid crosses prime meridian: {crosses_0}")
        else:
            crosses_dl = (self.lonmax() - self.lonmin()) > 180
            # print(f"  CROCO grid crosses dateline: {crosses_dl}")

        return croco_convention
