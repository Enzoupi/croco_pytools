#!/usr/bin/env python3
# -*- coding: utf-8 -*-
import numpy as np
import scipy.interpolate as itp
from scipy.interpolate import griddata
from Modules.croco_class import CrocoGrid


def create_grid(config):
    """
    Function to create a lon/lat grid for CROCO based on Easygrid.
    If 'Agrif' is in the config dictionnary, it will build the lon/lat grid in reference with a parent grid defined as 'parent_grid' file path and name

    This function takes as input a config object which should contain:
        for parent grid or offline zoom grid:
            a 'Grid' object with:
                nx:      Number of grid point in the x direction
                ny:      Number of grid point in the y direction
                size_x:  Domain size in x-direction
                size_y:  Domain size in y-direction
                tra_lon: Desired longitude of grid center
                tra_lat: Desired latitude of grid center
                rot:     Rotation of grid direction (0: x direction is west-east)
        for an Agrif child grid:
            an 'Agrif' object with:
                coef:    Resolution refinement coefficient compared to the parent grid
                imin:    Starting index of the parent grid in x-direction
                imax:    Ending index of the parent grid in x-direction
                jmin:    Starting index of the parent grid in y-direction
                jmax:    Ending index of the parent grid in y-direction
            a 'Files' object including:
                parent_grid: path and name of the parent grid netcdf file
    """

    # Read parent grid in case of nest
    if "parent_grid" in config["Files"]:
        prt = CrocoGrid()
        prt.read(config["Files"]["parent_grid"])
    else:
        prt = None

    # Create lon/lat grid
    grid = CrocoGrid()
    if "Agrif" in config:
        inputs = InputsAGRIF(
            config["Agrif"]["coef"],
            config["Agrif"]["imin"],
            config["Agrif"]["imax"],
            config["Agrif"]["jmin"],
            config["Agrif"]["jmax"],
        )
        EasyGrid.AGRIFgrid(None, prt, inputs, grid)
    else:
        inputs = Inputs(
            config["Grid"]["tra_lon"],
            config["Grid"]["tra_lat"],
            config["Grid"]["size_x"],
            config["Grid"]["size_y"],
            config["Grid"]["nx"],
            config["Grid"]["ny"],
            config["Grid"]["rot"],
        )
        EasyGrid.easygrid(None, inputs, grid)

    return grid


class Inputs:
    """
    Object of inputs for Easygrid.easygrid
    """

    def __init__(self, tra_lon, tra_lat, size_x, size_y, nx, ny, rot):
        self.tra_lon = tra_lon
        self.tra_lat = tra_lat
        self.size_x = size_x
        self.size_y = size_y
        self.rot = rot
        self.nx = nx
        self.ny = ny


class InputsAGRIF:
    """
    Object of inputs for Easygrid.AGRIFgrid
    """

    def __init__(self, coef=3, imin=10, imax=27, jmin=8, jmax=28):
        """
        Initialize Inputs_c2c with default or specified values.

        Parameters:
        coef (int): Refinement coefficient.
        imin (int)
        imax (int)
        jmin (int)
        jmax (int)
        """
        self.coef = coef
        self.imin = imin
        self.imax = imax
        self.jmin = jmin
        self.jmax = jmax

    def __repr__(self):
        return (
            f"Inputs_c2c(coef={self.coef}, imin={self.imin}, "
            f"imax={self.imax}, jmin={self.jmin}, jmax={self.jmax})"
        )


class EasyGrid:
    """
    EasyGrid object. Implements both the easygrid computation, and
    the picture acquisition.
    """

    def easygrid(self, inputs, outputs):
        """
        Easy grid makes a rectangular, orthogonal grid with minimal gridsize variation
        It uses a Mercator projection around the equator and then rotates the sphere around its three axes to position the grid wherever it is desired.

        Inputs:
          nx:      Number of grid point in the x direction
          ny:      Number of grid point in the y direction
          size_x:  Domain size in x-direction
          size_y:  Domain size in y-direction
          tra_lon: Desired longitude of grid center
          tra_lat: Desired latitude of grid center
          rot:     Rotation of grid direction (0: x direction is west-east)

        Example:  > lon_rho,lat_rho,pm,pn,ang,lon_psi,lat_psi = easy_grid(30,20,4e6,3e6,-180,59,0)

        Translated to Python from EGRID (c) (Matlab) by Jeroen Molemaker, UCLA, 2008
        """

        def tra_sphere(lon1, lat1, tra):
            """
            Translate sphere about its y-axis
            Part of easy grid
            (c) 2008, Jeroen Molemaker, UCLA
            """

            n, m = lon1.shape
            tra = np.deg2rad(tra)  # translation in latitude direction

            # translate into x,y,z
            # conventions:  (lon,lat) = (0,0)  corresponds to (x,y,z) = ( 0,-r, 0)
            #               (lon,lat) = (0,90) corresponds to (x,y,z) = ( 0, 0, r)
            x1 = np.sin(lon1) * np.cos(lat1)
            y1 = np.cos(lon1) * np.cos(lat1)
            z1 = np.sin(lat1)

            """
            We will rotate these points around the small circle defined by
            the intersection of the sphere and the plane that
            is orthogonal to the line through (lon,lat) (90,0) and (-90,0)

            The rotation is in that plane around its intersection with
            aforementioned line.

            Since the plane is orthogonal to the x-axis (in my definition at least),
            rotations in the plane of the small circle maintain constant x and are around
            (x,y,z) = (x1,0,0)
            """

            rp1 = np.sqrt(y1**2 + z1**2)

            ap1 = 0.5 * np.pi * np.ones((n, m))
            tmpi = np.abs(y1) > 1.0e-5
            ap1[tmpi] = np.arctan(np.abs(z1[tmpi] / y1[tmpi]))
            tmpi = y1 < 0.0
            ap1[tmpi] = np.pi - ap1[tmpi]
            tmpi = z1 < 0.0
            ap1[tmpi] = -ap1[tmpi]

            ap2 = ap1 + tra
            x2 = x1.copy()
            y2 = rp1 * np.cos(ap2)
            z2 = rp1 * np.sin(ap2)

            # transformation from (x,y,z) to (lat,lon)
            lon2 = 0.5 * np.pi * np.ones((n, m))
            tmpi = np.abs(y2) > 1.0e-5
            lon2[tmpi] = np.arctan(np.abs(x2[tmpi] / y2[tmpi]))
            tmpi = y2 < 0.0
            lon2[tmpi] = np.pi - lon2[tmpi]
            tmpi = x2 < 0.0
            lon2[tmpi] = -lon2[tmpi]

            pr2 = np.sqrt(x2**2 + y2**2)
            lat2 = 0.5 * np.pi * np.ones((n, m))
            tmpi = np.abs(pr2) > 1.0e-5
            lat2[tmpi] = np.arctan(np.abs(z2[tmpi] / pr2[tmpi]))
            tmpi = z2 < 0.0
            lat2[tmpi] = -lat2[tmpi]

            return lon2, lat2

        def rot_sphere(lon1, lat1, rot):
            """
            Rotate sphere around its y-axis
            Part of Easy Grid
            (c) 2008, Jeroen Molemaker, UCLA
            """
            n, m = lon1.shape
            rot = np.deg2rad(rot)
            eps = 1e-20
            # translate into x,y,z
            # conventions:  (lon,lat) = (0,0)  corresponds to (x,y,z) = ( 0,-r, 0)
            #                   (lon,lat) = (0,90) corresponds to (x,y,z) = ( 0, 0, r)
            x1 = np.sin(lon1) * np.cos(lat1)
            y1 = np.cos(lon1) * np.cos(lat1)
            z1 = np.sin(lat1)
            """
            We will rotate these points around the small circle defined by
            the intersection of the sphere and the plane that
            is orthogonal to the line through (lon,lat) (0,0) and (180,0)

            The rotation is in that plane around its intersection with
            aforementioned line.

            Since the plane is orthogonal to the y-axis (in my definition at least),
            rotations in the plane of the small circle maintain constant y and are around
            (x,y,z) = (0,y1,0)
            """
            rp1 = np.sqrt(x1**2 + z1**2)

            ap1 = 0.5 * np.pi * np.ones((n, m))
            ap1[np.abs(x1) > eps] = np.arctan(
                np.abs(z1[np.abs(x1) > eps] / x1[np.abs(x1) > eps])
            )
            ap1[x1 < 0.0] = np.pi - ap1[x1 < 0.0]
            ap1[z1 < 0.0] = -ap1[z1 < 0.0]

            ap2 = ap1 + rot
            x2 = rp1 * np.cos(ap2)
            y2 = y1.copy()
            z2 = rp1 * np.sin(ap2)

            lon2 = 0.5 * np.pi * np.ones((n, m))
            lon2[np.abs(y2) > eps] = np.arctan(
                np.abs(x2[np.abs(y2) > eps] / y2[np.abs(y2) > eps])
            )
            lon2[y2 < 0.0] = np.pi - lon2[y2 < 0.0]
            lon2[x2 < 0.0] = -lon2[x2 < 0.0]

            pr2 = np.hypot(x2, y2)
            lat2 = 0.5 * np.pi * np.ones((n, m))
            lat2[np.abs(pr2) > eps] = np.arctan(
                np.abs(z2[np.abs(pr2) > eps] / pr2[np.abs(pr2) > eps])
            )
            lat2[z2 < 0] = -lat2[z2 < 0]

            return lon2, lat2

        # easygrid
        r_earth = 6371315.0  # Mean earth radius in metres (from scalars.h)

        size_x = inputs.size_x * 1000.0  # convert to meters
        size_y = inputs.size_y * 1000.0  # convert to meters

        # Mercator projection around the equator
        if size_y > size_x:
            length = np.float64(size_y)
            nl = np.float64(inputs.ny)
            width = np.float64(size_x)
            nw = np.float64(inputs.nx)
        else:
            length = np.float64(size_x)
            nl = np.float64(inputs.nx)
            width = np.float64(size_y)
            nw = np.float64(inputs.ny)

        dlon = length / r_earth
        lon1d = (dlon * np.arange(-0.5, nl + 1.5, 1.0) / nl) - (0.5 * dlon)

        mul = 1.0
        dlat = width / r_earth

        for it in range(100):
            y1 = np.log(np.tan((0.25 * np.pi) - (0.25 * dlat)))
            y2 = np.log(np.tan((0.25 * np.pi) + (0.25 * dlat)))
            y = ((y2 - y1) * np.arange(-0.5, nw + 1.5, 1.0) / nw) + y1

            lat1d = np.arctan(np.sinh(y))
            dlat_cen = 0.5 * (
                lat1d[np.int32(np.round(0.5 * nw))]
                - lat1d[np.int32(np.round(0.5 * nw) - 2)]
            )
            dlon_cen = dlon / nl
            mul = (dlat_cen / dlon_cen) * (length / width) * (nw / nl)
            dlat /= mul

        lon1de = (dlon * np.arange(-1.0, nl + 2.0, 1.0) / nl) - (0.5 * dlon)
        ye = ((y2 - y1) * np.arange(-1.0, nw + 2.0, 1.0) / nw) + y1
        lat1de = np.arctan(np.sinh(ye))
        lat1de /= mul

        lon1, lat1 = np.meshgrid(lon1d, lat1d)
        lone, late = np.meshgrid(lon1de, lat1de)
        lonu = 0.5 * (lon1[:, :-1] + lon1[:, 1:])
        latu = 0.5 * (lat1[:, :-1] + lat1[:, 1:])
        lonv = 0.5 * (lon1[:-1] + lon1[1:])
        latv = 0.5 * (lat1[:-1] + lat1[1:])

        if size_y > size_x:
            lon1, lat1 = rot_sphere(lon1, lat1, 90.0)
            lonu, latu = rot_sphere(lonu, latu, 90.0)
            lonv, latv = rot_sphere(lonv, latv, 90.0)
            lone, late = rot_sphere(lone, late, 90.0)

            lon1 = lon1[::-1].T
            lat1 = lat1[::-1].T
            lone = lone[::-1].T
            late = late[::-1].T

            lonu_tmp = lonv[::-1].T
            latu_tmp = latv[::-1].T
            lonv = lonu[::-1].T
            latv = latu[::-1].T
            lonu = lonu_tmp
            latu = latu_tmp

        lon2, lat2 = rot_sphere(lon1, lat1, inputs.rot)
        lonu, latu = rot_sphere(lonu, latu, inputs.rot)
        lonv, latv = rot_sphere(lonv, latv, inputs.rot)
        lone, late = rot_sphere(lone, late, inputs.rot)

        lon3, lat3 = tra_sphere(lon2, lat2, inputs.tra_lat)
        lonu, latu = tra_sphere(lonu, latu, inputs.tra_lat)
        lonv, latv = tra_sphere(lonv, latv, inputs.tra_lat)
        lone, late = tra_sphere(lone, late, inputs.tra_lat)

        lon4 = lon3 + np.deg2rad(inputs.tra_lon)
        lonu += np.deg2rad(inputs.tra_lon)
        lonv += np.deg2rad(inputs.tra_lon)
        lone += np.deg2rad(inputs.tra_lon)

        pi2 = 2 * np.pi
        lon4[lon4 < -np.pi] += pi2
        lonu[lonu < -np.pi] += pi2
        lonv[lonv < -np.pi] += pi2
        lone[lone < -np.pi] += pi2
        lat4 = lat3.copy()

        outputs.lon = np.rad2deg(lon4)
        outputs.lat = np.rad2deg(lat4)
        outputs.lonu = np.rad2deg(lonu)
        outputs.latu = np.rad2deg(latu)
        outputs.lonv = np.rad2deg(lonv)
        outputs.latv = np.rad2deg(latv)
        outputs.lonp = np.rad2deg(lone)
        outputs.latp = np.rad2deg(late)

        # Compute pm and pn
        outputs.pm, outputs.pn = compute_pm_pn(
            outputs.lonu, outputs.latu, outputs.lonv, outputs.latv, outputs.lon
        )

        # Compute angles of local grid positive x-axis relative to east
        outputs.angle = compute_grid_angle(outputs.lonu, outputs.latu, outputs.lon)

        return outputs

    def AGRIFgrid(self, prt_grd, inputs, outputs):
        [Mp, Lp] = prt_grd.lon.shape

        igrdp = np.arange(0, Lp - 1)
        jgrdp = np.arange(0, Mp - 1)
        igrdr = np.arange(0, Lp)
        jgrdr = np.arange(0, Mp)
        igrdu = np.arange(0, Lp - 1)
        jgrdu = np.arange(0, Mp)
        igrdv = np.arange(0, Lp)
        jgrdv = np.arange(0, Mp - 1)

        [iprtgrd_p, jprtgrd_p] = np.meshgrid(igrdp, jgrdp)
        [iprtgrd_r, jprtgrd_r] = np.meshgrid(igrdr, jgrdr)
        [iprtgrd_u, jprtgrd_u] = np.meshgrid(igrdp, jgrdr)
        [iprtgrd_v, jprtgrd_v] = np.meshgrid(igrdr, jgrdp)

        bbound_east = 1
        bbound_west = 1
        bbound_south = 1
        bbound_north = 1

        while bbound_east | bbound_west | bbound_south | bbound_north:
            ipch = np.arange(
                inputs.imin, inputs.imax + 0.5 / inputs.coef, 1 / inputs.coef
            )
            jpch = np.arange(
                inputs.jmin, inputs.jmax + 0.5 / inputs.coef, 1 / inputs.coef
            )
            ################
            irch = np.arange(
                inputs.imin + 0.5 - 0.5 / inputs.coef,
                inputs.imax + 0.5 + 0.75 / inputs.coef,
                1 / inputs.coef,
            )
            jrch = np.arange(
                inputs.jmin + 0.5 - 0.5 / inputs.coef,
                inputs.jmax + 0.5 + 0.75 / inputs.coef,
                1 / inputs.coef,
            )

            [ichildgrd_p, jchildgrd_p] = np.meshgrid(ipch, jpch)
            [ichildgrd_r, jchildgrd_r] = np.meshgrid(irch, jrch)
            [ichildgrd_u, jchildgrd_u] = np.meshgrid(ipch, jrch)
            [ichildgrd_v, jchildgrd_v] = np.meshgrid(irch, jpch)

            spline_lonp = itp.RectBivariateSpline(jgrdp, igrdp, prt_grd.lonp)
            spline_latp = itp.RectBivariateSpline(jgrdp, igrdp, prt_grd.latp)
            outputs.lonp = spline_lonp(jchildgrd_p, ichildgrd_p, grid=False)
            outputs.latp = spline_latp(jchildgrd_p, ichildgrd_p, grid=False)
            ###############
            spline_lonr = itp.RectBivariateSpline(jgrdr, igrdr, prt_grd.lon)
            spline_latr = itp.RectBivariateSpline(jgrdr, igrdr, prt_grd.lat)
            outputs.lon = spline_lonr(jchildgrd_r, ichildgrd_r, grid=False)
            outputs.lat = spline_latr(jchildgrd_r, ichildgrd_r, grid=False)
            ###############
            spline_lonu = itp.RectBivariateSpline(jgrdu, igrdu, prt_grd.lonu)
            spline_latu = itp.RectBivariateSpline(jgrdu, igrdu, prt_grd.latu)
            outputs.lonu = spline_lonu(jchildgrd_u, ichildgrd_u, grid=False)
            outputs.latu = spline_latu(jchildgrd_u, ichildgrd_u, grid=False)
            ###############
            spline_lonv = itp.RectBivariateSpline(jgrdv, igrdv, prt_grd.lonv)
            spline_latv = itp.RectBivariateSpline(jgrdv, igrdv, prt_grd.latv)
            outputs.lonv = spline_lonv(jchildgrd_v, ichildgrd_v, grid=False)
            outputs.latv = spline_latv(jchildgrd_v, ichildgrd_v, grid=False)
            #################

            maskr_coarse = griddata(
                (jprtgrd_r.ravel(), iprtgrd_r.ravel()),
                prt_grd.maskr.ravel(),
                (jchildgrd_r.ravel(), ichildgrd_r.ravel()),
                method="nearest",
            )

            maskr_coarse = np.reshape(
                maskr_coarse, [jchildgrd_r.shape[0], jchildgrd_r.shape[1]]
            )

            eastchk = abs(maskr_coarse[:, -2] - maskr_coarse[:, -1])
            westchk = abs(maskr_coarse[:, 0] - maskr_coarse[:, 1])
            southchk = abs(maskr_coarse[0, :] - maskr_coarse[1, :])
            northchk = abs(maskr_coarse[-2, :] - maskr_coarse[-1, :])

            if sum(eastchk) != 0:
                inputs.imax = inputs.imax + 1
                bbound_east = 1
                print("==> East limits displacement +1")
            else:
                bbound_east = 0

            if sum(westchk) != 0:
                inputs.imin = inputs.imin - 1
                bbound_west = 1
                print("==> West limits displacement -1")
            else:
                bbound_west = 0

            if sum(southchk) != 0:
                inputs.jmin = inputs.jmin - 1
                bbound_south = 1
                print("==> South limits displacement -1")
            else:
                bbound_south = 0

            if sum(northchk) != 0:
                inputs.jmax = inputs.jmax + 1
                bbound_north = 1
                print("==> North limits displacement +1")
            else:
                bbound_north = 0

        # Compute pm and pn
        outputs.pm, outputs.pn = compute_pm_pn(
            outputs.lonu, outputs.latu, outputs.lonv, outputs.latv, outputs.lon
        )

        # Compute angles of local grid positive x-axis relative to east
        outputs.angle = compute_grid_angle(outputs.lonu, outputs.latu, outputs.lon)

        return outputs


def gc_dist(lon1, lat1, lon2, lat2):
    """
    Use Haversine formula to calculate distance
    between one point and another
    Warning : here lon, lat in radians
    """

    r_earth = 6371315.0  # Mean earth radius in metres (from scalars.h

    dlat = lat2 - lat1
    dlon = lon2 - lon1
    dang = 2.0 * np.arcsin(
        np.sqrt(
            np.power(np.sin(0.5 * dlat), 2)
            + np.cos(lat2) * np.cos(lat1) * np.power(np.sin(0.5 * dlon), 2)
        )
    )
    return r_earth * dang  # distance


def compute_pm_pn(lon_u, lat_u, lon_v, lat_v, lon_rho):
    """
    Compute pm and pn CROCO metrics from lon/lat
    """
    lonu = np.deg2rad(lon_u)
    latu = np.deg2rad(lat_u)
    lonv = np.deg2rad(lon_v)
    latv = np.deg2rad(lat_v)
    lonr = np.deg2rad(lon_rho)

    pmu = gc_dist(lonu[:, :-1], latu[:, :-1], lonu[:, 1:], latu[:, 1:])
    pm = np.zeros_like(lonr)
    pm[:, 1:-1] = pmu
    pm[:, 0] = pm[:, 1]
    pm[:, -1] = pm[:, -2]
    pm = 1.0 / pm

    pnv = gc_dist(lonv[:-1], latv[:-1], lonv[1:], latv[1:])
    pn = np.zeros_like(lonr)
    pn[1:-1] = pnv
    pn[0] = pn[1]
    pn[-1] = pn[-2]
    pn = 1.0 / pn

    return pm, pn


def compute_grid_angle(lon_u, lat_u, lon_rho):
    """
    Compute angles of local grid positive x-axis relative to east
    """
    pi2 = 2 * np.pi
    lonu = np.deg2rad(lon_u)
    latu = np.deg2rad(lat_u)
    lonr = np.deg2rad(lon_rho)

    dellat = latu[:, 1:] - latu[:, :-1]
    dellon = lonu[:, 1:] - lonu[:, :-1]
    dellon[dellon > np.pi] -= pi2
    dellon[dellon < -np.pi] += pi2
    dellon = dellon * np.cos(0.5 * (latu[:, 1:] + latu[:, :-1]))

    ang = np.zeros_like(lonr)
    ang_s = np.arctan(dellat / (dellon + 1.0e-16))
    deli = np.logical_and(dellon < 0.0, dellat < 0.0)
    ang_s[deli] -= np.pi

    deli = np.logical_and(dellon < 0.0, dellat >= 0.0)
    ang_s[deli] += np.pi
    ang_s[ang_s > np.pi] -= np.pi
    ang_s[ang_s < -np.pi] += np.pi

    ang[:, 1:-1] = ang_s
    ang[:, 0] = ang[:, 1]
    ang[:, -1] = ang[:, -2]

    return ang
