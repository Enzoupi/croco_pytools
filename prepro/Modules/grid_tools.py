#!/usr/bin/env python3
# -*- coding: utf-8 -*-
import numpy as np
import xarray as xr
import Readers.topo_reader as topo_reader
import Modules.toolsf as toolsf

import scipy.interpolate as itp
import regionmask
import geopandas as gp
import pandas as pd
from itertools import product
import sys
from Modules.crocogrid import CrocoGrid
from Modules.easygrid import EasyGrid, Inputs, InputsAGRIF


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


def create_mask_and_topo(config, grid):
    """
    Function to build the mask and smoothed topography for CROCO.
    In case of child grid, it ensures a merging area with the parent grid.

    This function takes as input
        config : object which should contain:
            a 'Smoothing_params' object with:
                hmin        : Minimum depth [m] used at the shore
                hmax        : Maximum depth [m]. Limits bathymetry to prevent extrapolation below available input levels.
                inter_rad   : Interpolation radius (in grid points) for the CROCO grid. Typically between 2 and 8.
                rfact       : Maximum slope parameter, r-fact = grad(h)/h, used during smoothing. Lower values yield smoother results.
                smooth_meth : Smoothing method to use. Options: 'smooth', 'lsmooth', 'lsmooth_legacy', 'lsmooth2', 'lsmooth1', 'cond_rx0_topo'
            a 'Files' object including:
                topofile   : Path/name of the source bathymetry file
                shp_file   : Path/name of the source coastline file
                output_file: Path/name of the CROCO grid file that will be created
                parent_grid: Path and name of the parent grid netcdf file. FOR CHILD GRID ONLY
            a 'Single_Connect' object including:
                sgl_connect : True/FalseActivate/Deactivate functionality
                sgl_index1  : Index of the starting point (in the main water body) in x-direction
                sgl_index2  : Index of the starting point (in the main water body) in y-direction
            FOR CHILD GRIDS ONLY, a 'Open_Boundary_Condition' object containing:
                north       : True/False flag
                south       : True/False flag
                west        : True/False flag
                east        : True/False flag
                merging_area: number of points for merging parent and child bathymetry
        grid : object containing the CROCO grid
    """

    # Read parent grid in case of nest
    if "parent_grid" in config["Files"]:
        prt = CrocoGrid()
        prt.read(config["Files"]["parent_grid"])
    else:
        prt = None

    if "Agrif" in config:
        hmin = np.nanmin(prt.h)
        hmax = np.nanmax(prt.h)
        coef = config["Agrif"]["coef"]
    else:
        hmin = config["Smoothing_params"]["hmin"]  # None
        hmax = config["Smoothing_params"]["hmax"]  # None
        coef = None
        # je ne comprends pas pourquoi hmin et hmax étaient None ici

    inputs_smth_ = Inputs_smth(
        config["Smoothing_params"]["hmin"],
        config["Smoothing_params"]["hmax"],
        config["Smoothing_params"]["interp_rad"],
        config["Smoothing_params"]["rfact"],
        config["Smoothing_params"]["smooth_meth"],
    )

    GetTopo.topo(
        None,
        grid,
        config["Files"]["topofile"],
        config["Files"]["shp_file"],
        smooth=inputs_smth_,
        hmin=hmin,
        hmax=hmax,
        sgl_connect=[
            config["Single_Connect"]["sgl_connect"],
            config["Single_Connect"]["sgl_index1"],
            config["Single_Connect"]["sgl_index2"],
        ],
        prt_grd=prt,
        coef=coef,
    )

    # Match parent/child topo for child grid case
    if "parent_grid" in config["Files"]:
        GetTopo.match_topo(None, prt, grid, config["Open_Boundary_Condition"])

    return grid


def smooth_after_mask_edit(config, grid):
    """
    Applies smoothing to a grid object after mask editing, as smoothing is dependent on the mask.

    Parameters:
    -----------
    config : object containing the parameters
    grid    : CrocoGrid object

    Returns:
    --------
    grid : CrocoGrid object
        The modified grid with applied smoothing.
    """

    # Retrieve the smoothing function dynamically from toolsf module
    smoothing_function = getattr(toolsf, config["Smoothing_params"]["smooth_meth"])
    topo = smoothing_function(
        grid.h,
        config["Smoothing_params"]["hmin"],
        config["Smoothing_params"]["hmax"],
        config["Smoothing_params"]["rfact"],
        grid.maskr,
    )

    # Update the grid's depth attribute
    grid.h = topo

    print(
        "Grid smoothed again, taking into account the freshly modified mask/the modified bathy"
    )

    return grid


class Inputs_smth:
    """
    Object of inputs for GetTopo.topo smoothing
    """

    def __init__(self, depthmin, depthmax, smthr, rfact, smooth):
        self.depthmin = depthmin
        self.depthmax = depthmax
        self.smthr = smthr
        self.rfact = rfact
        self.smooth = smooth


class GetTopo:
    """
    GetTopo object.  At present this class will identify and read nc files from:
      ETOPO
      GEBCO
      Romstools (etopo2.nc; http://www.romsagrif.org)

    The default topography is an Etopo5 file (etopo5.nc).
    A file selector is available to point to choose alternative topo products.
    """

    def nearest1d(self, point, array):
        """
        Return index of nearest point in array
        """
        return np.argmin(np.abs(array - point))

    def topo(
        self,
        outputs,
        topo_file,
        shpfile,
        smooth=None,
        hmin=None,
        hmax=None,
        sgl_connect=None,
        prt_grd=None,
        coef=None,
    ):
        if smooth is not None:
            rd = smooth.smthr
        else:
            rd = 1

        topo_type = topo_reader.lookvar(topo_file)
        if "srtm" in topo_type.keys():
            srtm_file = "/".join(topo_file.split("/")[:-1])
            topo = toolsf.srtopo(
                srtm_file, outputs.lon, outputs.lat, outputs.pm, outputs.pn, rd
            )
        else:
            lonmin, lonmax, latmin, latmax = toolsf.roms_grid_geo_bounds(
                outputs.lon, outputs.lat, rd
            )
            topo_lon, topo_lat, topo = topo_periodicity(
                topo_file, [lonmin, lonmax, latmin, latmax]
            )
            print("Interpolating topography to CROCO grid")
            topo = toolsf.compute_hraw(
                topo_lon,
                topo_lat,
                topo.T,
                outputs.lon,
                outputs.lat,
                outputs.pm,
                outputs.pn,
                rd,
            )
            print("Finished interpolating")

        if smooth is not None:
            outputs.hraw = topo
            if hmin is not None and hmax is not None:  # Means you are in zoom AGRIF
                GetMask.mask(
                    GetMask,
                    outputs,
                    shpfile,
                    hmin=hmin,
                    sgl_connect=sgl_connect,
                    prt_grd=prt_grd,
                    ref_coef=coef,
                )
                topo = eval(
                    "".join(
                        (
                            "toolsf.",
                            smooth.smooth,
                            "(topo,hmin,hmax, \
                                    smooth.rfact,outputs.maskr)",
                        )
                    )
                )
            else:
                if prt_grd is not None:  # compute approximatively the ref coeff
                    coef = int(np.nanmean(outputs.pm) / np.nanmean(prt_grd.pm))
                    print("ratio between prt and chld grid is approx:", coef)

                GetMask.mask(
                    GetMask,
                    outputs,
                    shpfile,
                    hmin=smooth.depthmin,
                    sgl_connect=sgl_connect,
                    prt_grd=prt_grd,
                )
                topo = eval(
                    "".join(
                        (
                            "toolsf.",
                            smooth.smooth,
                            "(topo,smooth.depthmin,smooth.depthmax, \
                                    smooth.rfact,outputs.maskr)",
                        )
                    )
                )
            outputs.h = topo
            return outputs
        else:
            outputs.hraw = topo
            return outputs

    def match_topo(self, prt, outputs, obc):
        mask_tmp = np.copy(outputs.maskr)
        topo = toolsf.r2r_match_topo(
            obc["west"],
            obc["east"],
            obc["south"],
            obc["north"],
            obc["merging_area"],
            outputs.lon.T,
            outputs.lat.T,
            outputs.h.T,
            mask_tmp.T,
            prt.lon.T,
            prt.lat.T,
            prt.h.T,
        )
        outputs.h = topo.T
        return outputs

    # end class GetTopo


class GetMask:
    def outline(lon, lat):
        """
        Return lon, lat of perimeter around the grid
        """

        def func(var):
            return np.hstack(
                [var[:, 0], var[-1, 1:-1], var[::-1, -1], var[0, ::-1][1:]]
            )

        return func(lon), func(lat)

    def process_mask(maskin):
        print("Processing mask to close narrow bay and narrow land (1 point wide)")
        maskout = np.copy(maskin)
        [M, L] = maskout.shape
        neibmask = 0.0 * maskout
        neibmask[2:-2, 2:-2] = (
            maskout[1:-3, 2:-2]
            + maskout[3:-1, 2:-2]
            + maskout[2:-2, 1:-3]
            + maskout[2:-2, 3:-1]
        )
        cpt = 0

        while (
            np.sum(
                ((neibmask[2:-2, 2:-2] >= 3) & (maskout[2:-2, 2:-2] == 0))
                | ((neibmask[2:-2, 2:-2] <= 1) & (maskout[2:-2, 2:-2] == 1))
            )
            > 0
        ):
            cpt += 1
            maskout[(neibmask >= 3) & (maskout == 0)] = 1
            maskout[(neibmask <= 1) & (maskout == 1)] = 0

            neibmask[2:-2, 2:-2] = (
                maskout[1:-3, 2:-2]
                + maskout[3:-1, 2:-2]
                + maskout[2:-2, 1:-3]
                + maskout[2:-2, 3:-1]
            )
            if cpt > 15:
                print("Process mask did not converge inside the domain")
                break

        maskout[:, 0:2] = maskin[:, 0:2]
        maskout[:, -2:] = maskin[:, -2:]
        maskout[0:2, :] = maskin[0:2, :]
        maskout[-2:, :] = maskin[-2:, :]

        return maskout

    #     def mask(self, outputs,gfile,sgl_connect=None):
    def mask(
        self, outputs, gfile, hmin=None, sgl_connect=None, prt_grd=None, ref_coef=None
    ):
        # handle basic mask
        if hmin is None or hmin > 0:  # Case hmin >0
            llcrnrlon = outputs.lon.ravel().min()
            urcrnrlon = outputs.lon.ravel().max()
            llcrnrlat = outputs.lat.ravel().min()
            urcrnrlat = outputs.lat.ravel().max()

            geoshp = gp.read_file(
                gfile, bbox=(llcrnrlon, llcrnrlat, urcrnrlon, urcrnrlat)
            )
            if urcrnrlon > 180:  # 0-360 format
                # select -180-urcrnrlon part that was not previously included
                geoshp_bis = gp.read_file(
                    gfile, bbox=(-180, llcrnrlat, urcrnrlon - 360, urcrnrlat)
                )
                # put it in 0-360 format
                geoshp_bis = gp.GeoDataFrame(geometry=geoshp_bis.translate(xoff=360))
                # Merge both side
                geoshp = gp.GeoDataFrame(
                    pd.concat([geoshp, geoshp_bis], ignore_index=True)
                )

            ny, nx = outputs.lon.shape
            outputs.maskr = np.zeros([ny, nx])
            n2max = 50000  # max point by chunk

            if geoshp.shape[0] > 3000:
                nchunk = int(np.max([np.sqrt((ny) * (nx) / n2max), 1]))
            else:
                nchunk = 1

            if nchunk > 1:
                print(f"Chunk format (y,x):({nchunk},{nchunk})")

            for i, j in product(list(range(nchunk)), list(range(nchunk))):
                if nchunk > 1:
                    print(f"Doing chunk ({i + 1},{j + 1})")
                dx1 = 2
                dx2 = 2
                dy1 = 2
                dy2 = 2  # chunk overlap
                if i == 0:
                    dx1 = 0
                if i == nchunk - 1:
                    dx2 = 0
                if j == 0:
                    dy1 = 0
                if j == nchunk - 1:
                    dy2 = 0

                nx1i = int(i * (nx) / nchunk - 2 * dx1)
                nx2i = int((i + 1) * (nx) / nchunk + 2 * dx2)
                ny1i = int(j * (ny) / nchunk - 2 * dy1)
                ny2i = int((j + 1) * (ny) / nchunk + 2 * dy2)

                llcrnrlon = np.nanmin(outputs.lon[ny1i:ny2i, nx1i:nx2i])
                urcrnrlon = np.nanmax(outputs.lon[ny1i:ny2i, nx1i:nx2i])
                llcrnrlat = np.nanmin(outputs.lat[ny1i:ny2i, nx1i:nx2i])
                urcrnrlat = np.nanmax(outputs.lat[ny1i:ny2i, nx1i:nx2i])

                gs = geoshp.clip((llcrnrlon, llcrnrlat, urcrnrlon, urcrnrlat))
                try:  # Error if no polygon in the chunck
                    rmask = regionmask.mask_geopandas(
                        gs.geometry,
                        outputs.lon[ny1i:ny2i, nx1i:nx2i],
                        outputs.lat[ny1i:ny2i, nx1i:nx2i],
                    )
                    outputs.maskr[ny1i + dy1 : ny2i - dy2, nx1i + dx1 : nx2i - dx2][
                        np.isnan(
                            rmask[dy1 : ny2i - ny1i - dy2, dx1 : nx2i - nx1i - dx2]
                        )
                    ] = 1
                except (
                    IndexError,
                    KeyError,
                ):  # Put 1 everywhere in the chunck when no polygon
                    outputs.maskr[ny1i + dy1 : ny2i - dy2, nx1i + dx1 : nx2i - dx2] = 1
                    continue

        else:  # case hmin<=0
            outputs.maskr = np.ones(outputs.hraw.shape)
            if hmin < np.nanmin(outputs.hraw.ravel()):
                hmin = np.ceil(np.nanmin(outputs.hraw.ravel()))
            outputs.maskr[outputs.hraw <= hmin] = 0

        #        ##
        if (
            prt_grd is not None
        ):  # Means we are in a zoom and we use prt grid mask at boundaries
            print("Matching Parent and Child mask close to boundary")
            spline = itp.NearestNDInterpolator(
                (prt_grd.lon.ravel(), prt_grd.lat.ravel()),
                prt_grd.maskr.ravel(),
            )
            maskr_coarse = spline((outputs.lon, outputs.lat))  # prt mask on chd grid

            outputs.maskr[0:2, :] = maskr_coarse[0:2, :]
            outputs.maskr[-2:, :] = maskr_coarse[-2:, :]
            outputs.maskr[:, 0:2] = maskr_coarse[:, 0:2]
            outputs.maskr[:, -2:] = maskr_coarse[:, -2:]
            if ref_coef is not None:  # check whether there is a coef
                [M, L] = outputs.maskr.shape
                [imat, jmat] = np.meshgrid(np.arange(L), np.arange(M))
                dist = 0 * outputs.maskr + np.inf
                for j in range(M):
                    if outputs.maskr[j, 0] == 1:
                        dist = np.minimum(dist, np.sqrt((imat) ** 2 + (jmat - j) ** 2))
                    if outputs.maskr[j, -1] == 1:
                        dist = np.minimum(
                            dist, np.sqrt((imat - L + 1) ** 2 + (jmat - j) ** 2)
                        )
                for i in range(L):
                    if outputs.maskr[0, i] == 1:
                        dist = np.minimum(dist, np.sqrt((imat - i) ** 2 + (jmat) ** 2))
                    if outputs.maskr[-1, i] == 1:
                        dist = np.minimum(
                            dist, np.sqrt((imat - i) ** 2 + (jmat - M + 1) ** 2)
                        )

                #                # Put the parent mask close to the boundaries
                nmsk = 1 + 2 * ref_coef
                outputs.maskr[dist <= nmsk] = maskr_coarse[dist <= nmsk]
                # test = np.copy(outputs.maskr) # test nerver used
                outputs.maskr = self.process_mask(outputs.maskr)

        if sgl_connect is not None:
            if sgl_connect[0]:
                if outputs.maskr[sgl_connect[2], sgl_connect[1]] < 0.5:
                    print(
                        "ERROR: selected point i =",
                        sgl_connect[1],
                        "j =",
                        sgl_connect[2],
                        "is on land. Try another point.",
                    )
                    exit()
                outputs.maskr = toolsf.single_connect(
                    sgl_connect[1], sgl_connect[2], outputs.maskr.T
                ).T
        return outputs


# end class GetMask


def indx_bound(x, x0):
    """
    Conversion of fortran tools indx_bound
    """
    n = x.shape[0]
    if x0 < x[0]:
        i = -1  # if x0 is outside the full range
    elif x0 > x[-1]:  # of x(1) ... x(n), then return
        i = n  # i=0 or i=n.
    else:
        i = int((x[-1] - x0 + (n - 1) * (x0 - x[0])) / (x[-1] - x[0]))
        if x[i + 1] < x0:
            while x[i + 1] < x0:  # This algorithm computes "i" as
                i = i + 1  # linear interpolation between x(1)
                # and x(n) which should yield the
        elif x[i] > x0:  # correct value for "i" right a way
            while x[i] > x0:  # because array elements x(i) are
                i = i - 1  # equidistantly spaced.  The while
                # loops are here merely to address
                # possible roundoff errors.

        if x[i + 1] - x0 < 0 or x0 - x[i] < 0:
            print(
                "### ERROR: indx_bound :: ",
                x[i],
                x0,
                x[i + 1],
                x0 - x[i],
                x[i + 1] - x0,
            )
            exit()
    indx_bound = i
    return indx_bound


def topo_periodicity(topo_file, geolim):
    """
    topo_periodicity checks whether domain is inside the topo file.
    If so, check if there is a need for create a periodicity between
    the last and first longitude points ( for global data).
    It is returning lon/lat/topo adapted to the desired domain
    geolim = [lonmin,lonmax,latmin,latmax]
    """

    topo_type = topo_reader.lookvar(topo_file)

    try:
        print("Reading topography file:", topo_file)
        nc = xr.open_dataset(topo_file)
    except FileNotFoundError:
        sys.exit(
            "".join(("ERROR: \n", "Topo file -> ", topo_file, " does not exist... "))
        )

    topo_lon = eval("".join(("nc." + topo_type["lon"] + ".values")))
    topo_lat = eval("".join(("nc." + topo_type["lat"] + ".values")))
    if topo_lon.ndim == 2:  # gebco is a bit different
        topo_lon = np.linspace(topo_lon[0, 0], topo_lon[0, -1], num=topo_lon.shape[1])
        topo_lat = np.linspace(topo_lat[0, 0], topo_lat[-1, 0], num=topo_lat.shape[0])
        gebco = True
    else:
        gebco = False

    if topo_type["zaxis"] == "down":
        topo_fact = -1
    else:
        topo_fact = 1

    for i in range(1, topo_lon.shape[0]):  # Fix etopo5 discontinuity
        if topo_lon[i] < topo_lon[i - 1]:  # between 180/-180 in the
            topo_lon[i] = topo_lon[i] + 360  # middle

    ####
    jmin = indx_bound(topo_lat, geolim[2])
    jmax = indx_bound(topo_lat, geolim[-1])
    if (
        -1 < jmin
        and jmin < topo_lat.shape[0]
        and -1 < jmax
        and jmax < topo_lat.shape[0]
    ):
        if jmin > 0:
            jmin = jmin - 1
        jmax = jmax + 2
    else:
        print(
            "North-south extents of the dataset ",
            topo_lat[0],
            topo_lat[-1],
            " are not sufficient to cover the entire model grid.",
        )
        exit()

    imin = indx_bound(topo_lon, geolim[0])
    imax = indx_bound(topo_lon, geolim[1])

    # Do not include border to check periodicity
    if (
        -1 < imin
        and imin < topo_lon.shape[0]
        and -1 < imax
        and imax < topo_lon.shape[0]
    ):
        if imin > 0:
            imin = imin - 1
        imax = imax + 1
        shft_west = 0
        shft_east = 0
        print(
            "Single region dataset imin/imax=",
            imin,
            imax,
        )
    else:
        ######
        ptest = topo_lon[-1] - topo_lon[0] - 360
        dx = (topo_lon[-1] - topo_lon[0]) / (topo_lon.shape[0] - 1)
        epsil = 0.01 * abs(dx)
        if abs(ptest) < epsil:
            period = topo_lon.shape[0] - 1
        elif abs(ptest + dx) < epsil:
            period = topo_lon.shape[0]
        else:
            period = 0

        if period > 0:
            print(
                "Identified periodicity domain in data of ",
                period,
                " points out of",
                topo_lon.shape[0],
            )
        else:
            print(
                "ERROR: The data does not cover the entire grid. Change your grid definition"
            )
            exit()
        ##
        shft_west = 0
        if imin == -1:
            shft_west = -1
            imin = indx_bound(topo_lon, geolim[0] + 360)
            if imin == topo_lon.shape[0]:
                imin = topo_lon.shape[0] - 1
        elif imin == topo_lon.shape[0]:
            shft_west = +1
            imin = indx_bound(topo_lon, geolim[0] - 360)
            if imin == -1:
                imin = topo_lon.shape[0] - 1
        ##
        shft_east = 0
        if imax == -1:
            shft_east = -1
            imax = indx_bound(topo_lon, geolim[1] + 360)
            if imax == topo_lon.shape[0]:
                imax = 0
        elif imax == topo_lon.shape[0]:
            shft_east = +1
            imax = indx_bound(topo_lon, geolim[1] - 360)
            if imax == -1:
                imax = 0

        # Problem if index not in [0,lon.shape[0]-1]
        if (
            -1 < imin
            and imin < topo_lon.shape[0]
            and -1 < imax
            and imax < topo_lon.shape[0]
        ):
            if imin > 0:
                imin = imin - 1
            imax = imax + 1
        else:
            print(
                "ERROR: Data longitude covers 360 degrees, but still cannot find  starting and ending indices."
            )
            exit()

    print(
        "Bounding indices of the relevant part to be extracted from the entire dataset:\n",
        "imin,imax =",
        imin,
        imax,
        "out of",
        topo_lon.shape[0],
        "jmin,jmax =",
        jmin,
        jmax,
        "out of",
        topo_lat.shape[0],
    )
    ny_lat = jmax - jmin + 1
    start2 = jmin
    end2 = start2 + ny_lat
    count2 = ny_lat
    lat_tmp = np.zeros([ny_lat])
    for j in range(0, ny_lat):
        lat_tmp[j] = topo_lat[j + jmin]

    #####

    if imin < imax:
        nx_lon = imax - imin + 1
        start1 = imin
        end1 = start1 + nx_lon
        count1 = nx_lon
        if gebco:
            topo = topo_fact * eval("".join(("nc." + topo_type["topo"] + ".values")))
            topo = np.reshape(topo, (topo_lat.size, topo_lon.size))
            topo = topo[start2:end2, start1:end1]
        else:
            topo = topo_fact * eval(
                "".join(
                    (
                        "nc."
                        + topo_type["topo"]
                        + "[start2:end2, start1:end1]"
                        + ".values"
                    )
                )
            )
        nc.close()

        ishft = imin
        lon_tmp = np.zeros([nx_lon])
        if shft_west > 0 and shft_east > 0:
            for i in range(0, nx_lon):
                lon_tmp[i] = topo_lon[i + ishft] + 360
        elif shft_west < 0 and shft_east < 0:
            for i in range(0, nx_lon):
                lon_tmp[i] = topo_lon[i + ishft] - 360
        elif shft_west == 0 and shft_east == 0:
            for i in range(0, nx_lon):
                lon_tmp[i] = topo_lon[i + ishft]
        else:
            print("Error in shifting algoritm")
            exit()

    elif imin > imax:
        print(
            "Reading topography in two separate parts adjacent through 360-degree periodicity,"
        )
        print("first..., ")
        nx_lon = imax + period - imin + 1
        htopo = np.zeros([count2, nx_lon])
        xtmp = np.zeros([nx_lon])
        start1 = 0
        end1 = start1 + imax + 1
        count1 = imax + 1

        if gebco:
            topo = topo_fact * eval("".join(("nc." + topo_type["topo"] + ".values")))
            topo = np.reshape(topo, (topo_lat.size, topo_lon.size))
            topo = topo[start2:end2, start1:end1]
        else:
            topo = topo_fact * eval(
                "".join(
                    (
                        "nc."
                        + topo_type["topo"]
                        + "[start2:end2, start1:end1]"
                        + ".values"
                    )
                )
            )
        for j in range(0, count2):
            for i in range(0, count1):
                htopo[j, nx_lon - imax + i - 1] = topo[j, i]
        del topo

        ishft = nx_lon - count1
        if shft_east > 0:
            for i in range(0, count1):
                xtmp[i + ishft] = topo_lon[i] + 360
        elif shft_east < 0:
            for i in range(0, count1):
                xtmp[i + ishft] = topo_lon[i] - 360
        else:
            for i in range(0, count1):
                xtmp[i + ishft] = topo_lon[i]

        print("second...")
        start1 = imin
        count1 = period - imin
        end1 = start1 + count1
        if gebco:
            topo = topo_fact * eval("".join(("nc." + topo_type["topo"] + ".values")))
            topo = np.reshape(topo, (topo_lat.size, topo_lon.size))
            topo = topo[start2:end2, start1:end1]
        else:
            topo = topo_fact * eval(
                "".join(
                    (
                        "nc."
                        + topo_type["topo"]
                        + "[start2:end2, start1:end1]"
                        + ".values"
                    )
                )
            )
        nc.close()

        for j in range(0, count2):
            for i in range(0, count1):
                htopo[j, i] = topo[j, i]
        del topo

        ishft = imin
        if shft_west > 0:
            for i in range(0, count1):
                xtmp[i] = topo_lon[i + ishft] + 360
        elif shft_west < 0:
            for i in range(0, count1):
                xtmp[i] = topo_lon[i + ishft] - 360
        else:
            for i in range(0, count1):
                xtmp[i] = topo_lon[i + ishft]
        lon_tmp = np.zeros([xtmp.shape[0]])
        for i in range(0, nx_lon):
            lon_tmp[i] = xtmp[i]

        topo = np.copy(htopo)

    del topo_lon, topo_lat

    topo[np.isnan(topo)] = np.nanmax(topo.ravel())

    topo_lon = np.copy(lon_tmp)
    topo_lat = np.copy(lat_tmp)

    return topo_lon, topo_lat, topo
    # end topo priodicity
