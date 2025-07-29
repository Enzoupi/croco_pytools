import numpy as np
import scipy.interpolate as itp
import pyinterp.backends.xarray as pyxr
from Modules.progressbar import progressbar


def interp_horiz(data2d, crocogrd, t=0):
    """
    Lon/Lat horizontal interpolation on croco grid 'r':
        - counts the number of good/missing data:
            - if no good data: put nan for this layer
            - if less than 10 good data: put the average value everywhere before interpolating
            - if 10 or more good data: compute ND nearest interpolator
        - finally perform the interpolation with bivariate pyinterp function

    inputs :
        - myvar : a 2D data array with lon, lat coords
        - crocogrd : a CrocoGrid object
    """

    lon = data2d["lon"].values
    lat = data2d["lat"].values
    if lon.ndim == 1 and lat.ndim == 1:
        lon2d, lat2d = np.meshgrid(lon, lat)
    else:
        lon2d = lon
        lat2d = lat

    # transform into numpy array
    data = data2d.values
    # Define valid mask
    # NEW
    # mask = ~np.isnan(data)
    # NzGood = np.count_nonzero(mask)
    # OLD
    valid_mask = ~np.isnan(data)
    igood = np.where(valid_mask)
    ibad = np.where(~valid_mask)
    NzGood = np.size(igood[0])

    if NzGood == 0:
        # No good data: return nan array with target shape
        print("\nWarning: no good data")
        tmpvar = np.full_like(crocogrd.lon, np.nan)
    elif NzGood < 10:
        # Fill with mean value
        print("\nWarning: less than 10 good values")
        tmpvar = np.full_like(crocogrd.lon, np.nanmean(data))
        # mean_val = np.nanmean(data[igood])
        # tmpvar = np.full_like(data, mean_val)
    else:
        # Interpolation
        # NEW
        # y_idx, x_idx = np.where(mask)
        # nearest = itp.NearestNDInterpolator(
        #   (lon2d[y_idx, x_idx], lat2d[y_idx, x_idx]), data[y_idx, x_idx]
        # )
        # OLD
        nearest = itp.NearestNDInterpolator(
            (lon2d[igood].ravel(), lat2d[igood].ravel()), data[igood[0], igood[1]]
        )
        ##

        data_filled = data.copy()

        # NEW
        # bad_y, bad_x = np.where(~mask)
        # data_filled[bad_y, bad_x] = nearest(lon2d[bad_y, bad_x], lat2d[bad_y, bad_x])
        # OLD
        ##data_filled[ibad] = nearest(lon2d[ibad], lat2d[ibad])
        data_filled[ibad] = nearest(lon2d[ibad[0], ibad[1]], lat2d[ibad[0], ibad[1]])

        # create data array for pyxr.Grid2D
        data_array = data2d.copy()
        data_array.values = data_filled

        # Perform pyinterp bicubic interpolation
        val_interpolator = pyxr.Grid2D(data_array)

        #        val_interpolator = pyxr.Grid2D(myvar.data)
        tmpvar = val_interpolator.bicubic(
            coords=dict(lon=crocogrd.lon.flatten(), lat=crocogrd.lat.flatten()),
            num_threads=1,
        ).reshape(crocogrd.lon.shape)

    return tmpvar, NzGood


def interp_horiz_var3D(data3d, crocogrd, Nzgoodmin=4):
    """
    Interpolation on the croco grid or 3D variables:
        - horizontal interpolation on each z level
        - concatenate all z levels
        - add 2 levels (above and under) to avoid vertical extrap.

    inputs :
        - myvar : a 3D data array with lon, lat, depth coords
        - crocogrd : a CrocoGrid object
    """

    vertvar = []
    Nz = np.shape(data3d.depth)[0]
    # Horizontal interpolation over zlevels
    for k in progressbar(range(Nz)):  # range(Nz)
        tmpvar, Nzgood = interp_horiz(data3d.isel(depth=k), crocogrd)
        if Nzgood > Nzgoodmin:
            vertvar.append(tmpvar)
    vertvar = np.array(vertvar)

    # keep valid depth and put depth negative
    if data3d.depth[0] < 0:
        Z = data3d.depth[0 : len(vertvar)].values
    else:
        Z = data3d.depth[0 : len(vertvar)].values * (-1)
    # flip the matrices upside down (Z[Nz]=surface)
    Z = np.flipud(np.concatenate(([100.0], Z, [-10000.0])))

    # Add a layer below the bottom and above the surface to avoid vertical extrapolations
    vertvar = np.concatenate(
        (
            vertvar[0:1, :, :],
            vertvar,
            vertvar[-1:, :, :],
        ),
        axis=0,
    )
    vertvar = np.flip(vertvar, axis=0)

    return vertvar, Z
