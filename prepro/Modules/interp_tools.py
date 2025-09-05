import numpy as np
import scipy.interpolate as itp
import pyinterp.backends.xarray as pyxr
from Modules.progressbar import progressbar
import matplotlib.tri as tri
import pyinterp


def prepare_horiz_interp(data2d):
    """
    Precompute valid mask and extrapolator for a 2D field (surface only).

    Parameters
    ----------
    data2d : xarray.DataArray
        2D field with dimensions (lat, lon) or (y, x), containing NaNs for missing data.

    Returns
    -------
    prep_extrapolator : tuple
        (NGood, igood, ibad, extrapolator)
    """
    data = data2d.values

    valid_mask_arr = np.isfinite(data)
    igood = np.where(valid_mask_arr)
    ibad = np.where(~valid_mask_arr)
    NGood = np.count_nonzero(valid_mask_arr)

    if NGood >= 10:
        # read lon/lat and meshgrid them
        lon = data2d["lon"].values
        lat = data2d["lat"].values
        if lon.ndim == 1 and lat.ndim == 1:
            lon2d, lat2d = np.meshgrid(lon, lat)
        else:
            lon2d = lon
            lat2d = lat
        # build extrapolator
        extrapolator = itp.NearestNDInterpolator(
            (lon2d[igood].ravel(), lat2d[igood].ravel()), data[igood]
        )
    else:
        extrapolator = None

    return (NGood, igood, ibad, extrapolator)


def interp_horiz(data2d, crocogrd, prep_extrapolator=None):
    """
    Horizontal interpolation of a 2D field on the CROCO horizontal grid.
    Uses nearest neighbor to fill missing values, then bicubic interpolation.
        - counts the number of good/missing data:
        - if no good data: put nan for this layer
        - if less than 10 good data: put the average value everywhere before interpolating
        - if 10 or more good data: computes ND nearest interpolator
        - finally performs the interpolation with bicubic pyinterp function

    Parameters
    ----------
    data2d : xarray.DataArray
        Input 2D data with lat/lon dimensions.
    crocogrd : CrocoGrid
        CROCO grid with lon/lat attributes.
    prep_extrapolator : None or tuple
        Precomputed (NGood, igood, ibad, extrapolator).

    Returns
    -------
    tmpvar : ndarray
        Interpolated field on the CROCO grid.
    prep_extrapolator : tuple
        Reusable (NGood, igood, ibad, extrapolator)
    """

    if prep_extrapolator is None:
        NGood, igood, ibad, nearest = prepare_horiz_interp(data2d)
    else:
        NGood, igood, ibad, nearest = prep_extrapolator

    if NGood == 0:
        # No good data: return nan array with target shape
        print("\n  Warning: no good data in this layer")
        tmpvar = np.full_like(crocogrd.lon, np.nan)
    elif NGood < 10:
        # Fill with mean value
        print("\n  Warning: less than 10 good values in this layer")
        data = data2d.values
        tmpvar = np.full_like(crocogrd.lon, np.nanmean(data))
    else:
        # extrapolate values with nearest interpolator where nan
        lon = data2d["lon"].values
        lat = data2d["lat"].values
        lon2d, lat2d = np.meshgrid(lon, lat) if lon.ndim == 1 else (lon, lat)
        data = data2d.values
        # data = np.array(data2d)
        data_filled = data.copy()
        data_filled[ibad] = nearest(lon2d[ibad], lat2d[ibad])
        # create data array for pyxr.Grid2D
        data_array = data2d.copy()
        data_array.values = data_filled
        # Perform pyinterp bicubic interpolation on CROCO grid
        val_interpolator = pyxr.Grid2D(data_array)
        tmpvar = val_interpolator.bicubic(
            coords=dict(lon=crocogrd.lon.ravel(), lat=crocogrd.lat.ravel()),
            num_threads=1,
        ).reshape(crocogrd.lon.shape)

    return tmpvar, (NGood, igood, ibad, nearest)


def interp_horiz_var3D(data3d, crocogrd, Nzgoodmin=4, prep_extrapolator=None):
    """
    Horizontal interpolation of each Z-level of a 3D field on the CROCO grid.
        - horizontal interpolation on each z level
        - concatenate all z levels
        - add 2 levels (above and under) to avoid vertical extrapolation.

    Parameters
    ----------
    data3d : xarray.DataArray
        3D input data with dimensions (depth, lat, lon).
    crocogrd : CrocoGrid
        CROCO grid with lon/lat attributes.
    Nzgoodmin : int
        Minimum number of good values to consider a level valid.
    prep_extrapolator : None or list of tuples
        Precomputed list of (NGood, igood, ibad, extrapolator) per level.

    Returns
    -------
    vertvar : ndarray
        Interpolated 3D array (Nz, Ny, Nx).
    Z : ndarray
        Depth levels (flipped and padded).
    prep_extrapolator : list of tuples
        Reusable list of (NGood, igood, ibad, extrapolator) per level.
    """

    vertvar = []
    Nz = data3d.sizes["depth"]

    if prep_extrapolator is None:
        prep_extrapolators = []
    else:
        prep_extrapolators = prep_extrapolator

    # Horizontal interpolation over zlevels
    for k in progressbar(range(Nz)):
        if prep_extrapolator is None:
            prep_extrap_z = None
        else:
            prep_extrap_z = prep_extrapolator[k]
        field_k = data3d.isel(depth=k)
        interp_k, prep_extrap = interp_horiz(
            field_k, crocogrd, prep_extrapolator=prep_extrap_z
        )
        if prep_extrap[0] > Nzgoodmin:
            vertvar.append(interp_k)
            if prep_extrapolator is None:
                prep_extrapolators.append(prep_extrap)
        else:
            if prep_extrapolator is None:
                prep_extrapolators.append(None)

    vertvar = np.array(vertvar)

    # keep valid depth and put depth negative
    if data3d.depth[0] < 0:
        Z = data3d.depth[0 : len(vertvar)].values
    else:
        Z = data3d.depth[0 : len(vertvar)].values * (-1)
    # flip the matrices upside down (Z[Nz] = surface)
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

    return vertvar, Z, prep_extrapolators


## NEW ## FOR MERGING BATHYS


def interp_triangulation(src_lon, src_lat, src_values, tgt_lon, tgt_lat):
    """
    Cubic triangulation interpolation using matplotlib.tri.

    This method builds a Delaunay triangulation from scattered input points
    (src_lon, src_lat) and interpolates values onto the target grid.

    Parameters
    ----------
    src_lon : ndarray
        1D array of source longitudes.
    src_lat : ndarray
        1D array of source latitudes.
    src_values : ndarray
        Values defined at the source points.
    tgt_lon : ndarray
        2D array of target longitudes (grid).
    tgt_lat : ndarray
        2D array of target latitudes (grid).

    Returns
    -------
    ndarray
        Interpolated values on the target grid.
    """
    triangulation = tri.Triangulation(src_lon, src_lat)
    interpolator = tri.CubicTriInterpolator(triangulation, src_values)
    return interpolator(tgt_lon, tgt_lat)


def interp_regular_grid(xr_data_array, target_coords, method="linear"):
    """
    Interpolates an xarray DataArray onto target coordinates using pyinterp.

    Assumes target_coords keys are always "longitude" and "latitude".
    Coordinates can be 1D or 2D arrays (will be flattened internally).

    Parameters
    ----------
    xr_data_array : xarray.DataArray
        Input data on a regular grid (axes: x = longitude, y = latitude).
    target_coords : dict
        {"longitude": array_like, "latitude": array_like}
    method : str, optional
        Interpolation method ("linear", "nearest"), default "linear".

    Returns
    -------
    np.ndarray
        Interpolated values (flattened).
    """

    interpolator = pyxr.RegularGridInterpolator(xr_data_array, geodetic=False)

    # Flatten coordinates for PyInterp
    coords_flat = {
        "x": target_coords["longitude"].ravel(),
        "y": target_coords["latitude"].ravel(),
    }

    values_flat = interpolator(coords_flat, method=method)
    return values_flat


def interp_loess(
    grid_lon,
    grid_lat,
    grid_values,
    nx=3,
    ny=3,
    chunk_size=1000,
    overlap=25,
    size_threshold=3_000_000,
):
    """
    LOESS smoothing interpolation on a 2D grid using pyinterp.fill.loess, with optional chunking
    for very large grids to avoid memory overload.

    Parameters
    ----------
    grid_lon : ndarray
        2D or 1D array of grid longitudes.
    grid_lat : ndarray
        2D or 1D array of grid latitudes.
    grid_values : ndarray
        2D array of values on the grid (NaN allowed).
    nx : int, optional
        Number of neighbors in longitude direction, default is 3.
    ny : int, optional
        Number of neighbors in latitude direction, default is 3.
    chunk_size : int, optional
        Size of chunks to process at a time for large grids, default 1000.
    overlap : int, optional
        Number of overlapping points between chunks, default 25.
    size_threshold : int, optional
        Grid size threshold beyond which chunking is used, default 3,000,000 points.

    Returns
    -------
    ndarray
        Smoothed 2D array with LOESS applied.
    """
    import gc

    lon_axis = pyinterp.Axis(np.ravel(grid_lon).astype(np.float64))
    lat_axis = pyinterp.Axis(np.ravel(grid_lat).astype(np.float64))

    z_smoothed = grid_values.copy()

    if grid_lon.size > size_threshold:
        print("⚙️ Grid is large; applying chunked LOESS with overlap...")
        for i in range(0, z_smoothed.shape[0], chunk_size - overlap):
            for j in range(0, z_smoothed.shape[1], chunk_size - overlap):
                i_end = min(i + chunk_size, z_smoothed.shape[0])
                j_end = min(j + chunk_size, z_smoothed.shape[1])

                lat_chunk_axis = pyinterp.Axis(lat_axis[i:i_end].astype(np.float64))
                lon_chunk_axis = pyinterp.Axis(lon_axis[j:j_end].astype(np.float64))
                data_chunk = pyinterp.Grid2D(
                    lat_chunk_axis, lon_chunk_axis, z_smoothed[i:i_end, j:j_end]
                )

                z_chunk = pyinterp.fill.loess(data_chunk, nx=nx, ny=ny)

                # Determine non-overlapping indices
                i_start_overlap = overlap if i > 0 else 0
                j_start_overlap = overlap if j > 0 else 0

                # Merge chunk into the global array
                z_smoothed[i + i_start_overlap : i_end, j + j_start_overlap : j_end] = (
                    z_chunk[i_start_overlap:, j_start_overlap:]
                )

                # Average overlapping regions
                if i > 0:
                    z_smoothed[i : i + overlap, j + j_end - j_start_overlap : j_end] = (
                        z_smoothed[i : i + overlap, j + j_end - j_start_overlap : j_end]
                        + z_chunk[:overlap, j_start_overlap:]
                    ) / 2
                if j > 0:
                    z_smoothed[i:i_end, j : j + overlap] = (
                        z_smoothed[i:i_end, j : j + overlap]
                        + z_chunk[i_start_overlap:, :overlap]
                    ) / 2

                del data_chunk, z_chunk
                gc.collect()

    else:
        print("⚙️ Grid is small; applying LOESS directly...")
        data = pyinterp.Grid2D(lat_axis, lon_axis, z_smoothed)
        z_smoothed = pyinterp.fill.loess(data, nx=nx, ny=ny)
        del data

    return z_smoothed


def interp_kriging(
    src_lon,
    src_lat,
    src_values,
    tgt_lon,
    tgt_lat,
    n_neighbors=12,
    covariance="exponential",
):
    """
    Universal kriging interpolation using pyinterp.RTree.

    Kriging is a geostatistical interpolation method that accounts for the
    spatial correlation of the data. This implementation uses an R-tree to
    efficiently search neighbors and solve the kriging system.

    Parameters
    ----------
    src_lon : ndarray
        1D array of source longitudes.
    src_lat : ndarray
        1D array of source latitudes.
    src_values : ndarray
        Values defined at the source points.
    tgt_lon : ndarray
        2D array of target longitudes.
    tgt_lat : ndarray
        2D array of target latitudes.
    n_neighbors : int, optional
        Number of neighbors considered in the kriging estimate, default is 12.
    covariance : str, optional
        Covariance model ("exponential", "matern_12", etc.), default is "exponential".

    Returns
    -------
    ndarray
        Interpolated 2D array matching the shape of (tgt_lon, tgt_lat).
    """
    mesh = pyinterp.RTree()
    mesh.packing(np.vstack((src_lon, src_lat)).T, src_values)

    kriging, _ = mesh.universal_kriging(
        np.vstack((tgt_lon.ravel(), tgt_lat.ravel())).T,
        within=True,
        k=n_neighbors,
        covariance=covariance,
        num_threads=0,
    )
    return kriging.reshape(tgt_lon.shape)
