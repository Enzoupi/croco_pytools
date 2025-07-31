#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
CGrid utilities
"""
from typing import Tuple
import xarray as xr
import cf_xarray  # noqa

from .__init__ import PyCrocoError
from .core import grid as core_grid


def _grid2ds_(
    grid, with_bounds, with_edges, lon_name, lat_name, loc, xname=None, yname=None, mask_name="mask"
) -> xr.Dataset:

    # Grid location
    loc = ("_" + loc) if loc else ""
    if grid["type"] != "rectangular":
        xname += loc
        yname += loc
    lon_name += loc
    lat_name += loc

    # Rectangular or curvilinear
    if grid["type"] != "curvilinear":
        lon = grid["lon"][0]
        lon_dims = (lon_name,)
        lat = grid["lat"][:, 0]
        lat_dims = (lat_name,)
        # dims = (lat_name, lon_name)
        if with_bounds:
            lon_bounds = grid["lon_bounds"][0, :, :2]
            lat_bounds = grid["lat_bounds"][:, 0, 1:3]
    else:
        assert xname is not None and yname is not None
        lon = grid["lon"]
        lat = grid["lat"]
        lon_dims = lat_dims = (yname, xname)
        if with_bounds:
            lon_bounds = grid["lon_bounds"]
            lat_bounds = grid["lat_bounds"]

    # Centers
    ds = xr.Dataset(
        coords={
            lon_name: (lon_dims, lon, {"units": "degrees_east"}),
            lat_name: (lat_dims, lat, {"units": "degrees_north"}),
        }
    )

    # Bounds
    if with_bounds:
        ds[lon_name + "_bounds"] = xr.DataArray(lon_bounds, dims=lon_dims + ("bounds",))
        ds[lon_name].attrs["bounds"] = lon_name + "_bounds"
        ds[lat_name + "_bounds"] = xr.DataArray(lat_bounds, dims=lat_dims + ("bounds",))
        ds[lat_name].attrs["bounds"] = lat_name + "_bounds"

    # Edges
    if with_edges:
        edims = (yname + "p1", xname + "p1")
        ds[lon_name + "_edges"] = xr.DataArray(grid["lon_edges"], dims=edims)
        ds[lat_name + "_edges"] = xr.DataArray(grid["lat_edges"], dims=edims)

    # Mask
    if "mask" in grid and grid["mask"] is not None:
        ds[mask_name] = xr.DataArray(
            grid["mask"],
            dims=(yname, xname),
            attrs={"long_name": "Permanent grid mask with True = valid"},
        )

    return ds


def create_regular_grid(
    nx: int,
    ny: int,
    lon_range: Tuple[float, float],
    lat_range: Tuple[float, float],
    with_bounds=True,
    with_edges=False,
    lon_name="lon",
    lat_name="lat",
    loc="rho",
    mask=None,
    mask_name="mask",
) -> xr.Dataset:
    """Create a regular latitude-longitude grid"""
    # Dict
    grid = core_grid.create_regular_grid(nx, ny, lat_range=lat_range, lon_range=lon_range, mask=mask)

    # Dataset
    return _grid2ds_(grid, with_bounds, with_edges, lon_name, lat_name, loc, mask_name=mask_name)


def create_rotated_grid(
    nx: int,
    ny: int,
    pole_lon: float,
    pole_lat: float,
    rotation: float,
    lon_span: float,
    lat_span: float,
    with_bounds=True,
    with_edges=False,
    xname="xi",
    yname="eta",
    lon_name="lon",
    lat_name="lat",
    loc="rho",
    mask=None,
    mask_name="mask",
) -> xr.Dataset:
    """Create a curvilinear grid by rotating a regular grid"""
    # Dict
    grid = core_grid.create_rotated_grid(
        nx,
        ny,
        pole_lon=pole_lon,
        pole_lat=pole_lat,
        rotation=rotation,
        lat_span=lat_span,
        lon_span=lon_span,
        mask=mask,
    )

    # Dataset
    return _grid2ds_(
        grid, with_bounds, with_edges, lon_name, lat_name, loc, xname, yname, mask_name=mask_name
    )


def ds2grid(obj, mask=None):
    """Get the horizontal coordinates as dict of numpy arrays"""

    # Centers
    if len(obj.cf.coordinates["longitude"]) != 1:
        raise PyCrocoError("One and a single one array of longitude is required")
    if len(obj.cf.coordinates["latitude"]) != 1:
        raise PyCrocoError("One and a single one array of latitude is required")
    lon = obj.cf["longitude"]
    lat = obj.cf["latitude"]
    grid_type = "rectangular" if lon.ndim == 1 else "curvilinear"
    latb, lonb = xr.broadcast(lat, lon)
    grid = {
        "lon": lonb.values,
        "lat": latb.values,
        "shape": lonb.shape,
        "lon_name": lon.name,
        "lat_name": lat.name,
        "dims": lonb.dims,
        "sizes": lonb.sizes,
        "coords": {lon.name: lon, lat.name: lat},
        "type": grid_type,
    }

    # Bounds and edges
    if "lon" in obj.cf.bounds:
        lon_bounds = obj[obj.cf.bounds["lon"]]
        lat_bounds = obj[obj.cf.bounds["lat"]]
        if grid_type == "rectangular":
            grid["lon_bounds"], grid["lat_bounds"] = core_grid.bounds1d_to_2d(
                lon_bounds.values, lat_bounds.values
            )
        else:
            grid["lon_bounds"] = lon_bounds.values
            grid["lat_bounds"] = lat_bounds.values
        grid["lon_edges"] = core_grid.bounds2edges(grid["lon_bounds"])
        grid["lat_edges"] = core_grid.bounds2edges(grid["lat_bounds"])
    else:
        grid["lon_edges"] = core_grid.centers2edges(grid["lon"])
        grid["lon_bounds"] = core_grid.edges2bounds(grid["lon_edges"])
        grid["lat_edges"] = core_grid.centers2edges(grid["lat"])
        grid["lat_bounds"] = core_grid.edges2bounds(grid["lat_edges"])

    # Mask
    if isinstance(mask, str):
        grid["mask"] = obj[mask].values
    elif mask is not None:
        grid["mask"] = mask.values

    return grid




