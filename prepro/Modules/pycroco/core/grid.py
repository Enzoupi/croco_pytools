#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Pure numeric grid utilities
"""
from typing import Tuple, Dict
import numpy as np


def _centers2edges1d_(zi):
    zo = np.empty(zi.size + 1)
    zo[0] = zi[0] + 0.5 * (zi[0] - zi[1])
    zo[-1] = zi[-1] + 0.5 * (zi[-1] - zi[-2])
    zo[1:-1] = 0.5 * (zi[:-1] + zi[1:])
    return zo


def centers2edges(zz):
    """Convert from centers to edges

    Parameters
    ----------
    zz: array(NX) or (NY,NX)

    Return
    ------
    array(NX+1) or (NY+1, NX+1)
    """
    # 1D
    if zz.ndim == 1:
        return _centers2edges1d_(zz)

    # 2D
    for axis in [0, 1]:
        zz = np.apply_along_axis(_centers2edges1d_, axis, zz)
    return zz


def edges2bounds(edges):
    """Convert edges (ny+1,nx+1) to bounds (ny,nx,4)"""
    nyp1, nxp1 = edges.shape
    bounds = np.zeros((nyp1 - 1, nxp1 - 1, 4), dtype=np.float64)
    for j in range(nyp1 - 1):
        for i in range(nxp1 - 1):
            bounds[j, i, :2] = edges[j, i : i + 2]
            bounds[j, i, 2:] = edges[j + 1, i + 1 : (i - 1) if i else None : -1]
    return bounds


def bounds2edges(bounds):
    """Convert bounds (ny,nx,4) to edges (ny+1,nx+1)"""
    ny, nx = bounds.shape[:2]
    edges = np.empty((ny + 1, nx + 1), "d")
    edges[:ny, :nx] = bounds[..., 0]
    edges[:-1, -1] = bounds[:, -1, 1]  # right
    edges[-1, :-1] = bounds[-1, :, 3]  # top
    edges[-1, -1] = bounds[-1, -1, 2]  # top right
    return edges


def bounds1d_to_2d(xbounds1d, ybounds1d):
    """Convert from 1d bounds (ny|nx, 2) to 2d bounds (ny, nx, 4)

    .. note:: 2D bounds are counter-clockwize

    Parameters
    ----------
    xbounds1d: array(nx, 2)
    ybounds1d: array(ny, 2)

    Return
    ------
    array2d(ny, nx, 4): xbounds2d
    array2d(ny, nx, 4): ybounds2d

    """
    if xbounds1d.ndim == 3:
        return xbounds1d, ybounds1d

    nx = xbounds1d.shape[0]
    ny = ybounds1d.shape[0]
    xb1d = xbounds1d.reshape(1, nx, 2)
    yb1d = ybounds1d.reshape(ny, 1, 2)
    xbounds2d = np.empty((ny, nx, 4), "d")
    ybounds2d = np.empty((ny, nx, 4), "d")
    xbounds2d[..., 0] = xbounds2d[..., 3] = xb1d[..., 0]
    xbounds2d[..., 1] = xbounds2d[..., 2] = xb1d[..., 1]
    ybounds2d[..., 0] = ybounds2d[..., 1] = yb1d[..., 0]
    ybounds2d[..., 2] = ybounds2d[..., 3] = yb1d[..., 1]
    return xbounds2d, ybounds2d


def create_regular_grid(
    nx: int, ny: int, lon_range: Tuple[float, float], lat_range: Tuple[float, float], mask=None
) -> Dict:
    """Create a regular latitude-longitude grid

    Parameters:
    -----------
    nx, ny : int
        Grid dimensions
    lon_range, lat_range : tuple(float, float)
        Longitude and latitude ranges in degrees

    Return
    ------
    dict
        With the following keys: lon, lat, lon_bounds, lat_bounds, lon_edges, lat_edges

    """
    # Create 1D coordinates for cell centers
    lons_1d = np.linspace(lon_range[0], lon_range[1], nx)
    lats_1d = np.linspace(lat_range[0], lat_range[1], ny)

    # Create 2D meshgrids for cell centers
    lons, lats = np.meshgrid(lons_1d, lats_1d)

    # Create cell boundaries (edges between cells)
    dlon = (lon_range[1] - lon_range[0]) / (nx - 1)
    dlat = (lat_range[1] - lat_range[0]) / (ny - 1)

    # Edges
    lon_edges_1d = np.linspace(lon_range[0] - dlon / 2, lon_range[1] + dlon / 2, nx + 1)
    lat_edges_1d = np.linspace(lat_range[0] - dlat / 2, lat_range[1] + dlat / 2, ny + 1)
    lon_edges, lat_edges = np.meshgrid(lon_edges_1d, lat_edges_1d)

    # Corners/bounds (ny, nx, 4)
    lon_bounds = edges2bounds(lon_edges)
    lat_bounds = edges2bounds(lat_edges)

    # Return new copies of arrays to ensure no sharing
    grid = {
        "lon": lons,
        "lat": lats,
        "lon_bounds": lon_bounds,
        "lat_bounds": lat_bounds,
        "lon_edges": lon_edges,
        "lat_edges": lat_edges,
        "type": "rectangular",
        "mask": mask,
    }
    return grid


def create_rotated_grid(
    nx: int,
    ny: int,
    pole_lon: float,
    pole_lat: float,
    rotation: float,
    lon_span: float,
    lat_span: float,
    mask=None,
) -> Dict:
    """
    Create a rotated grid (simplified rotated pole).

    Parameters:
    -----------
    nx, ny : int
        Grid dimensions
    pole_lon, pole_lat : float
        Location of the rotated pole in degrees
    rotation : float
        Additional rotation angle in degrees
    lon_span, lat_span : float
        Span of the grid in rotated coordinates

    Return
    ------
    dict
        With the following keys: lon, lat, lon_bounds, lat_bounds, lon_edges, lat_edges
    """
    lon_range = (-lon_span / 2, lon_span / 2)
    lat_range = (-lat_span / 2, lat_span / 2)
    rgrid = create_regular_grid(nx, ny, lon_range, lat_range)

    # Simple rotation (not full rotated pole transformation)
    rot_rad = np.radians(rotation)

    # Apply rotation
    lons = rgrid["lon"] * np.cos(rot_rad) - rgrid["lat"] * np.sin(rot_rad) + pole_lon
    lats = rgrid["lon"] * np.sin(rot_rad) + rgrid["lat"] * np.cos(rot_rad) + pole_lat

    lon_edges = rgrid["lon_edges"] * np.cos(rot_rad) - rgrid["lat_edges"] * np.sin(rot_rad) + pole_lon
    lat_edges = rgrid["lon_edges"] * np.sin(rot_rad) + rgrid["lat_edges"] * np.cos(rot_rad) + pole_lat

    # Corners/bounds (ny, nx, 4)
    lon_bounds = edges2bounds(lon_edges)
    lat_bounds = edges2bounds(lat_edges)

    # Return new copies of all arrays to ensure no sharing
    grid = {
        "lon": lons,
        "lat": lats,
        "lon_bounds": lon_bounds,
        "lat_bounds": lat_bounds,
        "lon_edges": lon_edges,
        "lat_edges": lat_edges,
        "type": "curvilinear",
        "mask": mask,
    }
    return grid


def plot_grid(ax, grid, color="k", s=2, lw=0.25, marker="."):
    """Add grid centers and edges to a plot"""
    out = []
    out.append(ax.scatter(grid["lon"], grid["lat"], c=color, s=s, marker=marker))
    if "lon_edges" in grid:
        out.append(ax.plot(grid["lon_edges"], grid["lat_edges"], color=color, lw=lw))
        out.append(ax.plot(grid["lon_edges"].T, grid["lat_edges"].T, color=color, lw=lw))
    return out


def get_dlon_dlat(grid, quantile=0.1):
    dlonx = np.quantile(np.diff(grid["lon"], axis=1), quantile)
    dlony = np.quantile(np.diff(grid["lon"], axis=0), quantile)
    dlon = max(dlonx, dlony)
    dlatx = np.quantile(np.diff(grid["lat"], axis=1), quantile)
    dlaty = np.quantile(np.diff(grid["lat"], axis=0), quantile)
    dlat = max(dlatx, dlaty)
    return dlon, dlat


def check_grid_type(grid, tol=1e-8):
    """Infer if grid is regular, rectangular or curvilinear"""
    if "type" in grid and grid["type"] is not None:
        return
    for axis, coord in ((0, "lat"), (1, "lon")):
        coord = grid[coord]
        if not np.allclose(coord.min(1 - axis), coord.max(1 - axis), atol=tol, equal_nan=True):
            grid["type"] = "curvilinear"
            return
        diff = np.diff(coord, axis)
        if not np.allclose(diff, diff.mean(), atol=tol, equal_nan=True):
            grid["type"] = "rectangular"
            return
    return "regular"
