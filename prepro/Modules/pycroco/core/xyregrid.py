#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Numba-Accelerated Curvilinear Horizontal Regridder

A high-performance regridding library for curvilinear and rectangular horizontal grids
using Numba JIT compilation for optimal performance with large grids.

Features:
- Bilinear interpolation for smooth fields
- Conservative remapping preserving cell integrals
- Sparse matrix weight computation and storage
- Support for 2D, 3D, and 4D data arrays
- Efficient memory usage for large grids
- Save/load precomputed weights
"""

import math
import numba as nb
import numpy as np
from scipy import sparse
import pickle
from typing import Tuple, Dict, Optional, Union

from .grid import edges2bounds, centers2edges, check_grid_type
from .geo import (
    spherical_area,
    compute_overlap_area,
    EPSILON,
    diff_lon,
    closest_point_fast as closest_point,
)


# %% Bilinear


@nb.njit(cache=True, fastmath=True)
def bilinear_cell_coords(x1, x2, x3, x4, y1, y2, y3, y4, x, y):
    """
    Compute bilinear relative cell coordinates for counter-clockwise vertex ordering.

    This function computes the relative coordinates (p, q) of a point (x, y) within
    a quadrilateral cell defined by four vertices in counter-clockwise order.

    Parameters
    ----------
    x1, y1 : float
        Coordinates of the first vertex (bottom-left)
    x2, y2 : float
        Coordinates of the second vertex (bottom-right)
    x3, y3 : float
        Coordinates of the third vertex (top-right)
    x4, y4 : float
        Coordinates of the fourth vertex (top-left)
    x, y : float
        Coordinates of the point to locate within the cell

    Returns
    -------
    p : float
        Relative coordinate in the first parametric direction [0, 1]
        p=0 corresponds to the left edge, p=1 to the right edge
    q : float
        Relative coordinate in the second parametric direction [0, 1]
        q=0 corresponds to the bottom edge, q=1 to the top edge

    Notes
    -----
    The vertices must be ordered counter-clockwise:

    4 --- 3
    |     |
    1 --- 2

    If the point is outside the cell, returns (-1.0, -1.0).

    The bilinear transformation is:
    x(p,q) = (1-p)(1-q)*x1 + p(1-q)*x2 + p*q*x3 + (1-p)*q*x4
    y(p,q) = (1-p)(1-q)*y1 + p(1-q)*y2 + p*q*y3 + (1-p)*q*y4

    Examples
    --------
    >>> # Unit square with counter-clockwise vertices
    >>> p, q = bilinear_cell_coords(0.0, 1.0, 1.0, 0.0,  # x coords
    ...                            0.0, 0.0, 1.0, 1.0,  # y coords
    ...                            0.5, 0.5)             # target point
    >>> print(f"p={p:.3f}, q={q:.3f}")
    p=0.500, q=0.500
    """
    # FIXME: wrap lon
    # Remapped coordinates for the algorithm
    xx1, yy1 = x1, y1  # bottom-left (same)
    xx2, yy2 = x4, y4  # top-left (was input 4)
    xx3, yy3 = x3, y3  # top-right (same)
    xx4, yy4 = x2, y2  # bottom-right (was input 2)

    # Coefficients for the bilinear transformation
    a = xx4 - xx1
    b = xx2 - xx1
    c = xx3 - xx4 - xx2 + xx1
    d = yy4 - yy1
    e = yy2 - yy1
    f = yy3 - yy4 - yy2 + yy1

    # Solve quadratic equation A*p**2 + B*p + C = 0
    yy = y - yy1
    xx = x - xx1
    AA = c * d - a * f
    BB = -c * yy + b * d + xx * f - a * e
    CC = -yy * b + e * xx

    if abs(AA) < EPSILON:
        # Linear case
        if abs(BB) < EPSILON:
            # Degenerate case
            p1 = 0.5
            p2 = 0.5
        else:
            p1 = -CC / BB
            p2 = p1
    else:
        # Quadratic case
        DD = BB * BB - 4.0 * AA * CC
        if DD < 0.0:
            # No real solution - point is outside
            return -1.0, -1.0
        sDD = math.sqrt(DD)
        p1 = (-BB - sDD) / (2.0 * AA)
        p2 = (-BB + sDD) / (2.0 * AA)

    # Get q from p for first solution
    if abs(b + c * p1) > EPSILON:
        q1 = (xx - a * p1) / (b + c * p1)
    elif abs(e + f * p1) > EPSILON:
        q1 = (yy - d * p1) / (e + f * p1)
    else:
        q1 = 0.5  # fallback

    # Check if first solution is valid (inside unit square)
    if 0.0 <= p1 <= 1.0 and 0.0 <= q1 <= 1.0:
        p, q = p1, q1
    else:
        # Try second solution
        if abs(b + c * p2) > EPSILON:
            q2 = (xx - a * p2) / (b + c * p2)
        elif abs(e + f * p2) > EPSILON:
            q2 = (yy - d * p2) / (e + f * p2)
        else:
            q2 = 0.5  # fallback

        if 0.0 <= p2 <= 1.0 and 0.0 <= q2 <= 1.0:
            p, q = p2, q2
        else:
            # Neither solution is valid - check with tolerance
            if -EPSILON <= p1 <= 1.0 + EPSILON and -EPSILON <= q1 <= 1.0 + EPSILON:
                p, q = p1, q1
            elif -EPSILON <= p2 <= 1.0 + EPSILON and -EPSILON <= q2 <= 1.0 + EPSILON:
                p, q = p2, q2
            else:
                # Point is outside the cell
                return -1.0, -1.0

    # Final check with tolerance
    if p < -EPSILON or q < -EPSILON or p > 1.0 + EPSILON or q > 1.0 + EPSILON:
        return -1.0, -1.0

    return p, q


@nb.njit(cache=True, parallel=True)
def compute_bilinear_weights(
    src_centers_lon,
    src_centers_lat,
    dst_centers_lon,
    dst_centers_lat,
    grid_type,
    src_mask=None,
    dst_mask=None,
):
    """
    Optimized bilinear weights computation

    Parameters
    ----------
    src_centers_lon, src_centers_lat : np.ndarray
        Source grid center coordinates (2D arrays)
    dst_centers_lon, dst_centers_lat : np.ndarray
        Destination grid center coordinates (2D arrays)
    grid_type : int
        Grid type: 0=regular, 1=rectangular, 2=curvilinear
    src_mask : np.ndarray, optional
        Boolean mask for valid source points (2D array, True = valid)
    dst_mask : np.ndarray, optional
        Boolean mask for valid destination points (2D array, True = valid)

    Returns
    -------
    tuple
        (row_indices, col_indices, weights_data, valid_dst_points)
    """

    src_ny, src_nx = src_centers_lat.shape
    dst_ny, dst_nx = dst_centers_lat.shape
    n_dst = dst_ny * dst_nx

    # Pre-compute grid parameters for regular grids
    src_dlon = src_dlat = src_lon_start = src_lat_start = 0.0
    if grid_type == 0:
        src_dlon = diff_lon(src_centers_lon[0, 0], src_centers_lon[0, 1])
        src_dlat = src_centers_lat[1, 0] - src_centers_lat[0, 0]
        src_lon_start = src_centers_lon[0, 0]
        src_lat_start = src_centers_lat[0, 0]

    all_row_indices = np.zeros((n_dst, 4), dtype=np.int64)
    all_col_indices = np.zeros((n_dst, 4), dtype=np.int64)
    all_weights_data = np.zeros((n_dst, 4), dtype=np.float64)
    valid_dst_points = np.zeros(n_dst, dtype=np.bool_)

    # Parallel loop over destination points
    for dst_idx in nb.prange(n_dst):

        # Convert flat index to 2D
        dst_j = dst_idx // dst_nx
        dst_i = dst_idx % dst_nx

        # Skip if destination point is masked out
        if dst_mask is not None and not dst_mask[dst_j, dst_i]:
            continue
        dst_lon = dst_centers_lon[dst_j, dst_i]
        dst_lat = dst_centers_lat[dst_j, dst_i]

        # Skip invalid coordinates
        if not (-180 <= dst_lon <= 180 and -90 <= dst_lat <= 90):
            continue

        found_cell = False
        src_i = src_j = -1
        a = b = 0.0

        if grid_type == 0:  # Regular grid
            fi = diff_lon(src_lon_start, dst_lon) / src_dlon
            fj = (dst_lat - src_lat_start) / src_dlat

            src_i = int(fi)
            src_j = int(fj)

            if 0 <= src_i < src_nx - 1 and 0 <= src_j < src_ny - 1:
                a = fi - src_i  # Fractional part
                b = fj - src_j
                found_cell = True

        elif grid_type == 1:  # Rectangular grid
            src_i = -1
            src_j = -1
            for i in range(src_nx - 1):
                if (
                    diff_lon(src_centers_lon[0, i], dst_lon) * diff_lon(dst_lon, src_centers_lon[0, i + 1])
                ) >= 0:
                    src_i = i
                    break
            for j in range(src_ny - 1):
                if dst_lat >= src_centers_lat[j, 0] and dst_lat <= src_centers_lat[j + 1, 0]:
                    src_j = j
                    break
            if src_i >= 0 and src_j >= 0:
                a = diff_lon(src_centers_lon[0, src_i], dst_lon) / diff_lon(
                    src_centers_lon[0, src_i], src_centers_lon[0, src_i + 1]
                )
                b = (dst_lat - src_centers_lat[src_j, 0]) / (
                    src_centers_lat[src_j + 1, 0] - src_centers_lat[src_j, 0]
                )
                found_cell = True

        else:  # Curvilinear grid
            # Find closest point first
            ic, jc = closest_point(src_centers_lon, src_centers_lat, dst_lon, dst_lat)

            # Search in neighborhood around closest point
            for src_j in range(max(jc - 1, 0), min(jc + 1, src_ny - 1)):
                for src_i in range(max(ic - 1, 0), min(ic + 1, src_nx - 1)):
                    # Skip if all corners of source cell are masked
                    if src_mask is not None and (
                        not src_mask[src_j, src_i]
                        and not src_mask[src_j, src_i + 1]
                        and not src_mask[src_j + 1, src_i]
                        and not src_mask[src_j + 1, src_i + 1]
                    ):
                        continue

                    # Get relative position in cell
                    a, b = bilinear_cell_coords(
                        src_centers_lon[src_j, src_i],  # bottom-left
                        src_centers_lon[src_j, src_i + 1],  # bottom-right
                        src_centers_lon[src_j + 1, src_i + 1],  # top-right
                        src_centers_lon[src_j + 1, src_i],  # top-left
                        src_centers_lat[src_j, src_i],
                        src_centers_lat[src_j, src_i + 1],
                        src_centers_lat[src_j + 1, src_i + 1],
                        src_centers_lat[src_j + 1, src_i],
                        dst_lon,
                        dst_lat,
                    )

                    if a >= 0.0 and b >= 0.0 and a <= 1 and b <= 1:  # Found valid cell
                        found_cell = True
                        break
                if found_cell:
                    break

        if not found_cell:
            continue

        # Check source mask for rectangular/regular grids
        if found_cell and src_mask is not None and grid_type <= 1:
            if not (
                src_mask[src_j, src_i]
                or src_mask[src_j, src_i + 1]
                or src_mask[src_j + 1, src_i]
                or src_mask[src_j + 1, src_i + 1]
            ):
                found_cell = False
                continue

        # Clamp coordinates to valid range
        a = max(0.0, min(1.0, a))
        b = max(0.0, min(1.0, b))

        # Compute corner indices and weights
        corner_indices = np.array(
            [
                src_j * src_nx + src_i,  # SW corner (bottom-left)
                src_j * src_nx + (src_i + 1),  # SE corner (bottom-right)
                (src_j + 1) * src_nx + (src_i + 1),  # NE corner (top-right)
                (src_j + 1) * src_nx + src_i,  # NW corner (top-left)
            ],
            dtype=np.int64,
        )

        weights = np.array(
            [
                (1.0 - a) * (1.0 - b),  # SW weight
                a * (1.0 - b),  # SE weight
                a * b,  # NE weight
                (1.0 - a) * b,  # NW weight
            ],
            dtype=np.float64,
        )
        all_row_indices[dst_idx] = dst_idx
        all_col_indices[dst_idx] = corner_indices
        all_weights_data[dst_idx] = weights
        valid_dst_points[dst_idx] = True

    # Combine results
    total_weights = np.sum(valid_dst_points)
    row_indices = np.zeros(total_weights * 4, dtype=np.int64)
    col_indices = np.zeros(total_weights * 4, dtype=np.int64)
    weights_data = np.zeros(total_weights * 4, dtype=np.float64)
    idx = 0
    for dst_idx in range(n_dst):
        if valid_dst_points[dst_idx]:
            for i in range(4):
                row_indices[4 * idx + i] = all_row_indices[dst_idx, i]
                col_indices[4 * idx + i] = all_col_indices[dst_idx, i]
                weights_data[4 * idx + i] = all_weights_data[dst_idx, i]
            idx += 1

    return row_indices, col_indices, weights_data, valid_dst_points


# %% Conservative


@nb.njit(cache=True)
def compute_conservative_weights(
    src_grid_bounds_lat: np.ndarray,
    src_grid_bounds_lon: np.ndarray,
    dst_grid_bounds_lat: np.ndarray,
    dst_grid_bounds_lon: np.ndarray,
    dst_mask: np.ndarray = None,
) -> tuple:
    """
    Compute exact conservative remapping weights using robust geometric intersection.

    Parameters
    ----------
    src_grid_bounds_lat, src_grid_bounds_lon: np.ndarray
        Source grid cell corners
    dst_grid_bounds_lat, dst_grid_bounds_lon: np.ndarray
        Destination grid cell corners

    Returns
    -------
    tuple
        Tuple of (row_indices, col_indices, weights, valid_dst_points)
        where valid_dst_points is a boolean mask indicating which destination
        cells have been covered by at least one source cell.
    """
    n_src_cells = src_grid_bounds_lat.shape[0]
    n_dst_cells = dst_grid_bounds_lat.shape[0]

    # Pre-calculate destination cell areas for normalization
    dst_areas = np.zeros(n_dst_cells)
    for j in range(n_dst_cells):
        if dst_mask is not None and dst_mask[j]:
            dst_areas[j] = spherical_area(dst_grid_bounds_lat[j], dst_grid_bounds_lon[j])

    # Track which destination cells have been covered by source cells
    valid_dst_points = np.zeros(n_dst_cells, dtype="?")  # nb.boolean)

    # Estimate maximum number of links
    max_links = min(n_src_cells * 10, n_src_cells * n_dst_cells)

    # Storage for sparse matrix
    row_indices = np.zeros(max_links, dtype=np.int64)
    col_indices = np.zeros(max_links, dtype=np.int64)
    weights = np.zeros(max_links, dtype=np.float64)

    link_count = 0

    # Compute overlaps
    for j in range(n_dst_cells):
        if dst_areas[j] < EPSILON:
            continue

        for i in range(n_src_cells):
            # Compute overlap area
            overlap_area = compute_overlap_area(
                src_grid_bounds_lat[i],
                src_grid_bounds_lon[i],
                dst_grid_bounds_lat[j],
                dst_grid_bounds_lon[j],
            )

            # Ensure non-negative area
            overlap_area = max(0.0, overlap_area)

            if overlap_area > EPSILON:
                # Normalize by destination cell area
                weight = overlap_area / dst_areas[j]

                if link_count < max_links and weight > EPSILON:
                    row_indices[link_count] = j
                    col_indices[link_count] = i
                    weights[link_count] = weight
                    link_count += 1

                    # Mark this destination cell as covered
                    valid_dst_points[j] = True

    return (row_indices[:link_count], col_indices[:link_count], weights[:link_count], valid_dst_points)


# %% Regridder


class XYRegridder:
    """
    Numba-accelerated horizontal regridder for curvilinear and rectangular horizontal grids.
    """

    valid_methods = ["bilinear", "conservative"]
    valid_grid_types = ["regular", "rectangular", "curvilinear"]

    def __init__(self, src_grid: Dict, dst_grid: Dict, method: str = "bilinear", num_threads=0):
        """
        Initialize the regridder.

        Parameters:
        -----------
        src_grid : dict
            Source grid containing 'lons', 'lats', 'lon_bounds', 'lat_bounds', 'type', 'mask'
        dst_grid : dict
            Destination grid with same structure
        method : str
            Interpolation method: 'bilinear' or 'conservative'
        """
        # Validate method first
        if method not in self.valid_methods:
            raise ValueError(f"Method '{method}' not supported. Valid methods: {self.valid_methods}")

        # Make copies
        self.src_grid = src_grid.copy()
        self.dst_grid = dst_grid.copy()
        self.method = method
        self.weights = self.weights_args = None
        self.num_threads = num_threads

        # Validate inputs
        self._validate_grids()

        # Convert to proper formats
        self._prepare_grids()

    def _validate_grids(self):
        """Validate grid inputs."""
        required_keys = ["lon", "lat"]
        if self.method == "conservative":
            required_keys.extend(["lon_bounds", "lat_bounds"])

        for grid_name, grid in [("source", self.src_grid), ("destination", self.dst_grid)]:
            for key in required_keys:
                if key not in grid:
                    raise ValueError(f"{grid_name} grid missing required key: '{key}'")

            # Check array shapes and types
            if not isinstance(grid["lon"], np.ndarray) or not isinstance(grid["lat"], np.ndarray):
                raise ValueError(f"{grid_name} grid 'lons' and 'lats' must be numpy arrays")

            if grid["lon"].shape != grid["lat"].shape:
                raise ValueError(f"{grid_name} grid 'lons' and 'lats' must have the same shape")

            if len(grid["lon"].shape) != 2:
                raise ValueError(f"{grid_name} grid 'lons' and 'lats' must be 2D arrays")

            # Check corner arrays
            ny, nx = grid["lon"].shape
            if "lon_bounds" in required_keys:
                if "lon_bounds" not in grid:
                    if "lon_edges" not in grid:
                        grid["lon_edges"] = centers2edges(grid["lon"])
                        grid["lat_edges"] = centers2edges(grid["lat"])
                    grid["lon_bounds"] = edges2bounds(grid["lon_edges"])
                    grid["lat_bounds"] = edges2bounds(grid["lat_edges"])
                elif grid["lon_bounds"].shape != (ny, nx, 4) or grid["lat_bounds"].shape != (ny, nx, 4):
                    raise ValueError(f"{grid_name} grid corner arrays must have shape ({ny}, {nx}, 4)")

            # Check coordinate ranges
            if np.any(grid["lon"] < -180) or np.any(grid["lon"] > 180):
                raise ValueError(f"{grid_name} grid longitudes must be in range [-180, 180]")

            if np.any(grid["lat"] < -90) or np.any(grid["lat"] > 90):
                raise ValueError(f"{grid_name} grid latitudes must be in range [-90, 90]")

            # Validate mask if present
            if "mask" in grid and grid["mask"] is not None:
                if grid["mask"].shape != grid["lon"].shape:
                    raise ValueError(f"{grid_name} grid mask must have same shape as coordinates")
                if grid["mask"].dtype != bool:
                    print(f"Warning: Converting {grid_name} grid mask to boolean")
                    grid["mask"] = grid["mask"].astype(bool)

            # Grid type
            if "type" not in grid:
                check_grid_type(grid)
            else:
                if grid["type"] not in self.valid_grid_types:
                    raise ValueError("Unsupported grid type {grid['type']}")

    def _prepare_grids(self):
        """Prepare grids for numba functions."""
        # Ensure arrays are contiguous and float64
        # Since we made deep copies in __init__, it's safe to modify in place
        for grid in [self.src_grid, self.dst_grid]:
            for key in grid:
                if isinstance(grid[key], np.ndarray):
                    grid[key] = np.ascontiguousarray(grid[key], dtype=np.float64)

    def compute_weights(self):
        """Compute interpolation weights."""
        if self.method == "bilinear":
            kw = {}
            if "mask" in self.src_grid and self.src_grid["mask"] is not None:
                kw["src_mask"] = self.src_grid["mask"]
            if "mask" in self.dst_grid and self.dst_grid["mask"] is not None:
                kw["dst_mask"] = self.dst_grid["mask"]
            row_indices, col_indices, weights_data, valid_dst_points = compute_bilinear_weights(
                self.src_grid["lon"],
                self.src_grid["lat"],
                self.dst_grid["lon"],
                self.dst_grid["lat"],
                self.valid_grid_types.index(self.src_grid["type"]),
                **kw,
                # num_threads=self.num_threads,
            )
        elif self.method == "conservative":
            kw = {}
            if "mask" in self.dst_grid and self.dst_grid["mask"] is not None:
                kw["dst_mask"] = self.dst_grid["mask"].ravel()
            row_indices, col_indices, weights_data, valid_dst_points = compute_conservative_weights(
                self.src_grid["lat_bounds"].reshape(-1, 4),
                self.src_grid["lon_bounds"].reshape(-1, 4),
                self.dst_grid["lat_bounds"].reshape(-1, 4),
                self.dst_grid["lon_bounds"].reshape(-1, 4),
                **kw,
            )
        else:
            raise ValueError(f"Unknown method: {self.method}")

        # Create sparse matrix
        n_dst = self.dst_grid["lat"].size
        n_src = self.src_grid["lat"].size
        self.weights = sparse.csr_matrix((weights_data, (row_indices, col_indices)), shape=(n_dst, n_src))
        self.weights_args = {
            "row_indices": row_indices,
            "col_indices": col_indices,
            "weights_data": weights_data,
            "shape": (n_dst, n_src),
            "valid_dst_points": valid_dst_points,
        }

        # Store mask information for later use
        self._valid_dst_mask = valid_dst_points

        n_valid = np.sum(valid_dst_points)
        n_invalid = n_dst - n_valid

        # print("Bilinear weights computed:")
        # print(f"  Valid interpolation points: {n_valid}/{n_dst} ({100*n_valid/n_dst:.1f}%)")
        # print(f"  Points that will be NaN: {n_invalid}")
        # print(f"  Non-zero weight entries: {len(weights_data)}")

        return self.weights

    def _apply_weights_(self, data2d, skipna, na_thres):
        if self.weights is None:
            self.compute_weights()
        dst_shape = self.dst_grid["lon"].shape
        data_flat = data2d.flatten()

        if skipna or self.method != "bilinear":
            nans = np.isnan(data_flat)
            if self.method == "bilinear" and not nans.any():
                skipna = False
            valid_flat = (~nans).astype("d")
            data_flat = np.where(nans, 0.0, data_flat)

        result_flat = self.weights.dot(data_flat)

        if skipna or self.method != "bilinear":
            fraction_valid = self.weights.dot(valid_flat)
            # tol = 1e-6
            bad = fraction_valid < np.clip(1 - na_thres, EPSILON, 1 - EPSILON)
            fraction_valid[bad] = 1
            result_flat = np.where(bad, np.nan, result_flat / fraction_valid)

        result = result_flat.reshape(dst_shape)

        # Apply mask for invalid interpolation points
        if hasattr(self, "_valid_dst_mask"):
            invalid_mask = ~self._valid_dst_mask.reshape(dst_shape)
            result[invalid_mask] = np.nan

        return result

    def regrid(self, data: np.ndarray, skipna=False, na_thres=1.0) -> np.ndarray:
        """
        Regrid data from source to destination grid.

        Parameters:
        -----------
        data : np.ndarray
            Input data with shape (..., ny_src, nx_src)

        Returns:
        --------
        np.ndarray
            Regridded data with shape (..., ny_dst, nx_dst)
            Points without valid interpolation are set to NaN
        """
        if self.weights is None:
            self.compute_weights()

        # Get original shape and determine how to reshape
        original_shape = data.shape
        src_shape = self.src_grid["lon"].shape
        dst_shape = self.dst_grid["lon"].shape

        # Check if last dimensions match source grid
        if original_shape[-2:] != src_shape:
            raise ValueError(f"Data shape {original_shape} doesn't match source grid {src_shape}")

        # Flatten spatial dimensions for matrix multiplication
        if len(original_shape) == 2:
            return self._apply_weights_(data, skipna, na_thres)

        elif len(original_shape) == 3:
            # 3D case (time, lat, lon) or (level, lat, lon)
            n_time_or_level = original_shape[0]
            result = np.zeros((n_time_or_level,) + dst_shape)

            for t in range(n_time_or_level):
                result[t] = self._apply_weights_(data[t], skipna, na_thres)

            return result

        elif len(original_shape) == 4:
            # 4D case (time, level, lat, lon)
            n_time, n_level = original_shape[0], original_shape[1]
            result = np.zeros((n_time, n_level) + dst_shape)

            for t in range(n_time):
                for l in range(n_level):
                    result[t] = self._apply_weights_(data[t, l], skipna, na_thres)

            return result

        else:
            raise ValueError(f"Unsupported data dimensionality: {len(original_shape)}")

    # def get_interpolation_mask(self):
    #     """
    #     Get a boolean mask indicating which destination points have valid interpolation.

    #     Returns:
    #     --------
    #     np.ndarray
    #         Boolean array with shape of destination grid. True where interpolation
    #         is valid, False where result will be NaN.
    #     """
    #     if self.weights is None:
    #         self.compute_weights()

    #     if hasattr(self, "_valid_dst_mask"):
    #         return self._valid_dst_mask.reshape(self.dst_grid["lon"].shape)
    #     else:
    #         # For conservative method or if mask not computed
    #         return np.ones(self.dst_grid["lon"].shape, dtype=bool)

    # def test_interpolation_coverage(self):
    #     """
    #     Test interpolation coverage by regridding an array of ones.

    #     Returns:
    #     --------
    #     tuple
    #         (coverage_fraction, result_array) where coverage_fraction is the
    #         fraction of destination points with valid interpolation, and
    #         result_array shows the interpolation result for a unit field.
    #     """
    #     if self.weights is None:
    #         self.compute_weights()

    #     # Create array of ones on source grid
    #     ones_field = np.ones(self.src_grid["lon"].shape)

    #     # Regrid the ones field
    #     result = self.regrid(ones_field)

    #     # Count valid points (not NaN and close to 1.0)
    #     valid_points = np.isfinite(result) & (np.abs(result - 1.0) < 0.1)
    #     coverage_fraction = np.sum(valid_points) / result.size

    #     return coverage_fraction, result

    def save_weights(self, filename: str):
        """Save computed weights to file."""
        if self.weights is None:
            raise ValueError("No weights computed yet")

        data = {
            "method": self.method,
            "weights": self.weights,
            "src_shape": self.src_grid["lon"].shape,
            "dst_shape": self.dst_grid["lon"].shape,
        }

        with open(filename, "wb") as f:
            pickle.dump(data, f)

        print(f"Weights saved to {filename}")

    @classmethod
    def load_weights(cls, filename: str):
        """Load weights from file."""
        with open(filename, "rb") as f:
            data = pickle.load(f)

        # Create minimal regridder instance
        regridder = cls.__new__(cls)
        regridder.method = data["method"]
        regridder.weights = data["weights"]
        regridder.src_grid = {"lon": np.zeros(data["src_shape"])}
        regridder.dst_grid = {"lon": np.zeros(data["dst_shape"])}

        print(f"Weights loaded from {filename}")
        return regridder
