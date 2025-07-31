#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Numba-Accelerated geographic utilities
"""

import numba as nb
import numpy as np
from numba import vectorize, int32, int64, float32, float64

# Constants
EARTH_RADIUS = 6371.0e3  # Earth radius in meters
DEG2RAD = np.pi / 180.0
RAD2DEG = 180.0 / np.pi
EPSILON = 1e-12


@nb.njit(cache=True)
def haversine(lat1: float, lon1: float, lat2: float, lon2: float) -> float:
    """Calculate great circle distance between two points on Earth (in meters)."""
    lat1_rad = lat1 * DEG2RAD
    lon1_rad = lon1 * DEG2RAD
    lat2_rad = lat2 * DEG2RAD
    lon2_rad = lon2 * DEG2RAD

    dlat = lat2_rad - lat1_rad
    dlon = lon2_rad - lon1_rad

    a = np.sin(dlat / 2) ** 2 + np.cos(lat1_rad) * np.cos(lat2_rad) * np.sin(dlon / 2) ** 2
    c = 2 * np.arcsin(np.sqrt(a))

    return c


@nb.njit(cache=True)
def normalize_longitude(lon: float) -> float:
    """Normalize longitude to [-180, 180] range."""
    while lon > 180.0:
        lon -= 360.0
    while lon < -180.0:
        lon += 360.0
    return lon


@vectorize(
    [int32(int32, int32), int64(int64, int64), float32(float32, float32), float64(float64, float64)],
    cache=True,
)
def diff_lon(lon0, lon1):
    dlon = lon1 - lon0
    if dlon > 0:
        while dlon > 180:
            dlon -= 360
    else:
        while dlon < -180:
            dlon += 360
    return dlon


@nb.njit(cache=True, fastmath=True)
def closest_point(lons, lats, target_lon, target_lat):
    """Find indices of closest point on 2D lon/lat grid

    Parameters
    ----------
    lons: array_like(nyi, nxi)
        Grid longitudes in degrees
    lats: array_like(nyi, nxi)
        Grid latitudes in degrees
    target_lon:
        Point longtitude
    target_lat:
        Point latitude

    Return
    ------
    int: i
        index along second dim
    int: j
        Index along first dim
    """
    nyi, nxi = lons.shape
    mindist = np.pi
    i = 0
    j = 0
    for jt in range(0, nyi):
        for it in range(0, nxi):
            dist = haversine(target_lon, target_lat, lons[jt, it], lats[jt, it])
            if dist <= mindist:
                i = it
                j = jt
                mindist = dist
    return i, j


@nb.njit(cache=True, fastmath=True)
def closest_point_range(lons, lats, target_lon, target_lat, imin, ni, istep, jmin, nj, jstep):
    """Find indices of closest point on 2D lon/lat grid

    Parameters
    ----------
    lons: array_like(nyi, nxi)
        Grid longitudes in degrees
    lats: array_like(nyi, nxi)
        Grid latitudes in degrees
    target_lon:
        Point longtitude
    target_lat:
        Point latitude

    Return
    ------
    int: i
        index along second dim
    int: j
        Index along first dim
    """
    ny, nx = lons.shape
    mindist = np.inf
    i = -1
    j = -1
    for jt in range(jmin, ny, jstep):
        for it in range(imin, nx, istep):
            dist = haversine(target_lon, target_lat, lons[jt, it], lats[jt, it])
            if dist <= mindist:
                i = it
                j = jt
                mindist = dist
    return i, j, mindist


@nb.njit(cache=True, fastmath=True)
def closest_point_fast(lons, lats, target_lon, target_lat):
    """
    Fast approximation for closest point using subsampling for large grids.

    Returns
    -------
    int
        I index
    int
        J index
    """
    ny, nx = lons.shape

    # For very large grids, use hierarchical search
    if ny > 50 or nx > 50:
        # Coarse search with subsampling
        step_y = max(1, ny // 20)
        step_x = max(1, nx // 20)

        best_i, best_j, mindist = closest_point_range(
            lons, lats, target_lon, target_lat, 0, nx, step_x, 0, ny, step_y
        )

        # Refine search in neighborhood
        j_start = max(0, best_j - step_y // 2 - 1)
        j_end = min(ny, best_j + step_y // 2 + 2)
        i_start = max(0, best_i - step_x // 2 - 1)
        i_end = min(nx, best_i + step_x // 2 + 2)

        best_i, best_j, mindist = closest_point_range(
            lons, lats, target_lon, target_lat, i_start, i_end, 1, j_start, j_end, 1
        )

        return best_i, best_j
    else:
        # For small grids, do full search
        best_i, best_j, mindist = closest_point_range(lons, lats, target_lon, target_lat, 0, nx, 1, 0, ny, 1)

        return best_i, best_j


# %% Polygons


@nb.njit(cache=True)
def ensure_counterclockwise(lats: np.ndarray, lons: np.ndarray) -> tuple:
    """
    Ensure polygon vertices are ordered counterclockwise.
    Returns corrected vertex arrays.
    """
    n = len(lats)
    if n < 3:
        return lats, lons

    # Calculate signed area to determine orientation
    signed_area = 0.0
    for i in range(n):
        j = (i + 1) % n
        # Use spherical coordinates directly for orientation test
        signed_area += (lons[j] - lons[i]) * (lats[j] + lats[i])

    # If area is positive, vertices are clockwise - reverse them
    if signed_area > 0:
        return lats[::-1], lons[::-1]
    else:
        return lats, lons


@nb.njit(cache=True)
def spherical_area(lats: np.ndarray, lons: np.ndarray) -> float:
    """Calculate a polygon area in spherical coordinates"""
    n = len(lats)
    if n < 3:
        return 0.0

    # Radians
    lats_rad = lats * DEG2RAD
    lons_rad = lons * DEG2RAD

    area = 0.0
    for i in range(n):
        j = (i + 1) % n

        lat1, lon1 = lats_rad[i], lons_rad[i]
        lat2, lon2 = lats_rad[j], lons_rad[j]

        # Cyclic
        dlon = lon2 - lon1
        if abs(dlon) > np.pi:
            dlon = dlon - np.sign(dlon) * 2 * np.pi

        # Integrate
        area += dlon * (np.sin(lat1) + np.sin(lat2))

    return abs(area) * EARTH_RADIUS**2 / 2.0


@nb.njit(cache=True)
def quick_overlap_check(
    src_lats: np.ndarray, src_lons: np.ndarray, dst_lats: np.ndarray, dst_lons: np.ndarray
) -> bool:
    """
    Quick bounding box check to eliminate obviously non-overlapping cells.
    """
    src_lat_min, src_lat_max = np.min(src_lats), np.max(src_lats)
    src_lon_min, src_lon_max = np.min(src_lons), np.max(src_lons)
    dst_lat_min, dst_lat_max = np.min(dst_lats), np.max(dst_lats)
    dst_lon_min, dst_lon_max = np.min(dst_lons), np.max(dst_lons)

    # Check latitude overlap
    if src_lat_max < dst_lat_min - EPSILON or dst_lat_max < src_lat_min - EPSILON:
        return False

    # Handle longitude wrapping
    src_lon_span = src_lon_max - src_lon_min
    dst_lon_span = dst_lon_max - dst_lon_min

    # If either spans more than 180 degrees, assume potential overlap
    if src_lon_span > 180.0 or dst_lon_span > 180.0:
        return True

    # Check longitude overlap with wrapping
    if src_lon_max < dst_lon_min - EPSILON or dst_lon_max < src_lon_min - EPSILON:
        # Check for wrapping around dateline
        if not ((src_lon_min < -90 and dst_lon_max > 90) or (dst_lon_min < -90 and src_lon_max > 90)):
            return False

    return True


@nb.njit(cache=True)
def is_point_on_edge(p1, p2, q):
    """
    Check if point q is on the inside of the edge defined by p1->p2.
    Uses cross product to determine which side of the line the point is on.
    We assume counter-clockwize order.

    Parameters
    ----------
    p1, p2:
        Two points defining the edge (tuples or arrays of length 2)
    q:
        Query point (tuple or array of length 2)

    Returns
    -------
    bool
        True if point is inside (left side of edge), False otherwise
    """
    R = (p2[0] - p1[0]) * (q[1] - p1[1]) - (p2[1] - p1[1]) * (q[0] - p1[0])
    return R >= 0


@nb.njit(cache=True)
def compute_intersection(p1, p2, p3, p4):
    """
    Compute intersection point between two line segments.
    First segment: p1->p2, Second segment: p3->p4

    Parameters
    ----------
    p1, p2:
        Points defining first line segment
    p3, p4:
        Points defining second line segment

    Returns
    -------
    tuple
        Intersection point as (x, y) tuple
    """
    # Handle vertical lines to avoid division by zero
    if abs(p2[0] - p1[0]) < 1e-10:  # First line is vertical
        x = p1[0]
        # Slope and intercept of second line
        if abs(p4[0] - p3[0]) < 1e-10:  # Both lines vertical - should not happen in proper usage
            return (p1[0], p1[1])  # Return arbitrary point
        m2 = (p4[1] - p3[1]) / (p4[0] - p3[0])
        b2 = p3[1] - m2 * p3[0]
        y = m2 * x + b2

    elif abs(p4[0] - p3[0]) < 1e-10:  # Second line is vertical
        x = p3[0]
        # Slope and intercept of first line
        m1 = (p2[1] - p1[1]) / (p2[0] - p1[0])
        b1 = p1[1] - m1 * p1[0]
        y = m1 * x + b1

    else:  # Neither line is vertical
        m1 = (p2[1] - p1[1]) / (p2[0] - p1[0])
        b1 = p1[1] - m1 * p1[0]

        m2 = (p4[1] - p3[1]) / (p4[0] - p3[0])
        b2 = p3[1] - m2 * p3[0]

        # Check for parallel lines
        if abs(m1 - m2) < 1e-10:
            return (p1[0], p1[1])  # Return arbitrary point for parallel lines

        x = (b2 - b1) / (m1 - m2)
        y = m1 * x + b1

    return (x, y)


@nb.njit(cache=True)
def clip_polygon_against_edge(subject_polygon, clip_edge_start, clip_edge_end):
    """
    Clip a polygon against a single edge using Sutherland-Hodgman algorithm.

    Parameters
    ----------
    subject_polygon:
        Input polygon as array of (x, y) points
    clip_edge_start, clip_edge_end:
        Points defining the clipping edge

    Returns
    -------
    array(n, 2)
        Clipped polygon as array of (x, y) points
    """
    if len(subject_polygon) == 0:
        return np.empty((0, 2), dtype=np.float64)

    # Use a temporary list to collect output vertices
    output_vertices = []

    # Process each edge of the subject polygon
    for j in range(len(subject_polygon)):
        # Current edge of subject polygon
        s_edge_start = subject_polygon[j - 1]  # Previous vertex (wraps around)
        s_edge_end = subject_polygon[j]  # Current vertex

        if is_point_on_edge(clip_edge_start, clip_edge_end, s_edge_end):
            # End vertex is inside
            if not is_point_on_edge(clip_edge_start, clip_edge_end, s_edge_start):
                # Start vertex is outside, end vertex is inside
                # Add intersection point
                intersection = compute_intersection(s_edge_start, s_edge_end, clip_edge_start, clip_edge_end)
                output_vertices.append(intersection)
            # Add the end vertex
            output_vertices.append((s_edge_end[0], s_edge_end[1]))

        elif is_point_on_edge(clip_edge_start, clip_edge_end, s_edge_start):
            # Start vertex is inside, end vertex is outside
            # Add only the intersection point
            intersection = compute_intersection(s_edge_start, s_edge_end, clip_edge_start, clip_edge_end)
            output_vertices.append(intersection)
        # If both vertices are outside, add nothing

    # Convert list to numpy array
    if len(output_vertices) == 0:
        return np.empty((0, 2), dtype=np.float64)

    result = np.empty((len(output_vertices), 2), dtype=np.float64)
    for i in range(len(output_vertices)):
        result[i, 0] = output_vertices[i][0]
        result[i, 1] = output_vertices[i][1]

    return result


@nb.njit(cache=True)
def clip_polygon(subject_polygon, clipping_polygon):
    """
    Clip subject_polygon against clipping_polygon using Sutherland-Hodgman algorithm.

    Parameters
    ----------
    subject_polygon: array(n, 2)
        Polygon to be clipped
    clipping_polygon: array(m, 2)
        Clipping polygon

    Returns
    -------
    array(k, 2)
        Clipped polygon with k <= n
    """
    if len(subject_polygon) == 0 or len(clipping_polygon) == 0:
        return np.empty((0, 2), dtype=np.float64)

    # Start with the original subject polygon
    current_polygon = subject_polygon.copy()

    # Clip against each edge of the clipping polygon
    for i in range(len(clipping_polygon)):
        if len(current_polygon) == 0:
            break

        # Define the current clipping edge
        clip_edge_start = clipping_polygon[i - 1]  # Previous vertex (wraps around)
        clip_edge_end = clipping_polygon[i]  # Current vertex

        # Clip current polygon against this edge
        current_polygon = clip_polygon_against_edge(current_polygon, clip_edge_start, clip_edge_end)

    return current_polygon


@nb.njit(cache=True)
def compute_overlap_area(
    src_bounds_lat: np.ndarray,
    src_bounds_lon: np.ndarray,
    dst_bounds_lat: np.ndarray,
    dst_bounds_lon: np.ndarray,
) -> float:
    """
    Compute overlap area between two spherical polygon cells that are defined by their bounds
    """
    # Handle degenerate cases
    if len(src_bounds_lat) < 3 or len(dst_bounds_lat) < 3:
        return 0.0

    # Quick overlap check first
    if not quick_overlap_check(src_bounds_lat, src_bounds_lon, dst_bounds_lat, dst_bounds_lon):
        return 0.0

    # Normalize longitudes
    src_lons = np.array([normalize_longitude(lon) for lon in src_bounds_lon])
    dst_lons = np.array([normalize_longitude(lon) for lon in dst_bounds_lon])

    # Check for longitude wrapping issues
    src_span = np.max(src_lons) - np.min(src_lons)
    dst_span = np.max(dst_lons) - np.min(dst_lons)

    if src_span > 180.0 or dst_span > 180.0:
        # For cells that wrap around the dateline, use a simplified approach
        # TODO: A full implementation would split at the dateline
        return 0.0

    # Null areas
    src_area = spherical_area(src_bounds_lat, src_bounds_lon)
    dst_area = spherical_area(dst_bounds_lat, dst_bounds_lon)

    if src_area < EPSILON or dst_area < EPSILON:
        return 0.0

    # Intersection
    src_poly = np.empty((src_bounds_lat.size, 2))
    src_poly[:, 0] = src_bounds_lon
    src_poly[:, 1] = src_bounds_lat
    dst_poly = np.empty((dst_bounds_lat.size, 2))
    dst_poly[:, 0] = dst_bounds_lon
    dst_poly[:, 1] = dst_bounds_lat
    clip_poly = clip_polygon(src_poly, dst_poly)

    # Area
    clip_area = spherical_area(clip_poly[:, 1], clip_poly[:, 0])
    if clip_area < EPSILON:
        return 0.0
    return clip_area
