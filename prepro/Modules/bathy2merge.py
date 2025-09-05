# bathy2merge.py
# -*- coding: utf-8 -*-

# Author : thibault.delahaye@ird.fr
# Date : September, 2024
# Description : Scripts to merge topo files

# --- Dependencies ---------------------------------------------------------
import numpy as np
import xarray as xr
import gc
from scipy.ndimage import binary_erosion, binary_dilation
from scipy.spatial import cKDTree
from pyproj import CRS, Transformer
from Modules import interp_tools as interp
from Modules.readers import lookvar
from Modules.config_tools import load_ini
from Modules.merge_bathy_tools import create_depth_grid_from_points, find_coords
from Modules.interp_tools import interp_regular_grid


class Bathy2Merge:
    """
    Class to merge high and low resolution bathymetric grids, interpolate missing values,
    and create a blended output grid in NetCDF format.

    The workflow performed by this class is equivalent to the previous procedural function
    `merge_smooth`, and is fully encapsulated in the `merge()` method.

    Main processing steps:
    ----------------------
    1. Loads high-resolution and low-resolution datasets (supports .txt, .tiff, .nc formats).
    2. Optionally reprojects datasets to a common CRS if needed.
    3. Downsamples or crops datasets according to configuration parameters (coarsen_factor, downscale_bounds).
    4. Interpolates the low-resolution grid onto the high-resolution grid coordinates.
    5. Fills NaN values in the high-resolution area using lower-resolution data with smoothing buffers.
    6. Fills remaining NaN values using LOESS interpolation from `pyinterp`.
    7. Creates a buffer mask around the high-resolution grid and performs linear ponderation along the buffer edges.
    8. Saves the final merged grid to a NetCDF file.

    Parameters:
    -----------
    ini_file : str, optional
        Path to a .ini configuration file containing all input file paths, processing parameters,
        chunking settings, LOESS parameters, and buffer configuration. If None, the class
        can be configured manually by setting attributes.

    Configuration keys in the .ini file:
    -------------------------------------
    [File_Paths]
        high_res : str
            Path to the high-resolution grid.
        low_res : str
            Path to the low-resolution grid.
        output_file : str
            Path to save the merged NetCDF output.

    [Processing]
        buffer_width : int
            Width of the smoothing buffer around high-resolution areas.
        min_buffer_width : int
            Minimum width of the buffer.
        target_epsg : str
            EPSG code of the target coordinate reference system (default: 'EPSG:4326').
        coarsen_factor : int, optional
            Downsampling factor for high-resolution grid.
        downscale_bounds : list of float, optional
            [lon_min, lon_max, lat_min, lat_max] to crop the low-resolution grid.

    [Params] (required if high_res is a .txt file)
        shapefile_path : str
        lat_bounds : list of float
        lon_bounds : list of float
        epsg_int : int
        grid_resolution : float
        output_file : str, optional

    [Chunking]
        chunk_size : int
        overlap : int
        size_threshold : int
        method : str, optional

    [LOESS]
        nx : int
        ny : int
        overlap : int

    Methods:
    --------
    merge():
        Executes the full workflow described above, from reading input datasets
        to saving the merged NetCDF output. Handles interpolation, NaN filling,
        smoothing, and buffer linear ponderation.

    Notes:
    ------
    - The class ensures that high and low resolution datasets are compatible in terms of coordinate systems.
    - Buffers are applied around the high-resolution grid to smoothly merge with low-resolution areas.
    - LOESS interpolation is used to fill remaining NaNs after linear buffer smoothing.
    - Output is always saved as a NetCDF file with float32 precision and chunking to limit memory usage.
    """

    # bathy2merge.py

    # -*- coding: utf-8 -*-

    def __init__(self, ini_file=None):
        self.config = {}
        if ini_file:
            self.config = load_ini(ini_file)

        # -------------------
        # File paths
        # -------------------
        file_paths = self.config.get("File_Paths", {})
        self.high_res = file_paths.get("high_res")
        self.low_res = file_paths.get("low_res")
        self.output_file = file_paths.get("output_file", "./merged_output.nc")
        self.topo_key = file_paths.get("topo_key")

        # Check required files
        if not self.high_res:
            raise ValueError("Missing 'high_res' path in [File_Paths] section")
        if not self.low_res:
            raise ValueError("Missing 'low_res' path in [File_Paths] section")

        # -------------------
        # Processing options
        # -------------------
        processing = self.config.get("Processing", {})
        self.buffer_width = int(processing.get("buffer_width", 10))
        self.min_buffer_width = int(processing.get("min_buffer_width", 3))
        self.target_epsg = processing.get("target_epsg", "EPSG:4326")
        self.coarsen_factor = processing.get("coarsen_factor", None)
        self.downscale_bounds = processing.get("downscale_bounds", None)

        # -------------------
        # Chunking
        # -------------------
        chunking = self.config.get("Chunking", {})
        self.chunk_size = int(chunking.get("chunk_size", 1000))
        self.chunk_overlap = int(chunking.get("chunk_overlap", 25))
        self.size_threshold = int(chunking.get("size_threshold", 3000000))

        # -------------------
        # LOESS
        # -------------------
        loess = self.config.get("LOESS", {})
        self.loess_nx = int(loess.get("loess_nx", 3))
        self.loess_ny = int(loess.get("loess_ny", 3))
        self.loess_overlap = int(loess.get("loess_overlap", 2))
        # -------------------
        # Params for txt files
        # -------------------
        params_section = self.config.get("Params", {})
        self.params = params_section.get("params", None)

    # ------------------------------
    # Public API
    # ------------------------------
    def merge(self):
        print("📂 Loading datasets...")
        ds1 = self._load_dataset(self.high_res, self.params)
        ds2 = self._load_dataset(self.low_res)
        print(f"✅ Loaded high-res: {self.high_res}")
        print(f"✅ Loaded low-res: {self.low_res}")

        print("🌍 Aligning CRS...")
        ds1, ds2 = self._align_crs(ds1, ds2)
        print("✅ CRS alignment done.")

        print("🔍 Identifying bathymetry variables...")
        z_ds1, lon_ds1, lat_ds1 = self._identify_data(ds1)
        z_ds2, lon_ds2, lat_ds2 = self._identify_data(ds2)
        print(f"High-res variable: {z_ds1}, Low-res variable: {z_ds2}")

        if self.coarsen_factor:
            print(f"🟦 Coarsening high-res grid by factor {self.coarsen_factor}...")
        ds1 = self._coarsen(ds1, lon_ds1, lat_ds1)

        if self.downscale_bounds:
            print(f"📏 Downscaling low-res grid to bounds {self.downscale_bounds}...")
        ds2 = self._downscale(ds2, lon_ds2, lat_ds2)

        print("🔢 Interpolating low-res to high-res coordinates...")
        resolution_lon = np.abs(np.diff(ds1[lon_ds1]).mean())
        resolution_lat = np.abs(np.diff(ds1[lat_ds1]).mean())

        # Build regular target grids as NumPy arrays
        new_lon = np.arange(
            start=ds2[lon_ds2].values.min(),
            stop=ds2[lon_ds2].values.max(),
            step=resolution_lon,
        )
        new_lat = np.arange(
            start=ds2[lat_ds2].values.min(),
            stop=ds2[lat_ds2].values.max(),
            step=resolution_lat,
        )

        # Create 2D grids for interpolation
        lon_grid, lat_grid = np.meshgrid(new_lon, new_lat)

        # ---------------- Low-res interpolation ----------------
        print("🔄 Low-res interpolation...")
        z2_interp = self.interpolate_large_grid(
            latitudes=lat_grid,
            longitudes=lon_grid,
            data_array=ds2[z_ds2],
            chunk_size=self.chunk_size,
            overlap=self.chunk_overlap,
            size_threshold=self.size_threshold,
            method="nearest",
        )
        print("✅ Low-res interpolation complete.")

        # ---------------- High-res interpolation ----------------
        print("🔄 High-res interpolation...")
        z1_interp = self.interpolate_large_grid(
            latitudes=lat_grid,
            longitudes=lon_grid,
            data_array=ds1[z_ds1],
            chunk_size=self.chunk_size,
            overlap=self.chunk_overlap,
            size_threshold=self.size_threshold,
            method="nearest",
        )
        print("✅ High-res interpolation complete.")

        print("🩹 Filling NaNs with buffer...")
        z_filled = self._fill_nans_buffer(z1_interp, z2_interp)
        print("✅ NaN filling complete.")

        print("✨ Applying LOESS to remaining NaNs...")
        z_loess = self._fill_nans_loess(z_filled, new_lon, new_lat)
        print("✅ LOESS complete.")

        print(f"🧩 Buffer smoothing ({self.buffer_width} cells)...")
        z_final = self._smooth_buffer(z_loess, z1_interp, self.buffer_width)
        print("✅ Buffer smoothing complete.")

        print("💾 Saving final NetCDF...")
        self._save_netcdf(z_final, new_lon, new_lat)
        print(f"🎉 Merge completed and saved to {self.output_file}")

        # Clean up
        del ds1, ds2, z1_interp, z2_interp, z_filled, z_loess, z_final
        gc.collect()

    # ------------------------------
    # Helper methods
    # ------------------------------
    def _load_dataset(self, path, params=None):
        if path.endswith(".txt") and params:
            ds = create_depth_grid_from_points(
                path,
                params["shapefile_path"],
                params["lat_bounds"],
                params["lon_bounds"],
                params["epsg_int"],
                params["grid_resolution"],
                params.get("output_file", None),
            )
        else:
            ds = xr.open_dataset(path)
            if path.endswith((".tiff", ".tif")):
                ds = ds.sel(band=1, drop=True)
        return ds

    def _align_crs(self, ds_high, ds_low):
        proj_high_res = ds_high.rio.crs if "spatial_ref" in ds_high.coords else None
        proj_low_res = ds_low.rio.crs if "spatial_ref" in ds_low.coords else None
        target_crs = CRS.from_user_input(self.target_epsg)

        def reproject(ds, source_crs):
            transformer = Transformer.from_crs(source_crs, target_crs, always_xy=True)
            x, y = transformer.transform(ds["lon"].values, ds["lat"].values)
            ds["lon"], ds["lat"] = x, y
            return ds

        # Both CRS exist
        if proj_high_res and proj_low_res:
            if proj_high_res != proj_low_res:
                ds_high = (
                    reproject(ds_high, proj_high_res)
                    if proj_high_res != target_crs
                    else ds_high
                )
                ds_low = (
                    reproject(ds_low, proj_low_res)
                    if proj_low_res != target_crs
                    else ds_low
                )

        # Handle missing CRS
        else:
            if proj_high_res is None and proj_low_res is None:
                print(
                    "⚠️ Warning: Both high and low resolution datasets lack a defined CRS."
                )
                print(f"➡️ Assuming both datasets are in CRS {self.target_epsg}.")
            elif proj_high_res is None:
                print("⚠️ Warning: High resolution dataset lacks a defined CRS.")
                print(
                    f"➡️ Assuming it matches the low resolution dataset CRS and is in {self.target_epsg}."
                )
            elif proj_low_res is None:
                print("⚠️ Warning: Low resolution dataset lacks a defined CRS.")
                print(
                    f"➡️ Assuming it matches the high resolution dataset CRS and is in {self.target_epsg}."
                )

        return ds_high, ds_low

    def _identify_data(self, ds):
        for var in ds.data_vars:
            if ds[var].ndim == 2 and ds[var].dtype.kind in {"f", "i"}:
                lon, lat = find_coords(ds)
                return var, lon, lat
        raise ValueError("No valid bathymetry variable found")

    def _coarsen(self, ds, lon_coord, lat_coord):
        if self.coarsen_factor:
            ds = ds.coarsen(
                {lat_coord: self.coarsen_factor, lon_coord: self.coarsen_factor},
                boundary="trim",
            ).mean()
        return ds

    def _downscale(self, ds, lon_coord, lat_coord):
        if self.downscale_bounds:
            lon_min, lon_max, lat_min, lat_max = self.downscale_bounds
            ds = ds.sel(
                {lat_coord: slice(lat_min, lat_max), lon_coord: slice(lon_min, lon_max)}
            )
        return ds

    # ------------------------------
    # Large grid interpolation
    # ------------------------------
    def interpolate_large_grid(
        self,
        *,
        latitudes: np.ndarray,
        longitudes: np.ndarray,
        data_array,  # xarray.DataArray
        chunk_size: int = None,
        overlap: int = None,
        size_threshold: int = None,
        method: str = "nearest",
    ) -> np.ndarray:
        """
        Interpolate a 2D grid from a structured xarray DataArray using chunking for large grids.
        Works with pyinterp xarray backend and handles broadcasting correctly.

        Parameters
        ----------
        latitudes : 2D np.ndarray
            Latitude coordinates of target grid (shape: n_lat, n_lon)
        longitudes : 2D np.ndarray
            Longitude coordinates of target grid (shape: n_lat, n_lon)
        data_array : xarray.DataArray
            Source bathymetry data with proper coords/dims
        chunk_size : int, optional
            Chunk size for large grids
        overlap : int, optional
            Overlap for chunking
        size_threshold : int, optional
            Max number of points for direct interpolation
        method : str
            Interpolation method ("nearest", "linear", etc.)

        Returns
        -------
        np.ndarray
            Interpolated 2D array matching latitudes/longitudes shape
        """
        import numpy as np
        import gc
        import pyinterp.backends.xarray as pyxr

        # Set defaults
        chunk_size = self.chunk_size if chunk_size is None else chunk_size
        overlap = self.chunk_overlap if overlap is None else overlap
        size_threshold = (
            self.size_threshold if size_threshold is None else size_threshold
        )

        grid_shape = latitudes.shape
        interpolated_result = np.full(grid_shape, np.nan)

        # Create pyinterp interpolator
        def grid_interpolator(coords: dict) -> np.ndarray:
            # coords["longitude"] and coords["latitude"] must have same length
            return pyxr.RegularGridInterpolator(data_array, geodetic=False)(
                {"x": coords["longitude"], "y": coords["latitude"]}, method=method
            )

        # Small grid: direct interpolation
        if grid_shape[0] * grid_shape[1] <= size_threshold:
            coords = {"longitude": longitudes.ravel(), "latitude": latitudes.ravel()}
            interpolated_result = grid_interpolator(coords).reshape(grid_shape)
            return interpolated_result

        # Large grid: chunked interpolation
        for row_start in range(0, grid_shape[0], chunk_size - overlap):
            for col_start in range(0, grid_shape[1], chunk_size - overlap):
                row_end = min(row_start + chunk_size, grid_shape[0])
                col_end = min(col_start + chunk_size, grid_shape[1])

                row_start_overlap = max(row_start - overlap, 0)
                col_start_overlap = max(col_start - overlap, 0)

                # Extract chunk coordinates and flatten
                lon_chunk = longitudes[
                    row_start_overlap:row_end, col_start_overlap:col_end
                ].ravel()
                lat_chunk = latitudes[
                    row_start_overlap:row_end, col_start_overlap:col_end
                ].ravel()
                coords_chunk = {"longitude": lon_chunk, "latitude": lat_chunk}

                interpolated_chunk = grid_interpolator(coords_chunk).reshape(
                    row_end - row_start_overlap, col_end - col_start_overlap
                )

                # Insert only the central (non-overlap) region
                row_central_start = row_start - row_start_overlap
                row_central_end = row_central_start + (row_end - row_start)
                col_central_start = col_start - col_start_overlap
                col_central_end = col_central_start + (col_end - col_start)

                interpolated_result[row_start:row_end, col_start:col_end] = (
                    interpolated_chunk[
                        row_central_start:row_central_end,
                        col_central_start:col_central_end,
                    ]
                )

                del lon_chunk, lat_chunk, coords_chunk, interpolated_chunk
                gc.collect()

        return interpolated_result

    # ------------------------------
    # NaN filling & buffer smoothing
    # ------------------------------
    def _fill_nans_buffer(self, z_high, z_low):
        buffer_widths = [10, 5, 3, 2]
        z_temp = z_high.copy()
        for w in buffer_widths:
            z_temp = self._nan_buffer_linear_pond(z_temp, z_low, w)
            gc.collect()
        return z_temp

    def _nan_buffer_linear_pond(self, blended_data, low_res_interp, buffer_width):
        mask_nan = np.isnan(blended_data) & ~np.isnan(low_res_interp)
        new_z = blended_data.copy()
        structure = np.ones((3, 3), dtype=bool)
        mask_eroded = binary_erosion(mask_nan, structure=structure)
        for _ in range(buffer_width - 1):
            mask_eroded = binary_erosion(mask_eroded, structure=structure)
        mask_dilated = binary_dilation(mask_eroded, structure=structure)
        mask_transition = mask_dilated & ~mask_eroded
        transition_dilated = binary_dilation(mask_transition, structure=np.ones((3, 3)))
        transition_borders = transition_dilated & ~mask_transition
        new_z[mask_eroded] = low_res_interp[mask_eroded]

        coords_transition = np.array(np.where(mask_transition)).T
        coords_borders = np.array(np.where(transition_borders)).T
        if len(coords_borders) > 0 and len(coords_transition) > 0:
            tree = cKDTree(coords_borders)
            distances, indices = tree.query(coords_transition)
            max_dist = np.max(distances) if np.max(distances) > 0 else 1.0
            for i, (x, y) in enumerate(coords_transition):
                bx, by = coords_borders[indices[i]]
                dist_to_border = distances[i]
                weight = 1 - (dist_to_border / max_dist)
                new_z[x, y] = (
                    weight * new_z[x, y] + (1 - weight) * low_res_interp[bx, by]
                )

        del (
            mask_nan,
            mask_eroded,
            mask_dilated,
            mask_transition,
            transition_dilated,
            transition_borders,
            coords_transition,
            coords_borders,
            tree,
        )
        gc.collect()
        return new_z

    def _fill_nans_loess(self, z, new_lon, new_lat):
        return interp.interp_loess(
            grid_lon=new_lon,
            grid_lat=new_lat,
            grid_values=z,
            nx=self.loess_nx,
            ny=self.loess_ny,
            chunk_size=self.chunk_size,
            overlap=self.loess_overlap,
            size_threshold=self.size_threshold,
        )

    def _smooth_buffer(self, z_filled, z_high, buffer_width):
        """
        Apply smoothing in the buffer zone around the high-resolution mask
        """
        mask_overlap = ~np.isnan(z_high)

        grid_shape = z_filled.shape
        mask_buffer = np.zeros(grid_shape, dtype=bool)

        # Get indices of high-res area
        true_indices = np.array(np.where(mask_overlap))
        top, bottom = true_indices[0].min(), true_indices[0].max()
        left, right = true_indices[1].min(), true_indices[1].max()

        # --- Helper functions ---
        def create_buffer_on_side(start_idx, end_idx, buffer_limit, side_name):
            """
            Exact logic from merge_smooth
            """
            if buffer_limit <= self.min_buffer_width:
                print(
                    f"⚠️ Warning: Not enough space for buffer on the {side_name} side. No smoothing applied."
                )
                return 0
            elif buffer_limit < buffer_width:
                print(
                    f"⚠️ Warning: The buffer on the {side_name} side has been reduced to {buffer_limit} cells."
                )
                return buffer_limit
            return buffer_width

        # Create buffers on each side
        buffer_top = create_buffer_on_side(top, bottom, top, "top")
        if buffer_top > 0:
            mask_buffer[top - buffer_top : top, left : right + 1] = True

        buffer_bottom = create_buffer_on_side(
            bottom, bottom + buffer_width, grid_shape[0] - bottom - 1, "bottom"
        )
        if buffer_bottom > 0:
            mask_buffer[bottom + 1 : bottom + 1 + buffer_bottom, left : right + 1] = (
                True
            )

        buffer_left = create_buffer_on_side(left, right, left, "left")
        if buffer_left > 0:
            mask_buffer[top : bottom + 1, left - buffer_left : left] = True

        buffer_right = create_buffer_on_side(
            right, right + buffer_width, grid_shape[1] - right - 1, "right"
        )
        if buffer_right > 0:
            mask_buffer[top : bottom + 1, right + 1 : right + 1 + buffer_right] = True

        # Include corners exactly as in merge_smooth
        def include_corners(mask_buffer, top, bottom, left, right, buffer_width):
            if top - buffer_width >= 0 and left - buffer_width >= 0:
                mask_buffer[top - buffer_width : top, left - buffer_width : left] = True
            if top - buffer_width >= 0 and right + buffer_width < grid_shape[1]:
                mask_buffer[
                    top - buffer_width : top, right + 1 : right + 1 + buffer_width
                ] = True
            if bottom + buffer_width < grid_shape[0] and left - buffer_width >= 0:
                mask_buffer[
                    bottom + 1 : bottom + 1 + buffer_width, left - buffer_width : left
                ] = True
            if (
                bottom + buffer_width < grid_shape[0]
                and right + buffer_width < grid_shape[1]
            ):
                mask_buffer[
                    bottom + 1 : bottom + 1 + buffer_width,
                    right + 1 : right + 1 + buffer_width,
                ] = True

        include_corners(mask_buffer, top, bottom, left, right, buffer_width)

        # Exclude overlap
        mask_buffer[mask_overlap] = False

        # --- Build borders ---
        dilated_mask_buffer = binary_dilation(mask_buffer)
        border_buffer_ext = dilated_mask_buffer & ~mask_buffer & ~mask_overlap
        border_buffer_inner = mask_overlap & dilated_mask_buffer

        coords_border_inner = np.array(np.where(border_buffer_inner)).T
        coords_border_outer = np.array(np.where(border_buffer_ext)).T
        coords_buffer = np.array(np.where(mask_buffer)).T

        values_inner = z_filled[border_buffer_inner]
        values_outer = z_filled[border_buffer_ext]

        tree_inner = cKDTree(coords_border_inner)
        tree_outer = cKDTree(coords_border_outer)

        interpolated_values = np.zeros(len(coords_buffer))

        for i, coord in enumerate(coords_buffer):
            dist_inner, idx_inner = tree_inner.query(coord)
            dist_outer, idx_outer = tree_outer.query(coord)
            value_inner = values_inner[idx_inner]
            value_outer = values_outer[idx_outer]

            total_dist = dist_inner + dist_outer
            if total_dist == 0:
                interpolated_values[i] = np.nan
            else:
                weight_inner = dist_outer / total_dist
                weight_outer = dist_inner / total_dist
                interpolated_values[i] = (
                    weight_inner * value_inner + weight_outer * value_outer
                )

        z_filled[mask_buffer] = interpolated_values

        # Clean up memory
        del (
            mask_overlap,
            mask_buffer,
            dilated_mask_buffer,
            border_buffer_ext,
            border_buffer_inner,
        )
        del (
            coords_border_inner,
            coords_border_outer,
            coords_buffer,
            values_inner,
            values_outer,
        )
        del tree_inner, tree_outer, interpolated_values
        gc.collect()

        return z_filled

    # ------------------------------
    # Save NetCDF
    # ------------------------------
    def _save_netcdf(self, z, lon, lat):
        try:
            topo_type = lookvar("Topo", self.topo_key)
        except:
            topo_type = {"lon": "lon", "lat": "lat", "topo": "topo", "zaxis": "up"}

        ds_interpolated = xr.DataArray(
            z.astype("float32"),
            coords={topo_type["lat"]: lat, topo_type["lon"]: lon},
            dims=[topo_type["lat"], topo_type["lon"]],
        ).chunk({topo_type["lat"]: 100, topo_type["lon"]: 100})

        ds_to_save = xr.Dataset({topo_type["topo"]: ds_interpolated})
        epsg_int = int(self.target_epsg.split(":")[1])
        crs = CRS.from_epsg(epsg_int)
        ds_to_save.attrs["crs"] = crs.to_proj4()
        ds_to_save.to_netcdf(
            self.output_file,
            encoding={
                topo_type["topo"]: {"chunksizes": (100, 100), "dtype": "float32"}
            },
        )

        del ds_interpolated, ds_to_save, crs
        gc.collect()
