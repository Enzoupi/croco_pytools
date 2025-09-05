__author__ = "Thibault Delahaye"
__email__ = "thibault.delahaye@ird.fr"
__date__ = "2024-10"
__license__ = "GPL3"

# --- Dependencies ---------------------------------------------------------
import os
import sys
import numpy as np
import xarray as xr
from scipy.ndimage import binary_erosion, binary_dilation
from scipy.spatial import cKDTree
import pyinterp
import pyinterp.backends.xarray

# Module that handles the filling of undefined values.
import pyinterp.fill
import gc

# Configure import paths
sys.path.extend(["./../Readers/"])
from pyproj import Transformer, CRS

# import Readers.topo_reader as topo_reader


# Dependencies for interpolatig .txt file
import pandas as pd
import geopandas as gpd
import matplotlib.tri as tri
from itertools import product
import regionmask


# /!\ The dependencies used for r.mblend method (2nd function) are imported inside the function

# --- Functions ---------------------------------------------------------

# ================================================
# FUNCTION FOR CREATING BATHY GRID WITH .TXT FILE
# ================================================


def create_depth_grid_from_points(
    data_file_path,
    shapefile_path,
    lat_bounds,
    lon_bounds,
    epsg_int,
    grid_resolution,
    output_file=None,
):
    """
    Create a 2D grid of interpolated depth values from depth data points and geographical boundaries specified by a shapefile.

    This function reads depth data from a specified text file, filters it based on provided latitude and longitude bounds,
    and performs cubic triangulation interpolation to generate a grid. The function also masks the grid to exclude areas
    not covered by specified geographical boundaries.

    Parameters:
    - data_file_path (str): Path to the text file containing depth data in three columns (latitude, longitude, depth).
    - shapefile_path (str): Path to the shapefile containing the geographical boundaries to mask the grid.
    - lat_bounds (list): A list containing the minimum and maximum latitude [min_lat, max_lat].
    - lon_bounds (list): A list containing the minimum and maximum longitude [min_lon, max_lon].
    - epsg_int (int): EPSG code for the coordinate reference system (CRS) of the depth data.
    - grid_resolution (float): Desired resolution for the interpolated grid, expressed in the units of the EPSG.
    - output_file (str, optional): Path to save the output NetCDF file containing the depth grid.

    Returns:
    - xarray.Dataset: A dataset containing the interpolated depth grid with dimensions of latitude and longitude.
                      If `output_file` is specified, the dataset is also saved to a NetCDF file.

    Raises:
    - ValueError: If the shapefile's CRS is not defined or if no depth data falls within the specified bounds.
    """

    # ──────────────────────────────────────────────────────────
    # ▶ SECTION 1: Reading bathy text file + filtering◀
    # ──────────────────────────────────────────────────────────

    print("🗃️ Reading depth data from the text file...")

    # Read the data from the text file (no header)
    df = pd.read_csv(
        data_file_path, sep="\s+", header=None, names=["lat", "lon", "depth"]
    )

    # Remove duplicates and sort the data
    df = df.drop_duplicates().sort_values(by=["lat", "lon"])

    print("🔍 Filtering data within specified bounds...")
    # Filter data within the specified latitude and longitude bounds
    filtered_data = df[
        (df["lat"] >= lat_bounds[0])
        & (df["lat"] <= lat_bounds[1])
        & (df["lon"] >= lon_bounds[0])
        & (df["lon"] <= lon_bounds[1])
    ]

    # Extract longitude, latitude, and depth from the filtered data
    lon = filtered_data["lon"].values
    lat = filtered_data["lat"].values
    depth = filtered_data["depth"].values

    # ──────────────────────────────────────────────────────────
    # ▶ SECTION 2: Shapefile data local extraction◀
    # ──────────────────────────────────────────────────────────

    print("📜 Reading the shapefile...")
    # Load shapefile metadata to get its CRS (loading only one row to retrieve CRS)
    try:
        shapefile_meta = gpd.read_file(shapefile_path, rows=1)
        shapefile_crs = shapefile_meta.crs

        # Check if the shapefile has a defined CRS
        if shapefile_crs is None:
            raise ValueError("❌ No CRS found in the shapefile")

        # Reproject lon_bounds and lat_bounds to the shapefile's CRS (epsg_int -> shapefile CRS)
        transformer = Transformer.from_crs(
            f"EPSG:{epsg_int}", shapefile_crs, always_xy=True
        )
        min_lon, min_lat = transformer.transform(lon_bounds[0], lat_bounds[0])
        max_lon, max_lat = transformer.transform(lon_bounds[1], lat_bounds[1])

    except Exception as e:
        # In case the shoreline file is .json/kml ... and not a shapefile
        print(f"⚠️ The shoreline file seems to not be a shapefile: {e}")
        print(
            "Assuming the shoreline file is in the same reference system as the bathymetry..."
        )

    # Use the reprojected bounding box to load only the necessary data
    gdf = gpd.read_file(shapefile_path, bbox=(min_lon, min_lat, max_lon, max_lat))

    # ───────────────────────────────────────────────────────────
    # ▶ SECTION 3: Shapefile CRS conversion to match bathy's one◀
    # ───────────────────────────────────────────────────────────

    # Check and ensure that the CRS of the shapefile is defined
    if gdf.crs is None:
        print("❌ Error: Shapefile CRS is not defined.")
        return None

    # If the CRS of the shapefile and the text data are different, we need to reproject the shapefile
    if gdf.crs.to_epsg() != epsg_int:
        print("🔄 Reprojecting shapefile to match text data EPSG...")
        gdf = gdf.to_crs(
            epsg=epsg_int
        )  # Reproject the shapefile to match text data EPSG

    # Filter the shapefile to keep only geometries within the specified bounds
    # gdf = gdf.cx[lon_bounds[0]:lon_bounds[1], lat_bounds[0]:lat_bounds[1]]

    # ──────────────────────────────────────────────────────────────────
    # ▶ SECTION 4: Output grid creation + interpolation of bathy points◀
    # ──────────────────────────────────────────────────────────────────

    print("📏 Defining grid for interpolation...")
    # Define the grid for interpolation using the specified resolution in degrees
    num_points_lon = int((lon_bounds[1] - lon_bounds[0]) / grid_resolution)
    num_points_lat = int((lat_bounds[1] - lat_bounds[0]) / grid_resolution)
    grid_lon, grid_lat = np.mgrid[
        lon_bounds[0] : lon_bounds[1] : num_points_lon * 1j,
        lat_bounds[0] : lat_bounds[1] : num_points_lat * 1j,
    ]

    print("⚙️ Performing interpolation using cubic triangulation...")
    # Interpolation using Matplotlib's Triangulation
    triang = tri.Triangulation(lon, lat)
    grid_depth = tri.CubicTriInterpolator(triang, depth)(grid_lon, grid_lat)

    # ──────────────────────────────────────────────────────────────
    # ▶ SECTION 5: Erasing terrestrial zones from interpolated data◀
    # ──────────────────────────────────────────────────────────────

    print("🏝️ Creating mask for grid points covering terrestrial areas...")
    # Create a mask for the grid points based on the polygons in the shapefile
    mask = np.zeros_like(grid_depth, dtype=bool)

    ### OLD WAY TO DETRMINE COORDS INSIDE POLYGONS ##################################################################################
    # Extract x and y coordinates from the grid
    # grid_lon_flat = grid_lon.ravel()
    # grid_lat_flat = grid_lat.ravel()

    # Apply vectorized contains for each polygon in the GeoDataFrame
    # for poly in gdf.geometry:
    #    mask |= vectorized.contains(poly, grid_lon_flat, grid_lat_flat).reshape(grid_depth.shape)
    #################################################################################################################################

    ny, nx = grid_lon.shape
    mask = np.zeros_like(
        grid_lon, dtype=bool
    )  # Initialize the mask as a boolean array with the same shape as grid_lon
    n2max = 50000  # Maximum number of points per chunk

    # Determine if the data should be processed in chunks based on the size of gdf
    if gdf.shape[0] > 3000:
        # Calculate the number of chunks based on the grid size and the maximum number of points per chunk
        nchunk = int(np.max([np.sqrt((ny) * (nx) / n2max), 1]))  # At least 1 chunk
    else:
        nchunk = 1  # No chunking if gdf is small

    # If chunking is applied, print the chunk format
    if nchunk > 1:
        print(f"Chunk format (y,x):({nchunk},{nchunk})")

    # Loop over the chunks in both x and y directions
    for i, j in product(list(range(nchunk)), list(range(nchunk))):
        if nchunk > 1:
            print(f"🧩 Processing chunk ({i+1}/{nchunk}, {j+1}/{nchunk})")

        # Overlap between chunks to avoid edge effects
        dx1 = 2
        dx2 = 2
        dy1 = 2
        dy2 = 2
        if i == 0:
            dx1 = 0  # No overlap on the left-most chunk
        if i == nchunk - 1:
            dx2 = 0  # No overlap on the right-most chunk
        if j == 0:
            dy1 = 0  # No overlap on the top-most chunk
        if j == nchunk - 1:
            dy2 = 0  # No overlap on the bottom-most chunk

        # Define the indices for the current chunk in the x and y dimensions
        nx1i = int(i * (nx) / nchunk - 2 * dx1)  # Start index in x
        nx2i = int((i + 1) * (nx) / nchunk + 2 * dx2)  # End index in x
        ny1i = int(j * (ny) / nchunk - 2 * dy1)  # Start index in y
        ny2i = int((j + 1) * (ny) / nchunk + 2 * dy2)  # End index in y

        # Find the geographic boundaries of the current chunk in lon/lat
        llcrnrlon = np.nanmin(
            grid_lon[ny1i:ny2i, nx1i:nx2i]
        )  # Lower-left corner longitude
        urcrnrlon = np.nanmax(
            grid_lon[ny1i:ny2i, nx1i:nx2i]
        )  # Upper-right corner longitude
        llcrnrlat = np.nanmin(
            grid_lat[ny1i:ny2i, nx1i:nx2i]
        )  # Lower-left corner latitude
        urcrnrlat = np.nanmax(
            grid_lat[ny1i:ny2i, nx1i:nx2i]
        )  # Upper-right corner latitude

        # Clip the geodataframe to the chunk bounding box
        gs = gdf.clip((llcrnrlon, llcrnrlat, urcrnrlon, urcrnrlat))

        try:  # Try to apply region masking if polygons exist in the chunk
            # Create a mask for the chunk using regionmask and the grid coordinates (lon/lat)
            rmask = regionmask.mask_geopandas(
                gs.geometry,
                grid_lon[ny1i:ny2i, nx1i:nx2i],
                grid_lat[ny1i:ny2i, nx1i:nx2i],
            )

            # Update the main mask: set areas where regionmask is NaN to 1 (i.e., inside polygons)
            mask[ny1i + dy1 : ny2i - dy2, nx1i + dx1 : nx2i - dx2][
                np.isnan(rmask[dy1 : ny2i - ny1i - dy2, dx1 : nx2i - nx1i - dx2])
            ] = 1

            print(f"✅ Chunk ({i+1}/{nchunk}, {j+1}/{nchunk}) processed successfully!")

        except:  # If there are no polygons in the chunk, set the mask to 1 (marking the whole chunk)
            print(f"ℹ️ No polygons found in chunk ({i+1}/{nchunk}, {j+1}/{nchunk})")
            mask[ny1i + dy1 : ny2i - dy2, nx1i + dx1 : nx2i - dx2] = 1
            continue  # Continue to the next chunk

    # Apply the mask to set depths inside polygons to NaN
    grid_depth_masked = np.where(mask == False, np.nan, grid_depth)

    # ──────────────────────────────────────────────────────────
    # ▶ SECTION 6: Dataset creation for export◀
    # ──────────────────────────────────────────────────────────
    print("Shape of grid_depth_masked:", grid_depth_masked.shape)
    print("Length of grid_lon:", len(grid_lon[:, 0]))
    print("Length of grid_lat:", len(grid_lat[0, :]))
    # ds = xr.Dataset({"depth": (["lon", "lat"], grid_depth_masked)}, coords={"lon": (["lon"], grid_lon[:, 0]), "lat": (["lat"], grid_lat[0, :])})
    ds = xr.Dataset(
        {"depth": (["lat", "lon"], np.transpose(grid_depth_masked))},
        coords={"lon": (["lon"], grid_lon[:, 0]), "lat": (["lat"], grid_lat[0, :])},
    )

    # Add spatial reference attribute (optional)
    # ds.rio.write_crs(CRS.from_epsg(epsg_int), inplace=True)
    crs = CRS.from_epsg(epsg_int)
    ds.attrs["crs"] = crs.to_wkt()

    print("✅ Depth grid created successfully from textfile!")

    # ──────────────────────────────────────────────────────────
    # ▶ SECTION 7: Optionnal saving◀
    # ──────────────────────────────────────────────────────────

    # Save the grid_depth to a NetCDF file if output_file is specified
    if output_file:
        print("💾 Saving the depth grid to NetCDF file...")
        ds.to_netcdf(output_file)
        print("✅ Depth grid saved successfully!")

    return ds


# ================================================
# FUNCTION FOR FINDING COORDINATES'NAMES (NETCDF)
# ================================================


def find_coords(ds):
    """
    Find the coordinate names for longitude and latitude in the given dataset (ds).

    It checks if common variations of longitude and latitude ('lon', 'lat', 'longitude',
    'latitude', 'x', 'y', etc.) are contained in the coordinate names, even if they have
    additional characters (e.g., 'longitude025').

    Parameters:
    ds (xarray.Dataset): The dataset in which to find longitude and latitude coordinates.

    Returns:
    lon_coord, lat_coord (str, str): The names of the longitude and latitude coordinates.
    """
    possible_lon_names = {"lon", "longitude", "x"}
    possible_lat_names = {"lat", "latitude", "y"}

    lon_coord = None
    lat_coord = None

    # Loop through the coordinates and check for known substrings of longitude and latitude names
    for coord_name in ds.coords:
        coord_lower = (
            coord_name.lower()
        )  # Convert the coordinate name to lowercase for comparison

        # Check if any known longitude or latitude substrings are contained in the coordinate name
        if any(lon in coord_lower for lon in possible_lon_names):
            lon_coord = coord_name
        if any(lat in coord_lower for lat in possible_lat_names):
            lat_coord = coord_name

        # If both lon and lat are found, no need to continue
        if lon_coord and lat_coord:
            break

    # Final fallback: if no match found, raise an error
    if lon_coord is None or lat_coord is None:
        raise ValueError(
            "❌ Could not find valid longitude/latitude coordinates in the dataset."
        )

    return lon_coord, lat_coord


# ============================================================================================================


# # ================================================
# # FUNCTION FOR MERGING SEVERAL FILES AT ONCE
# # ================================================


# def merge_multiple_grids(grid_files, buffer_width, final_output_file, coarsen_factors):
#     """
#     Merge multiple grids from finest to coarsest resolution.

#     Parameters:
#     ----------
#     - grid_files : List of strings representing paths to grid files sorted from finest to coarsest resolution.
#     - buffer_width : (int) The width of the buffer to be applied around the high resolution grid.
#     - final_output_file : (str) The path to the final output NetCDF file where the processed grid will be saved.
#     - coarsen_factors : List of integers for coarsening the resolution at each iteration. coarsen_factors = [None, 2] -> length= len(grid_files)-1 = Num of merging

#     Returns:
#     -------
#     None
#     """

#     # Initialize with the first high resolution grid (the finest)
#     current_high_res = grid_files[0]  # Start with the finest resolution grid

#     # Iterate over the low resolution grids
#     for i in range(1, len(grid_files)):
#         low_res = grid_files[i]  # Get the next coarser resolution grid
#         print(f"\n=== Iteration {i} ===")
#         print(
#             f"Merging grids: High resolution: {current_high_res}, Low resolution: {low_res}"
#         )

#         # Create a temporary file for the merged output
#         with tempfile.NamedTemporaryFile(delete=False, suffix=".nc") as temp_output:
#             temp_output_file = temp_output.name

#         # Call the merge_smooth function to merge the current high res with the low res
#         merge_smooth(
#             current_high_res,
#             low_res,
#             buffer_width,
#             temp_output_file,
#             coarsen_factor=coarsen_factors[i - 1],
#         )

#         # Update current_high_res to the path of the temporary output file for the next iteration
#         current_high_res = temp_output_file  # Set the path of the temporary file

#     # Final save to the specified output file
#     merge_smooth(
#         current_high_res,
#         low_res,
#         buffer_width,
#         final_output_file,
#         coarsen_factor=coarsen_factors[-1],
#     )
#     print("Merging of grids completed and saved to:", final_output_file)

#     # Cleanup: remove temporary files (if needed)
#     for i in range(1, len(grid_files)):
#         try:
#             os.remove(temp_output_file)  # Remove each temporary file after use
#         except OSError as e:
#             print(f"Error deleting temporary file {temp_output_file}: {e}")


# # -------------------------------------------------------------------------------------
# # -------------------------------------------------------------------------------------
# # -------------------------------------------------------------------------------------

# # =====================================================================
# # FUNCTION FOR MERGING IRREGULAR GRID WITH REGULAR ONE- KRINGING METHOD
# # =====================================================================


# def kring_merging(
#     high_res,
#     low_res,
#     output_file,
#     shapefile_path,
#     n_neighbors,
#     lat_bounds,
#     lon_bounds,
#     target_epsg="EPSG:4326",
# ):
#     """
#     Merge high-resolution and low-resolution bathymetric data using a kriging interpolation method,
#     while masking terrestrial areas based on a given shapefile.

#     /!\ HIGH and LOW resolultion bathy files have to be georeferenced in the same SCR/ESPG defines by 'target_epsg'

#     Parameters:
#     -----------
#     high_res : str
#         Path to the text file containing high-resolution bathymetric data (lat, lon, depth) without a header.

#     low_res : str
#         Path to the NetCDF or TIFF file containing low-resolution bathymetric data.

#     output_file : str
#         Path to the output NetCDF file where the merged bathymetric data will be saved.

#     shapefile_path : str
#         Path to the shapefile used to mask terrestrial areas. The shapefile should contain polygons representing land.

#     n_neighbors : int
#         The number of neighbors to consider during kriging interpolation.

#     target_epsg : str, optional
#         Target EPSG code for coordinate transformation (default is 'EPSG:4326').

#     lat_bounds : tuple of float
#         Latitude bounds for filtering the high-resolution data in the format (lat_min, lat_max).

#     lon_bounds : tuple of float
#         Longitude bounds for filtering the high-resolution data in the format (lon_min, lon_max).

#     Returns:
#     --------
#     None
#         The function saves the merged bathymetric data to the specified output file and prints status messages
#         throughout the process to provide feedback on the steps being executed.

#     Notes:
#     ------
#     - The function reads and filters high-resolution bathymetric data, reads a shapefile for land masking,
#       and performs kriging interpolation on the low-resolution data to fill in gaps.
#     - The resulting grid will have the same resolution as the low-resolution data and will exclude values
#       corresponding to terrestrial areas.
#     - The function handles large datasets in chunks to optimize memory usage during processing.

#     Raises:
#     -------
#     ValueError
#         If the specified low-resolution file format is not supported or if the shapefile does not have a defined CRS.
#     Exception
#         If an error occurs during data processing or reading files.
#     """

#     lat_min, lat_max = lat_bounds
#     lon_min, lon_max = lon_bounds
#     netcdf_file = low_res

#     # ──────────────────────────────────────────────────────────
#     # ▶ SECTION 1: Reading bathy text file + filtering◀
#     # ──────────────────────────────────────────────────────────

#     print("🗃️ Reading depth data from the text file...")

#     # Read the data from the text file (no header)
#     # df = pd.read_csv(high_res, sep="\s+", header=None, names=["lat", "lon", "depth"])
#     try:
#         # Essayer avec un séparateur d'espace
#         df = pd.read_csv(
#             high_res, sep="\s+", header=None, names=["lat", "lon", "depth"]
#         )
#         print("🎯 Fichier lu avec succès (séparateur espace)")
#     except pd.errors.ParserError:
#         # Si une erreur de parsing survient, essayer avec une virgule comme séparateur
#         df = pd.read_csv(high_res, sep=",", header=None, names=["lat", "lon", "depth"])
#         print("🎯 Fichier lu avec succès (séparateur virgule)")

#     # Force coversion to flaot type
#     df["lat"] = pd.to_numeric(df["lat"], errors="coerce")
#     df["lon"] = pd.to_numeric(df["lon"], errors="coerce")
#     df["depth"] = pd.to_numeric(df["depth"], errors="coerce")

#     # Remove duplicates and sort the data
#     df = df.drop_duplicates().sort_values(by=["lat", "lon"])

#     print("🔍 Filtering data within specified bounds...")
#     # Filter data within the specified latitude and longitude bounds
#     filtered_data = df[
#         (df["lat"] >= lat_bounds[0])
#         & (df["lat"] <= lat_bounds[1])
#         & (df["lon"] >= lon_bounds[0])
#         & (df["lon"] <= lon_bounds[1])
#     ]

#     # Extract longitude, latitude, and depth from the filtered data
#     lon = filtered_data["lon"].values
#     lat = filtered_data["lat"].values
#     depth = filtered_data["depth"].values

#     # ──────────────────────────────────────────────────────────
#     # ▶ SECTION 2: Shapefile data local extraction◀
#     # ──────────────────────────────────────────────────────────

#     print("📜 Reading the shapefile...")
#     # Load shapefile metadata to get its CRS (loading only one row to retrieve CRS)
#     try:
#         shapefile_meta = gpd.read_file(shapefile_path, rows=1)
#         shapefile_crs = shapefile_meta.crs

#         # Check if the shapefile has a defined CRS
#         if shapefile_crs is None:
#             raise ValueError("❌ No CRS found in the shapefile")

#         # Reproject lon_bounds and lat_bounds to the shapefile's CRS (epsg_int -> shapefile CRS)
#         epsg_int = int(target_epsg.split(":")[1])
#         transformer = Transformer.from_crs(
#             f"EPSG:{epsg_int}", shapefile_crs, always_xy=True
#         )
#         min_lon, min_lat = transformer.transform(lon_bounds[0], lat_bounds[0])
#         max_lon, max_lat = transformer.transform(lon_bounds[1], lat_bounds[1])

#     except Exception as e:
#         # In case the shoreline file is .json/kml ... and not a shapefile
#         print(f"⚠️ The shoreline file seems to not be a shapefile: {e}")
#         print(
#             "Assuming the shoreline file is in the same reference system as the bathymetry..."
#         )
#         min_lon, min_lat = lat_bounds
#         max_lon, max_lat = lon_bounds

#     # Use the reprojected bounding box to load only the necessary data
#     gdf = gpd.read_file(shapefile_path, bbox=(min_lon, min_lat, max_lon, max_lat))

#     # ───────────────────────────────────────────────────────────
#     # ▶ SECTION 3: Shapefile CRS conversion to match bathy's one◀
#     # ───────────────────────────────────────────────────────────

#     # Check and ensure that the CRS of the shapefile is defined
#     if gdf.crs is None:
#         print("❌ Error: Shapefile CRS is not defined.")

#     # If the CRS of the shapefile and the text data are different, we need to reproject the shapefile
#     if gdf.crs.to_epsg() != epsg_int:
#         print("🔄 Reprojecting shapefile to match text data EPSG...")
#         gdf = gdf.to_crs(
#             epsg=epsg_int
#         )  # Reproject the shapefile to match text data EPSG

#     # ────────────────────────────────────────────────────────────────
#     # ▶ SECTION 4: Interpolation with kringing method over empty mesh◀
#     # ────────────────────────────────────────────────────────────────

#     # Ensure the file is in a valid format
#     if not netcdf_file.endswith((".nc", ".tiff", ".tif")):
#         raise ValueError("Invalid file format. Supported formats are NetCDF and TIFF.")

#     try:
#         # Open a NetCDF/TIFF file
#         ds_netcdf = xr.open_dataset(netcdf_file)
#         print(f"Processing file: {netcdf_file}...")

#         # If it's a TIFF, remove the 'band' dimension
#         if netcdf_file.endswith(".tiff") or netcdf_file.endswith(".tif"):
#             ds_netcdf = ds_netcdf.sel(band=1, drop=True)

#         # Get the coordinate names
#         net_x, net_y = find_coords(ds_netcdf)

#         # Get the variable name for z/depth/topo
#         for var_name in ds_netcdf.data_vars:
#             var_data = ds_netcdf[var_name]
#             # Check if the variable is 2D and contains numerical values
#             if var_data.ndim == 2 and var_data.dtype.kind in {"f", "i"}:
#                 net_z = var_name
#                 break

#         # Keep only the relevant data
#         # subset = ds_netcdf.sel(
#         # y=slice(lat_bounds[0], lat_bounds[1]), x=slice(lon_bounds[0], lon_bounds[1])
#         # )
#         subset = ds_netcdf.where(
#             (ds_netcdf["y"] >= lat_bounds[0])
#             & (ds_netcdf["y"] <= lat_bounds[1])
#             & (ds_netcdf["x"] >= lon_bounds[0])
#             & (ds_netcdf["x"] <= lon_bounds[1]),
#             drop=False,  # Cela permet de ne pas supprimer les dimensions vides
#         )

#         # Extract longitude, latitude, and depth variables
#         lons_subset = subset[net_x].values
#         lats_subset = subset[net_y].values
#         depths_subset = subset[net_z].values

#         # Creating the future grid using netcdf meshing for future comparisons
#         X, Y = np.meshgrid(subset[net_x].values, subset[net_y].values)

#         # Flatten the matrices into columns
#         X_flat = X.ravel()
#         Y_flat = Y.ravel()
#         depth_flat = depths_subset.ravel()

#         # Create a DataFrame with coordinates and depth
#         df_subset = pd.DataFrame({"x": X_flat, "y": Y_flat, "depth": depth_flat})

#         # Combine all DataFrames with df
#         df_total = pd.concat([df, df_subset], ignore_index=True)
#         df_total = df_total.dropna(subset=["x", "y"])

#         # Extract longitude, latitude, and depth from the filtered data
#         lon_total = df_total["x"].values
#         lat_total = df_total["y"].values
#         depth_total = df_total["depth"].values

#         mesh = pyinterp.RTree()
#         mesh.packing(np.vstack((lon_total, lat_total)).T, depth_total)

#         kriging, neighbors = mesh.universal_kriging(
#             np.vstack((X_flat, Y_flat)).T,
#             within=True,  # Extrapolation is forbidden
#             k=n_neighbors,
#             covariance="exponential",  # 'matern_12', #alpha=100_000,
#             num_threads=0,
#         )
#         kriging = kriging.reshape(X.shape)
#         grid_depth = kriging

#     except Exception as e:
#         print(f"Error processing file {netcdf_file}: {e}")

#     # ──────────────────────────────────────────────────────────────
#     # ▶ SECTION 5: Erasing terrestrial zones from interpolated data◀
#     # ──────────────────────────────────────────────────────────────

#     print("🏝 Creating mask for grid points covering terrestrial areas...")

#     # Create a mask for the grid points based on the polygons in the shapefile
#     mask = np.zeros_like(grid_depth, dtype=bool)
#     ny, nx = X.shape
#     mask = np.zeros_like(
#         X, dtype=bool
#     )  # Initialize the mask as a boolean array with the same shape as grid_lon
#     n2max = 50000  # Maximum number of points per chunk

#     # Determine if the data should be processed in chunks based on the size of gdf
#     if gdf.shape[0] > 3000:
#         # Calculate the number of chunks based on the grid size and the maximum number of points per chunk
#         nchunk = int(np.max([np.sqrt((ny) * (nx) / n2max), 1]))  # At least 1 chunk
#     else:
#         nchunk = 1  # No chunking if gdf is small

#     # If chunking is applied, print the chunk format
#     if nchunk > 1:
#         print(f"Chunk format (y,x):({nchunk},{nchunk})")

#     # Loop over the chunks in both x and y directions
#     for i, j in product(list(range(nchunk)), list(range(nchunk))):
#         if nchunk > 1:
#             print(f"🧩 Processing chunk ({i+1}/{nchunk}, {j+1}/{nchunk})")

#         # Overlap between chunks to avoid edge effects
#         dx1 = 2
#         dx2 = 2
#         dy1 = 2
#         dy2 = 2
#         if i == 0:
#             dx1 = 0  # No overlap on the left-most chunk
#         if i == nchunk - 1:
#             dx2 = 0  # No overlap on the right-most chunk
#         if j == 0:
#             dy1 = 0  # No overlap on the top-most chunk
#         if j == nchunk - 1:
#             dy2 = 0  # No overlap on the bottom-most chunk

#         # Define the indices for the current chunk in the x and y dimensions
#         nx1i = int(i * (nx) / nchunk - 2 * dx1)  # Start index in x
#         nx2i = int((i + 1) * (nx) / nchunk + 2 * dx2)  # End index in x
#         ny1i = int(j * (ny) / nchunk - 2 * dy1)  # Start index in y
#         ny2i = int((j + 1) * (ny) / nchunk + 2 * dy2)  # End index in y

#         # Find the geographic boundaries of the current chunk in lon/lat
#         llcrnrlon = np.nanmin(X[ny1i:ny2i, nx1i:nx2i])  # Lower-left corner longitude
#         urcrnrlon = np.nanmax(X[ny1i:ny2i, nx1i:nx2i])  # Upper-right corner longitude
#         llcrnrlat = np.nanmin(Y[ny1i:ny2i, nx1i:nx2i])  # Lower-left corner latitude
#         urcrnrlat = np.nanmax(Y[ny1i:ny2i, nx1i:nx2i])  # Upper-right corner latitude

#         # Clip the geodataframe to the chunk bounding box
#         gs = gdf.clip((llcrnrlon, llcrnrlat, urcrnrlon, urcrnrlat))

#         try:  # Try to apply region masking if polygons exist in the chunk
#             # Create a mask for the chunk using regionmask and the grid coordinates (lon/lat)
#             rmask = regionmask.mask_geopandas(
#                 gs.geometry,
#                 X[ny1i:ny2i, nx1i:nx2i],
#                 Y[ny1i:ny2i, nx1i:nx2i],
#             )

#             # Update the main mask: set areas where regionmask is NaN to 1 (i.e., inside polygons)
#             mask[ny1i + dy1 : ny2i - dy2, nx1i + dx1 : nx2i - dx2][
#                 np.isnan(rmask[dy1 : ny2i - ny1i - dy2, dx1 : nx2i - nx1i - dx2])
#             ] = 1

#             print(f"✅ Chunk ({i+1}/{nchunk}, {j+1}/{nchunk}) processed successfully!")

#         except:  # If there are no polygons in the chunk, set the mask to 1 (marking the whole chunk)
#             print(f"ℹ️ No polygons found in chunk ({i+1}/{nchunk}, {j+1}/{nchunk})")
#             mask[ny1i + dy1 : ny2i - dy2, nx1i + dx1 : nx2i - dx2] = 1
#             continue  # Continue to the next chunk

#     # Apply the mask to set depths inside polygons to NaN
#     grid_depth_masked = np.where(mask == False, np.nan, grid_depth)

#     # ──────────────────────────────────────────────────────────
#     # ▶ SECTION 6: Dataset creation for export◀
#     # ──────────────────────────────────────────────────────────

#     ds = xr.Dataset(
#         {"depth": (["lon", "lat"], np.transpose(grid_depth_masked))},
#         coords={"lon": (["lon"], X[0, :]), "lat": (["lat"], Y[:, 0])},
#     )

#     print("✅ Depth grid created successfully from textfile!")

#     print("💾 Saving the depth grid to NetCDF file...")
#     ds.to_netcdf(output_file)
#     print("✅ Depth grid saved successfully!")

# # -------------------------------------------------------------------------------------
# # -------------------------------------------------------------------------------------
# # -------------------------------------------------------------------------------------

# # =========================================
# # FUNCTION FOR R.MBLENDMETHOD (GRASS TOOLS)
# # =========================================


# def mblend_smoothing(high_res, low_res, far_edge, output_file, gisbase, EPSG_num):
#     """
#     Python command lines for creating a temporary grass dataset and running r.mblend addon over high/low resolution grids
#     More info: "https://grass.osgeo.org/grass84/manuals/addons/r.mblend.html"

#     Mblend: DEM merging method proposed by Leitão et al. (2016). It deals with cases where a study area is only partially covered by a high resolution DEM,
#     with a coarser DEM available for the remainder (as in the case shown below). r.mblend merges the two DEMs, producing a smooth transition from the high resolution DEM to the
#     low resolution DEM.

#     Parameters:
#     ----------
#     high_res (str): Path to the high resolution topography file.
#     low_res (str): Path to the low resolution topography file.
#     output_file (str): Path to the output NetCDF file.
#     gisbas (str): Path to the GRASS GIS installation. ex: "/usr/lib/grass78"
#     EPSG_num (str): EPSG (referential) number where grid will be projected. ex:'EPSG:4326'
#     far_edge (int): Percentage of distance to high resolution raster used to determine far edge. Number between 0 and 100.
#                     When the blending occurs along a single edge a number closer to 100 tends to produce more even results. With more blending edges (e.g. high resolution DEM
#                     sits on the middle of the low resolution DEM) a lower number may produce a more regular blend.

#     """

#     try:
#         import subprocess
#         import shutil
#         import binascii
#         import tempfile
#         import grass.script as gscript
#         import grass.script.setup as gsetup
#     except ImportError as e:
#         print(
#             f"Required module is missing: {e}. Please install GRASS GIS and related dependencies."
#         )

#     # Configuration paths for GRASS GIS
#     gisdbase = (
#         tempfile.mkdtemp()
#     )  # Create a temporary directory for the GRASS GIS database

#     # INPUTS
#     input1 = high_res  # Path to the high resolution raster
#     input2 = low_res  # Path to the low resolution raster
#     output = "fusion_grilles"  # Name for the output raster

#     def reprojeter_raster(input_file, output_file):
#         """
#         Reprojects a raster file to the specified coordinate reference system (EPSG:4326).

#         Parameters:
#         - input_file: Path to the input raster file.
#         - output_file: Path to the output reprojected raster file.
#         """
#         try:
#             subprocess.run(
#                 ["gdalwarp", "-t_srs", "EPSG:4326", input_file, output_file], check=True
#             )
#             print(f"Raster successfully reprojected: {output_file}")
#         except subprocess.CalledProcessError as e:
#             print(f"Error during reprojection: {e}")

#     # Reproject the rasters to EPSG:4326
#     output_file_2 = input2[:-4] + "_reproj_WGS84.tif"
#     output_file_1 = input1[:-4] + "_reproj_WGS84.tif"
#     reprojeter_raster(input1, output_file_1)
#     reprojeter_raster(input2, output_file_2)

#     # Prepare raster names for GRASS GIS
#     raster1 = "raster1_final"  # Name for the high resolution raster in GRASS
#     raster2 = "raster2_final"  # Name for the low resolution raster in GRASS

#     # Create a new GRASS GIS location and mapset
#     location = binascii.hexlify(
#         os.urandom(16)
#     ).decode()  # Generate a random name for the location
#     mapset = "PERMANENT"  # Default mapset name
#     location_path = os.path.join(gisdbase, location)  # Path to the new location
#     startcmd = (
#         f"grass78 -c epsg:4326 -e {location_path}"  # Command to create the location
#     )

#     print(f"Creating location with command: {startcmd}")
#     subprocess.run(
#         startcmd, shell=True, check=True
#     )  # Execute the command to create the location

#     # Initialize the GRASS GIS environment
#     gsetup.init(gisbase, gisdbase, location, mapset)

#     # Import rasters into GRASS GIS
#     gscript.run_command("r.in.gdal", input=output_file_1, output=raster1)
#     gscript.run_command("r.in.gdal", input=output_file_2, output=raster2)

#     # Define the region for processing based on the input rasters
#     gscript.run_command("g.region", raster=f"{raster1},{raster2}")

#     # Run the r.mblend command to blend the rasters
#     gscript.run_command("r.mblend", high=raster1, low=raster2, output=output)

#     # Export the resulting raster to a GeoTIFF file
#     # gscript.run_command('r.out.gdal', input=output, output=os.path.join(rep, output + '.tif'), format='GTiff')

#     # Export as NETCDF file
#     gscript.run_command("r.out.gdal", input=output, output=output_file, format="NCDF")

#     # Clean up temporary files
#     shutil.rmtree(location_path)  # Remove the temporary location directory
#     print(f"Temporary location {location_path} removed.")

#     print("Process completed successfully.")
