import numpy as np
import cartopy.io.shapereader as shpreader
import matplotlib.patches as patches
import matplotlib.pyplot as plt
import cartopy.crs as ccrs


def create_fig_ax(outputs):
    x_rho, y_rho = outputs.lon, outputs.lat
    x_psi, y_psi = outputs.lonp, outputs.latp

    # check if grid cross lon=180 and change central lon for cartopy
    if min(x_rho.ravel()) < 180 and max(x_rho.ravel()) > 180:
        mid = 180
    else:
        mid = 0

    # Shift data to match new projection center
    x_rho = ((x_rho - mid + 180) % 360) - 180
    x_psi = ((x_psi - mid + 180) % 360) - 180

    figure, ax = plt.subplots(
        figsize=(6, 5),
        subplot_kw={"projection": ccrs.PlateCarree(central_longitude=mid)},
        constrained_layout=True,
    )

    # prepare grid position
    padding_lon = (x_rho.max() - x_rho.min()) * 0.05
    padding_lat = (y_rho.max() - y_rho.min()) * 0.05

    ax.set_extent(
        [
            x_rho.min() - padding_lon,
            x_rho.max() + padding_lon,
            y_rho.min() - padding_lat,
            y_rho.max() + padding_lat,
        ],
        crs=ax.projection,
    )

    return figure, ax, x_rho, y_rho, x_psi, y_psi


def plot_grid(
    figure,
    ax,
    x_rho,
    y_rho,
    x_psi,
    y_psi,
    outputs,
    shp_file=None,
    zview="grid outline",
    cmap="viridis_r",
    plot_shape=True,
    plot_mask=False,
    plot_mesh=False,
    cb=None,
    colorbar=None,
):
    if zview == "grid_points":
        ax.set_title("Grid points: rho=green, psi=blue")
        ax.scatter(
            x_rho,
            y_rho,
            s=5,
            c="g",
            edgecolor="g",
            zorder=1,
            transform=ax.projection,
        )
        ax.scatter(
            x_psi,
            y_psi,
            s=5,
            c="b",
            edgecolor="b",
            zorder=1,
            transform=ax.projection,
        )

    elif zview == "grid_outline":
        ax.set_title("Grid outline")
        ox_psi, oy_psi = grid_outline(
            x_psi, y_psi
        )  # [1:-1, 1:-1], y_psi[1:-1, 1:-1]) # TODO check if we want to plot rho or psi?
        ax.plot(ox_psi, oy_psi, "r", zorder=5, transform=ax.projection)

    elif zview == "1_pm":
        ax.set_title("1/pm")
        cb = ax.pcolormesh(
            x_rho,
            y_rho,
            1 / outputs.pm,
            shading="auto",
            cmap=cmap,
            zorder=1,
            transform=ax.projection,
        )
        colorbar = figure.colorbar(cb, location="bottom", fraction=0.06, pad=0.02)

    elif zview == "1_pn":
        ax.set_title("1/pn")
        cb = ax.pcolormesh(
            x_rho,
            y_rho,
            1 / outputs.pn,
            shading="auto",
            cmap=cmap,
            zorder=1,
            transform=ax.projection,
        )
        colorbar = figure.colorbar(cb, location="bottom", fraction=0.06, pad=0.02)

    elif zview == "angle":
        ax.set_title("Grid angle")
        cb = ax.pcolormesh(
            x_rho,
            y_rho,
            outputs.angle,
            shading="auto",
            cmap=cmap,
            zorder=1,
            transform=ax.projection,
        )
        colorbar = figure.colorbar(cb, location="bottom", fraction=0.06, pad=0.02)

    elif zview == "hraw":
        ax.set_title("Raw Topography (m)")
        cb = ax.pcolormesh(
            x_rho,
            y_rho,
            outputs.hraw,
            shading="auto",
            zorder=1,
            cmap=cmap,
            transform=ax.projection,
        )
        colorbar = figure.colorbar(cb, location="bottom", fraction=0.06, pad=0.02)

    elif zview == "h":
        # deal with colorbar
        if cb is not None:
            cmin = cb.get_clim()[0]
            cmax = cb.get_clim()[1]
            colorbar.remove()

        else:
            cmin = outputs.h.min()
            cmax = outputs.h.max()

        ax.set_title("Smoothed Topography (m)")
        cb = ax.pcolormesh(
            x_rho,
            y_rho,
            outputs.h,
            shading="auto",
            cmap=cmap,
            zorder=1,
            transform=ax.projection,
            vmin=cmin,
            vmax=cmax,
        )
        colorbar = figure.colorbar(cb, location="bottom", fraction=0.06, pad=0.02)

    elif zview == "maskr":
        ax.set_title("Mask")
        cb = ax.pcolormesh(
            x_rho,
            y_rho,
            outputs.maskr,
            shading="auto",
            cmap=cmap,
            zorder=1,
            transform=ax.projection,
        )
        colorbar = figure.colorbar(cb, location="bottom", fraction=0.06, pad=0.02)

    if plot_mask:
        # create rectangle patch to hatch the mask
        x_edges, y_edges = centers_to_edges(x_rho, y_rho)
        for j in range(np.shape(x_edges)[0] - 1):
            for i in range(np.shape(x_edges)[-1] - 1):
                if outputs.maskr[j, i] == 0:
                    x0 = x_edges[j, i]
                    y0 = y_edges[j, i]
                    x1 = x_edges[j + 1, i + 1]
                    y1 = y_edges[j + 1, i + 1]
                    width = x1 - x0
                    height = y1 - y0

                    rect = patches.Rectangle(
                        (x0, y0),
                        width,
                        height,
                        linewidth=0.2,
                        edgecolor="gray",
                        facecolor="none",
                        hatch="////",
                        transform=ax.projection,
                        zorder=2,
                    )
                    ax.add_patch(rect)

    if plot_shape:
        if shp_file:
            tch = shpreader.Reader(shp_file)
            geometries = list(tch.geometries())
            # Add hatched geometries
            ax.add_geometries(
                geometries,
                crs=ccrs.PlateCarree(),
                facecolor="none",
                edgecolor="k",
                # hatch="////",
                linewidth=2,
                zorder=3,
            )
        # Coastlines fallback (if shapefile not used)
        else:
            ax.coastlines(resolution="10m", linewidth=2, zorder=3, color="k")

    if plot_mesh:
        for i in range(x_psi.shape[0]):
            ax.plot(
                x_psi[i, :],
                y_psi[i, :],
                color="darkgrey",
                linewidth=1,
                zorder=2,
                transform=ax.projection,
            )

        for j in range(x_psi.shape[1]):
            ax.plot(
                x_psi[:, j],
                y_psi[:, j],
                color="darkgrey",
                linewidth=1,
                zorder=2,
                transform=ax.projection,
            )

    # Add gridlines
    ax.gridlines(
        transform=ax.projection,
        draw_labels=True,
        linewidth=0.5,
        color="gray",
        alpha=0.5,
        linestyle="--",
        zorder=4,
    )

    return ax, cb, colorbar


def get_central_longitude(ax):
    proj = ax.projection
    if hasattr(proj, "central_longitude"):
        return proj.central_longitude
    if hasattr(proj, "proj4_params") and "lon_0" in proj.proj4_params:
        return proj.proj4_params["lon_0"]
    return 0


def grid_outline(lon, lat):
    """
    Return lon, lat of perimeter around the grid
    """

    def func(var):
        return np.hstack([var[:, 0], var[-1, 1:-1], var[::-1, -1], var[0, ::-1][1:]])

    return func(lon), func(lat)


def centers_to_edges(xc, yc):
    """
    Given 2D arrays of cell centers (xc, yc),
    returns 2D arrays of the edges suitable for pcolormesh.
    """
    ny, nx = xc.shape
    xe = np.zeros((ny + 1, nx + 1))
    ye = np.zeros((ny + 1, nx + 1))

    # Interior points (average 4 surrounding centers)
    xe[1:-1, 1:-1] = 0.25 * (xc[:-1, :-1] + xc[1:, :-1] + xc[:-1, 1:] + xc[1:, 1:])
    ye[1:-1, 1:-1] = 0.25 * (yc[:-1, :-1] + yc[1:, :-1] + yc[:-1, 1:] + yc[1:, 1:])

    # Edges: extrapolate from neighbors
    xe[0, 1:-1] = xe[1, 1:-1] - (xe[2, 1:-1] - xe[1, 1:-1])
    ye[0, 1:-1] = ye[1, 1:-1] - (ye[2, 1:-1] - ye[1, 1:-1])

    xe[-1, 1:-1] = xe[-2, 1:-1] + (xe[-2, 1:-1] - xe[-3, 1:-1])
    ye[-1, 1:-1] = ye[-2, 1:-1] + (ye[-2, 1:-1] - ye[-3, 1:-1])

    xe[1:-1, 0] = xe[1:-1, 1] - (xe[1:-1, 2] - xe[1:-1, 1])
    ye[1:-1, 0] = ye[1:-1, 1] - (ye[1:-1, 2] - ye[1:-1, 1])

    xe[1:-1, -1] = xe[1:-1, -2] + (xe[1:-1, -2] - xe[1:-1, -3])
    ye[1:-1, -1] = ye[1:-1, -2] + (ye[1:-1, -2] - ye[1:-1, -3])

    # Corners (extrapolate diagonally)
    xe[0, 0] = xe[1, 0] - (xe[2, 0] - xe[1, 0])
    ye[0, 0] = ye[1, 0] - (ye[2, 0] - ye[1, 0])

    xe[0, -1] = xe[1, -1] - (xe[2, -1] - xe[1, -1])
    ye[0, -1] = ye[1, -1] - (ye[2, -1] - ye[1, -1])

    xe[-1, 0] = xe[-2, 0] + (xe[-2, 0] - xe[-3, 0])
    ye[-1, 0] = ye[-2, 0] + (ye[-2, 0] - ye[-3, 0])

    xe[-1, -1] = xe[-2, -1] + (xe[-2, -1] - xe[-3, -1])
    ye[-1, -1] = ye[-2, -1] + (ye[-2, -1] - ye[-3, -1])

    return xe, ye


# Plot sigma levels    | Plots vertical sigma-level structure
# def plot_sigma(ax, z, h, title=None, zoom=False, rx0_threshold=None, actual_rx0=None):
#     for zi in z:
#         ax.plot(np.arange(len(h)), zi, color="royalblue", linewidth=1)
#     ax.plot(
#         np.arange(len(h)),
#         -h,
#         color="black",
#         linewidth=2,
#         linestyle="--",
#         label="Smoothed bottom",
#     )

#     # -- Title --
#     if title:
#         ax.set_title(title)

#     # -- Zoom mode --
#     if zoom:
#         ax.set_xlim(0, 400)
#         ax.set_ylim(-50, 5)

#     ax.set_ylabel("Depth (m)")
#     ax.set_xlabel("Index")
#     ax.invert_yaxis()
#     ax.grid(True)

#     # -- Optional warning alert --
#     if rx0_threshold is not None and actual_rx0 is not None:
#         if actual_rx0 > rx0_threshold:
#             ax.text(
#                 0.5,
#                 0.95,
#                 f"⚠️ rx0 = {actual_rx0:.3f} exceeds threshold ({rx0_threshold:.2f})",
#                 transform=ax.transAxes,
#                 ha="center",
#                 va="top",
#                 fontsize=12,
#                 color="red",
#                 bbox=dict(facecolor="white", edgecolor="red", boxstyle="round,pad=0.4"),
#             )


def plot_sigma(
    ax,
    z,
    h,
    title=None,
    zoom=False,
    rx0_threshold=None,
    actual_rx0=None,
):
    """
    Plot sigma levels and smoothed bathymetry on a given matplotlib axis.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        The axis on which to draw the profile.
    z : np.ndarray
        2D array (N, M) of sigma level depths.
    h : np.ndarray
        1D array of smoothed bathymetry values (positive down).
    title : str, optional
        Title of the plot.
    zoom : bool, optional
        If True, zooms in on the first ~400 indices and shallow depths.
    rx0_threshold : float, optional
        rx0 threshold value used to trigger a warning if exceeded.
    actual_rx0 : float, optional
        Computed rx0 value to compare against the threshold.

    Returns
    -------
    None
    """

    for zi in z:
        ax.plot(np.arange(len(h)), zi, color="royalblue", linewidth=1)

    ax.plot(
        np.arange(len(h)),
        -h,
        color="black",
        linewidth=2,
        linestyle="--",
        label="Smoothed bottom",
    )

    if title:
        ax.set_title(title)

    if zoom:
        ax.set_xlim(0, 400)
        ax.set_ylim(-50, 5)

    ax.set_ylabel("Depth (m)")
    ax.set_xlabel("Horizontal Index")
    #    ax.invert_yaxis()
    ax.grid(True)

    if rx0_threshold is not None and actual_rx0 is not None:
        if actual_rx0 > rx0_threshold:
            ax.text(
                0.5,
                0.95,
                f"⚠️ rx0 = {actual_rx0:.3f} exceeds threshold ({rx0_threshold:.2f})",
                transform=ax.transAxes,
                ha="center",
                va="top",
                fontsize=12,
                color="red",
                bbox=dict(facecolor="white", edgecolor="red", boxstyle="round,pad=0.4"),
            )
