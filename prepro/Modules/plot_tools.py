import numpy as np
import cartopy.io.shapereader as shpreader
import matplotlib.patches as patches


def plot_grid(
    outputs,
    figure,
    ax,
    shp_file=None,
    zview="grid outline",
    cmap="viridis_r",
    plot_shape=True,
    plot_mask=False,
    plot_mesh=True,
):
    x_rho, y_rho = outputs.lon, outputs.lat
    x_psi, y_psi = outputs.lonp, outputs.latp

    # check if grid cross lon=180 and change central lon for cartopy
    if min(x_rho.ravel()) < 180 and max(x_rho.ravel()) > 180:
        mid = 180
        x_rho = x_rho - 180.0
    else:
        mid = 0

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
        ox_psi, oy_psi = grid_outline(x_psi[1:-1, 1:-1], y_psi[1:-1, 1:-1])
        if mid == 180:
            ox_psi = ox_psi - 180.0
        ax.plot(ox_psi, oy_psi, "r", zorder=5, transform=ax.projection)

    elif zview == "1_pm":
        ax.set_title("1/pm")
        cb = ax.pcolormesh(
            x_rho, y_rho, 1 / outputs.pm, shading="auto", cmap=cmap, zorder=1
        )
        figure.colorbar(cb, location="bottom", fraction=0.06, pad=0.02)

    elif zview == "1_pn":
        ax.set_title("1/pn")
        cb = ax.pcolormesh(
            x_rho, y_rho, 1 / outputs.pn, shading="auto", cmap=cmap, zorder=1
        )
        figure.colorbar(cb, location="bottom", fraction=0.06, pad=0.02)

    elif zview == "angle":
        ax.set_title("Grid angle")
        cb = ax.pcolormesh(
            x_rho, y_rho, outputs.angle, shading="auto", cmap=cmap, zorder=1
        )
        figure.colorbar(cb, location="bottom", fraction=0.06, pad=0.02)

    elif zview == "hraw":
        ax.set_title("Raw Topography (m)")
        cb = ax.pcolormesh(
            x_rho, y_rho, outputs.hraw, shading="auto", zorder=1, cmap=cmap
        )
        figure.colorbar(cb, location="bottom", fraction=0.06, pad=0.02)

    elif zview == "h":
        ax.set_title("Smoothed Topography (m)")
        cb = ax.pcolormesh(x_rho, y_rho, outputs.h, shading="auto", cmap=cmap, zorder=1)
        figure.colorbar(cb, location="bottom", fraction=0.06, pad=0.02)

    elif zview == "maskr":
        ax.set_title("Mask")
        cb = ax.pcolormesh(
            x_rho, y_rho, outputs.maskr, shading="auto", cmap=cmap, zorder=1
        )
        figure.colorbar(cb, location="bottom", fraction=0.06, pad=0.02)

    if plot_mask:
        # ax.contour(x_rho, y_rho, outputs.maskr, [0, 1], colors="w", zorder=4)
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
                crs=ax.projection,
                facecolor="none",
                edgecolor="k",
                # hatch="////",
                linewidth=2,
                zorder=3,
            )
            # shape_feature = cfeature.ShapelyFeature(
            #    tch.geometries(), ccrs.PlateCarree()
            # )
            # ax.add_feature(
            #    shape_feature, facecolor="#929591", edgecolor="Gainsboro", zorder=4
            # )
            # Coastlines fallback (if shapefile not used)
        else:
            ax.coastlines(resolution="10m", linewidth=2, zorder=3, color="k", alpha=0.5)

    if plot_mesh:
        # for i in range(outputs.lonu.shape[0]):
        #     ax.plot(
        #         outputs.lonu[i, :],
        #         outputs.latu[i, :],
        #         color="lightgrey",
        #         linewidth=0.5,
        #         zorder=2,
        #     )

        # # Lignes verticales : coordonnées lon_v / lat_v
        # for j in range(outputs.lonv.shape[1]):
        #     ax.plot(
        #         outputs.lonv[:, j],
        #         outputs.latv[:, j],
        #         color="lightgrey",
        #         linewidth=0.5,
        #         zorder=2,
        #     )

        for i in range(x_psi.shape[0]):
            ax.plot(
                x_psi[i, :],
                y_psi[i, :],
                color="lightgrey",
                linewidth=0.5,
                zorder=2,
            )

        for j in range(x_psi.shape[1]):
            ax.plot(
                x_psi[:, j],
                y_psi[:, j],
                color="lightgrey",
                linewidth=0.5,
                zorder=2,
            )

    # Add gridlines
    ax.gridlines(
        crs=ax.projection,
        draw_labels=True,
        linewidth=1,
        color="gray",
        alpha=0.5,
        linestyle="--",
        zorder=4,
    )

    return ax
    # return ax, cb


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
