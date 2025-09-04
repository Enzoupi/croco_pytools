import numpy as np
from Modules.config_tools import load_ini, save_ini
from Modules.widget import create_edit_widget, map_editor_widget
from Modules.grid_tools import create_mask_and_topo, smooth_after_mask_edit, create_grid
from Modules.ibc_tools import create_ini, create_bry
from Modules.aforc_tools import create_aforc
from Modules.plot_tools import plot_grid, create_fig_ax
from Modules.crocogrid import CrocoGrid
from Modules.crocotides import CrocoTides
import netCDF4 as netcdf
from datetime import datetime
import os
from IPython.display import display
import matplotlib.pyplot as plt
import cartopy.crs as ccrs


class CROCO:
    def __init__(self, configfile):
        self.config = load_ini(configfile)

    def save_config(self, configfile):
        save_ini(configfile, self.config)

    def edit_section_widget(self, section):
        if section not in self.config:
            print(f"Section '{section}' not found.")
            print(f"Available sections : {list(self.config.keys())}")
            return

        widget = create_edit_widget(self.config, section)
        display(widget)

    def create_grid(self):
        self.grid = create_grid(self.config)

    def map_editor(self, field):
        map_editor_widget(
            self.grid, field, shp_file=self.config["Grid_Files"]["shp_file"]
        )

    def create_mask_and_topo(self):
        self.grid = create_mask_and_topo(self.config, self.grid)

    def smooth_after_mask_edit(self):
        self.grid = smooth_after_mask_edit(self.config, self.grid)

    def plot_grid_outline(self, proj=ccrs.PlateCarree(), plot_mesh=False, **kwargs):
        figure, ax, x_rho, y_rho, x_psi, y_psi = create_fig_ax(self.grid)
        ax, cb, _ = plot_grid(
            figure,
            ax,
            x_rho,
            y_rho,
            x_psi,
            y_psi,
            self.grid,
            zview="grid_outline",
            plot_shape=True,
            plot_mesh=plot_mesh,
            **kwargs,
        )
        plt.show()
        return figure, ax

    def plot_extent_prt(self, prt, ax):
        padding_lon = (prt.lonmax() - prt.lonmin()) * 0.05
        padding_lat = (prt.latmax() - prt.latmin()) * 0.05
        ax.set_extent(
            [
                prt.lonmin() - padding_lon,
                prt.lonmax() + padding_lon,
                prt.latmin() - padding_lat,
                prt.latmax() + padding_lat,
            ],
            crs=ax.projection,
        )
        return ax

    def plot_grid_outline_zoom(
        self, proj=ccrs.PlateCarree(), plot_mesh=False, **kwargs
    ):
        prt = CrocoGrid()
        prt.read(self.config["Grid_Zoom_Params"]["parent_grid"])
        figure, ax, x_rho, y_rho, x_psi, y_psi = create_fig_ax(prt)
        ax, cb_prt, _ = plot_grid(
            figure,
            ax,
            x_rho,
            y_rho,
            x_psi,
            y_psi,
            prt,
            zview="grid_outline",
            plot_shape=True,
            plot_mesh=plot_mesh,
            **kwargs,
        )

        # Compute lon/lat for child grid according to lon ref.
        x_rho, y_rho = self.grid.lon, self.grid.lat
        x_psi, y_psi = self.grid.lonp, self.grid.latp
        if min(x_rho.ravel()) < 180 and max(x_rho.ravel()) > 180:
            mid = 180
        else:
            mid = 0
        x_rho = ((x_rho - mid + 180) % 360) - 180
        x_psi = ((x_psi - mid + 180) % 360) - 180

        ax, cb, _ = plot_grid(
            figure,
            ax,
            x_rho,
            y_rho,
            x_psi,
            y_psi,
            self.grid,
            zview="grid_outline",
            plot_shape=True,
            plot_mesh=plot_mesh,
            **kwargs,
        )

        ax = self.plot_extent_prt(prt, ax)

        plt.show()
        return figure, ax

    def plot_grid_points(self, proj=ccrs.PlateCarree(), plot_mesh=False):
        figure, ax, x_rho, y_rho, x_psi, y_psi = create_fig_ax(self.grid)
        ax, cb, _ = plot_grid(
            figure,
            ax,
            x_rho,
            y_rho,
            x_psi,
            y_psi,
            self.grid,
            shp_file=None,
            zview="grid_points",
            plot_shape=True,
            plot_mesh=plot_mesh,
        )
        plt.show()
        return figure, ax
        # return ax

    def plot_h(self, proj=ccrs.PlateCarree(), plot_mesh=False):
        figure, ax, x_rho, y_rho, x_psi, y_psi = create_fig_ax(self.grid)
        ax, cb, cbar = plot_grid(
            figure,
            ax,
            x_rho,
            y_rho,
            x_psi,
            y_psi,
            self.grid,
            shp_file=self.config["Grid_Files"]["shp_file"],
            zview="h",
            plot_shape=True,
            plot_mask=True,
            plot_mesh=plot_mesh,
        )
        plt.show()
        return figure, ax

    def plot_h_zoom(self, proj=ccrs.PlateCarree(), plot_mesh=False):
        # parent topo
        prt = CrocoGrid()
        prt.read(self.config["Grid_Zoom_Params"]["parent_grid"])
        figure, ax, x_rho, y_rho, x_psi, y_psi = create_fig_ax(prt)
        ax, cb_prt, cbar = plot_grid(
            figure,
            ax,
            x_rho,
            y_rho,
            x_psi,
            y_psi,
            prt,
            #    figure,
            #    ax,
            shp_file=self.config["Grid_Files"]["shp_file"],
            zview="h",
            plot_shape=True,
            plot_mask=True,
            plot_mesh=plot_mesh,
        )

        # zoom coord
        x_rho, y_rho = self.grid.lon, self.grid.lat
        x_psi, y_psi = self.grid.lonp, self.grid.latp
        if min(x_rho.ravel()) < 180 and max(x_rho.ravel()) > 180:
            mid = 180
        else:
            mid = 0
        x_rho = ((x_rho - mid + 180) % 360) - 180
        x_psi = ((x_psi - mid + 180) % 360) - 180

        # zoom grid outline
        ax, cb_out, _ = plot_grid(
            figure,
            ax,
            x_rho,
            y_rho,
            x_psi,
            y_psi,
            self.grid,
            zview="grid_outline",
            plot_shape=False,
            plot_mesh=plot_mesh,
        )
        # zoom topo
        ax, cb, cbar2 = plot_grid(
            figure,
            ax,
            x_rho,
            y_rho,
            x_psi,
            y_psi,
            self.grid,
            zview="h",
            plot_shape=False,
            plot_mask=True,
            plot_mesh=plot_mesh,
            cb=cb_prt,
            colorbar=cbar,
        )

        ax = self.plot_extent_prt(prt, ax)
        plt.show()

        return figure, ax
        # return ax

    def plot_mask(self, proj=ccrs.PlateCarree(), plot_mesh=False):
        figure, ax, x_rho, y_rho, x_psi, y_psi = create_fig_ax(self.grid)
        ax, cb = plot_grid(
            figure,
            ax,
            x_rho,
            y_rho,
            x_psi,
            y_psi,
            self.grid,
            shp_file=self.config["Grid_Files"]["shp_file"],
            zview="mask",
            plot_shape=True,
            plot_mesh=plot_mesh,
        )
        plt.show()
        return figure, ax

    def create_ini(self):
        self.ini = create_ini(self.config)

    def create_bry(self):
        self.bry = create_bry(self.config)
        
    def create_aforc(self):
        self.aforc = create_aforc(self.config)  

    def save_grid_nc(self):
        """
        Create and save a new CROCO grid file
        """
        config = self.config
        outputs = self.grid
        agrif_activated = config["Grid_Options"]["agrif"]
        if agrif_activated:
            prt_grd = [
                True,
                config["Grid_Zoom_Params"]["parent_grid"],
                config["Grid_Zoom_Agrif"]["coef"],
                config["Grid_Zoom_Agrif"]["imin"],
                config["Grid_Zoom_Agrif"]["imax"],
                config["Grid_Zoom_Agrif"]["jmin"],
                config["Grid_Zoom_Agrif"]["jmax"],
            ]
        else:
            prt_grd = None
        output_file = config["Grid_Files"]["grd_file"]

        nc = netcdf.Dataset(output_file, "w", format="NETCDF4")

        # create global variables
        nc.created = datetime.now().isoformat()
        nc.type = "CROCO grid file produced by croco_pytools"
        nc.createDimension("one", 1)

        if agrif_activated:  # AGRIF case
            nc.nx = outputs.h.shape[1] - 2
            nc.ny = outputs.h.shape[0] - 2

            # create dimensions
            nc.createDimension("xi_rho", outputs.h.shape[1])
            nc.createDimension("eta_rho", outputs.h.shape[0])
            nc.createDimension("xi_u", outputs.h.shape[1] - 1)
            nc.createDimension("eta_v", outputs.h.shape[0] - 1)
            nc.createDimension("xi_psi", outputs.h.shape[1] - 1)
            nc.createDimension("eta_psi", outputs.h.shape[0] - 1)
            nc.createDimension("four", 4)

            # Some empty variables in AGRIF
            nc.createVariable("xl", "f8", ("one"))
            nc.variables["xl"].long_name = "domain length in the XI-direction"
            nc.variables["xl"].units = "meters"

            nc.createVariable("el", "f8", ("one"))
            nc.variables["el"].long_name = "domain length in the ETA-direction"
            nc.variables["el"].units = "meters"

        else:  # Usual case
            nc.nx = np.int32(config["Grid_Position"]["nx"])
            nc.ny = np.int32(config["Grid_Position"]["ny"])
            nc.size_x = config["Grid_Position"]["size_x"]
            nc.size_y = config["Grid_Position"]["size_y"]
            nc.tra_lon = config["Grid_Position"]["tra_lon"]
            nc.tra_lat = config["Grid_Position"]["tra_lat"]
            nc.rotation = config["Grid_Position"]["rot"]

            # create dimensions
            nc.createDimension("xi_rho", config["Grid_Position"]["nx"] + 2)
            nc.createDimension("eta_rho", config["Grid_Position"]["ny"] + 2)
            nc.createDimension("xi_u", config["Grid_Position"]["nx"] + 1)
            nc.createDimension("eta_v", config["Grid_Position"]["ny"] + 1)
            nc.createDimension("xi_psi", config["Grid_Position"]["nx"] + 1)
            nc.createDimension("eta_psi", config["Grid_Position"]["ny"] + 1)

            nc.createVariable("xl", "f8", ("one"))
            nc.variables["xl"].long_name = "domain length in the XI-direction"
            nc.variables["xl"].units = "meters"
            nc.variables["xl"][:] = config["Grid_Position"]["size_x"] * 1000

            nc.createVariable("el", "f8", ("one"))
            nc.variables["el"].long_name = "domain length in the ETA-direction"
            nc.variables["el"].units = "meters"
            nc.variables["el"][:] = config["Grid_Position"]["size_y"] * 1000

        # create variables and attributes
        nc.createVariable("spherical", "S1", ("one"))
        nc.variables["spherical"].long_name = "Grid type logical switch"
        nc.variables["spherical"].option_T = "spherical"
        nc.variables["spherical"][:] = "T"

        nc.createVariable("angle", "f8", ("eta_rho", "xi_rho"))
        nc.variables["angle"].long_name = "angle between xi axis and east"
        nc.variables["angle"].units = "radians"
        nc.variables["angle"][:] = outputs.angle

        nc.createVariable("h", "f8", ("eta_rho", "xi_rho"))
        nc.variables["h"].long_name = "Final bathymetry at RHO-points"
        nc.variables["h"].units = "meter"
        nc.variables["h"][:] = outputs.h

        nc.createVariable("hraw", "f8", ("eta_rho", "xi_rho"))
        nc.variables["hraw"].long_name = "Working bathymetry at RHO-points"
        nc.variables["hraw"].units = "meter"
        nc.variables["hraw"][:] = outputs.hraw

        nc.createVariable("f", "f8", ("eta_rho", "xi_rho"))
        nc.variables["f"].long_name = "Coriolis parameter at RHO-points"
        nc.variables["f"].units = "second-1"
        nc.variables["f"][:] = (
            4 * np.pi * np.sin(np.deg2rad(outputs.lat)) / (23.9344699 * 3600)
        )

        nc.createVariable("pm", "f8", ("eta_rho", "xi_rho"))
        nc.variables["pm"].long_name = "curvilinear coordinate metric in XI"
        nc.variables["pm"].units = "meter-1"
        nc.variables["pm"][:] = outputs.pm

        nc.createVariable("pn", "f8", ("eta_rho", "xi_rho"))
        nc.variables["pn"].long_name = "curvilinear coordinate metric in ETA"
        nc.variables["pn"].units = "meter-1"
        nc.variables["pn"][:] = outputs.pn

        nc.createVariable("lon_rho", "f8", ("eta_rho", "xi_rho"))
        nc.variables["lon_rho"].long_name = "longitude of RHO-points"
        nc.variables["lon_rho"].units = "degree_east"
        nc.variables["lon_rho"][:] = outputs.lon

        nc.createVariable("lat_rho", "f8", ("eta_rho", "xi_rho"))
        nc.variables["lat_rho"].long_name = "latitude of RHO-points"
        nc.variables["lat_rho"].units = "degree_north"
        nc.variables["lat_rho"][:] = outputs.lat

        nc.createVariable("mask_rho", "f8", ("eta_rho", "xi_rho"))
        nc.variables["mask_rho"].long_name = "mask on RHO-points"
        nc.variables["mask_rho"].option_0 = "land"
        nc.variables["mask_rho"].option_1 = "water"
        nc.variables["mask_rho"][:] = outputs.maskr

        # Extraneous variables should be placed at the end (ensures no
        # later problems with e.g., partit
        nc.createVariable("lon_psi", "f8", ("eta_psi", "xi_psi"))
        nc.variables["lon_psi"].long_name = "longitude of PSI-points"
        nc.variables["lon_psi"].units = "degree_east"
        nc.variables["lon_psi"][:] = outputs.lonp

        nc.createVariable("lat_psi", "f8", ("eta_psi", "xi_psi"))
        nc.variables["lat_psi"].long_name = "latitude of PSI-points"
        nc.variables["lat_psi"].units = "degree_north"
        nc.variables["lat_psi"][:] = outputs.latp

        nc.createVariable("lon_u", "f8", ("eta_rho", "xi_u"))
        nc.variables["lon_u"].long_name = "longitude of U-points"
        nc.variables["lon_u"].units = "degree_east"
        nc.variables["lon_u"][:] = outputs.lonu

        nc.createVariable("lat_u", "f8", ("eta_rho", "xi_u"))
        nc.variables["lat_u"].long_name = "latitude of U-points"
        nc.variables["lat_u"].units = "degree_north"
        nc.variables["lat_u"][:] = outputs.latu

        nc.createVariable("lon_v", "f8", ("eta_v", "xi_rho"))
        nc.variables["lon_v"].long_name = "longitude of V-points"
        nc.variables["lon_v"].units = "degree_east"
        nc.variables["lon_v"][:] = outputs.lonv

        nc.createVariable("lat_v", "f8", ("eta_v", "xi_rho"))
        nc.variables["lat_v"].long_name = "latitude of RHO-points"
        nc.variables["lat_v"].units = "degree_north"
        nc.variables["lat_v"][:] = outputs.latv

        if agrif_activated:
            nc.createVariable("refine_coef", "i", ("one"))
            nc.variables["refine_coef"].long_name = "Grid refinement coefficient"
            nc.variables["refine_coef"][:] = prt_grd[2]

            nc.createVariable("grd_pos", "i", ("four"))
            nc.variables[
                "grd_pos"
            ].long_name = "Subgrid location in the parent grid: psi corner points (imin imax jmin jmax)"
            nc.variables["grd_pos"][0] = int(prt_grd[3]) + 1
            nc.variables["grd_pos"][1] = int(prt_grd[4]) + 1
            nc.variables["grd_pos"][2] = int(prt_grd[5]) + 1
            nc.variables["grd_pos"][3] = int(prt_grd[6]) + 1

        nc.close()
        print("Writting " + output_file + " done")

        if agrif_activated:
            print("Create an AGRIF_FixedGrids.in file")
            fname = os.path.dirname(output_file) + "/AGRIF_FixedGrids.in"
            fid = open(fname, "w")
            fid.write("    1\n")  #'%s\n','    1');
            fid.write(
                "    "
                + str(prt_grd[3] + 1)
                + "    "
                + str(prt_grd[4] + 1)
                + "    "
                + str(prt_grd[5] + 1)
                + "    "
                + str(prt_grd[6] + 1)
                + "    "
                + str(prt_grd[2])
                + "    "
                + str(prt_grd[2])
                + "    "
                + str(prt_grd[2])
                + "    "
                + str(prt_grd[2])
            )
            fid.write("\n    0")
            fid.write("\n# number of children per parent")
            fid.write("\n# imin imax jmin jmax spacerefx spacerefy timerefx timerefy")
            fid.write("\n# [all coordinates are relative to each parent grid!]")
            fid.write("\n~")
            fid.close()

    def create_tide_nc(self):
        tides = CrocoTides()
        tides.create_nc(self.config)

    def create_river_nc(self, filename, grdobj, Nsrc, TS, created_by="make_river.py"):
        nc = netcdf.Dataset(filename, "w", format="NETCDF4")
        nc.created = datetime.now().isoformat()
        nc.type = "CROCO river file produced by %s" % created_by
        nc.grd_file = grdobj.grid_file

        # Dimensions
        nc.createDimension("qbar_time", 0)
        nc.createDimension("n_qbar", Nsrc)

        # Create the variables and write...
        nc.createVariable("runoff_name", "S30", ("n_qbar",))
        nc.variables["runoff_name"].long_name = "River Name"

        nc.createVariable("qbar_time", np.float64, ("qbar_time",))
        nc.variables["qbar_time"].long_name = "river discharge time"

        nc.createVariable(
            "Qbar",
            np.float64,
            (
                "n_qbar",
                "qbar_time",
            ),
        )
        nc["Qbar"].long_name = "river discharge"
        nc["Qbar"].units = "m3 s-1"

        if TS:
            nc.createDimension("temp_time", 0)
            nc.createDimension("salt_time", 0)

            nc.createVariable("temp_src_time", np.float64, ("temp_time",))
            nc.variables["temp_src_time"].long_name = "river temperature time"

            nc.createVariable("salt_src_time", np.float64, ("salt_time",))
            nc.variables["salt_src_time"].long_name = "river salinity time"

            nc.createVariable(
                "temp_src",
                np.float64,
                (
                    "n_qbar",
                    "temp_time",
                ),
            )
            nc["temp_src"].long_name = "river temperature"
            nc["temp_src"].units = "Celsius"

            nc.createVariable(
                "salt_src",
                np.float64,
                (
                    "n_qbar",
                    "salt_time",
                ),
            )
            nc["salt_src"].long_name = "river salinity"
            nc["salt_src"].units = "1"

        nc.close()
