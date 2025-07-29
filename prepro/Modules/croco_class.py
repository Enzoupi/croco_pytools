import numpy as np
from Modules.config_tools import load_ini, save_ini
from Modules.widget import create_edit_widget, map_editor_widget
from Modules.grid_tools import create_mask_and_topo, smooth_after_mask_edit, create_grid
from Modules.ibc_tools import create_ini, handle_time_ini
from Modules.plot_tools import plot_grid
import netCDF4 as netcdf
from datetime import datetime
from collections import OrderedDict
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
        map_editor_widget(self.grid, field, shp_file=self.config["Files"]["shp_file"])

    def create_mask_and_topo(self):
        self.grid = create_mask_and_topo(self.config, self.grid)

    def smooth_after_mask_edit(self):
        self.grid = smooth_after_mask_edit(self.config, self.grid)

    def plot_grid_outline(self, proj=ccrs.PlateCarree(), plot_mesh=False):
        figure, ax = plt.subplots(
            figsize=(6, 5), subplot_kw={"projection": proj}, constrained_layout=True
        )
        ax, cb = plot_grid(
            self.grid,
            figure,
            ax,
            shp_file=None,
            zview="grid_outline",
            plot_shape=True,
            plot_mesh=plot_mesh,
        )
        plt.show()
        return figure, ax

    def plot_grid_points(self, proj=ccrs.PlateCarree(), plot_mesh=False):
        figure, ax = plt.subplots(
            figsize=(6, 5), subplot_kw={"projection": proj}, constrained_layout=True
        )
        ax, cb = plot_grid(
            self.grid,
            figure,
            ax,
            shp_file=None,
            zview="grid_points",
            plot_shape=True,
            plot_mesh=plot_mesh,
        )
        plt.show()
        return figure, ax

    def plot_h(self, proj=ccrs.PlateCarree(), plot_mesh=False):
        figure, ax = plt.subplots(
            figsize=(6, 5), subplot_kw={"projection": proj}, constrained_layout=True
        )
        ax, cb = plot_grid(
            self.grid,
            figure,
            ax,
            shp_file=self.config["Files"]["shp_file"],
            zview="h",
            plot_shape=True,
            plot_mask=True,
            plot_mesh=plot_mesh,
        )
        plt.show()
        return figure, ax

    def plot_mask(self, proj=ccrs.PlateCarree(), plot_mesh=False):
        figure, ax = plt.subplots(
            figsize=(6, 5), subplot_kw={"projection": proj}, constrained_layout=True
        )
        ax, cb = plot_grid(
            self.grid,
            figure,
            ax,
            shp_file=self.config["Files"]["shp_file"],
            zview="mask",
            plot_shape=True,
            plot_mesh=plot_mesh,
        )
        plt.show()
        return figure, ax

    def create_ini(self):
        self.ini = create_ini(self.config)

    def save_ini_nc(self):
        """
        Create and save a new CROCO ini file
        """

        config = self.config
        created_by = "make_ini.py"

        # Edit croco_ini filename to add starting date
        ini_filename = config["Files"]["ini_file"]
        ini_date = f"Y{config['Dates']['Yini']}M{config['Dates']['Mini']:02d}"
        ini_filename = ini_filename.replace(
            ".nc",
            "_%s_%s.nc" % (config["Ini_options"]["input_reader"], ini_date),
        )

        # Handle initial time
        scrumt, oceant, tstart, tend = handle_time_ini(config)

        # Create netcdf file

        # Global attributes
        nc = netcdf.Dataset(ini_filename, "w", format="NETCDF4")
        nc.created = datetime.now().isoformat()
        nc.type = "CROCO initial file produced by %s" % created_by
        nc.Input_data_type = config["Ini_options"]["input_reader"]
        nc.grd_file = config["Files"]["croco_grd"]
        nc.hc = self.ini.hc
        nc.theta_s = self.ini.theta_s
        nc.theta_b = self.ini.theta_b
        nc.Tcline = self.ini.hc  # hc and Tcline ??
        nc.Cs_r = self.ini.Cs_r()
        nc.Cs_w = self.ini.Cs_w()
        nc.VertCoordType = "NEW"

        # Dimensions
        nc.createDimension("xi_rho", self.ini.grid.lon.shape[1])
        nc.createDimension("xi_u", self.ini.grid.lon.shape[1] - 1)
        nc.createDimension("eta_rho", self.ini.grid.lon.shape[0])
        nc.createDimension("eta_v", self.ini.grid.lon.shape[0] - 1)
        nc.createDimension("s_rho", self.ini.N)
        nc.createDimension("s_w", self.ini.N + 1)
        nc.createDimension("time", None)
        nc.createDimension("one", 1)

        # Create the variables and write...
        # sigma parameters
        nc.createVariable("theta_s", "f", ("one"), zlib=True)
        nc.variables["theta_s"].long_name = "S-coordinate surface control parameter"
        nc.variables["theta_s"].units = "nondimensional"
        nc.variables["theta_s"][:] = self.ini.theta_s

        nc.createVariable("theta_b", "f", ("one"), zlib=True)
        nc.variables["theta_b"].long_name = "S-coordinate bottom control parameter"
        nc.variables["theta_b"].units = "nondimensional"
        nc.variables["theta_b"][:] = self.ini.theta_b

        nc.createVariable("Tcline", "f", ("one"), zlib=True)
        nc.variables["Tcline"].long_name = "S-coordinate surface/bottom layer width"
        nc.variables["Tcline"].units = "meters"
        nc.variables["Tcline"][:] = self.ini.hc

        nc.createVariable("hc", "f", ("one"), zlib=True)
        nc.variables["hc"].long_name = "S-coordinate parameter, critical depth"
        nc.variables["hc"].units = "meters"
        nc.variables["hc"][:] = self.ini.hc

        nc.createVariable("s_rho", "f8", ("s_rho"))
        nc.variables["s_rho"].long_name = "S-coordinate at RHO-points"
        nc.variables["s_rho"].units = "nondimensional"
        nc.variables["s_rho"].valid_min = -1.0
        nc.variables["s_rho"].valid_max = 0.0
        nc.variables["s_rho"][:] = self.ini.s_rho()

        nc.createVariable("Cs_rho", "f8", ("s_rho"), zlib=True)
        nc.variables[
            "Cs_rho"
        ].long_name = "S-coordinate stretching curves at RHO-points"
        nc.variables["Cs_rho"].units = "nondimensional"
        nc.variables["Cs_rho"].valid_min = -1.0
        nc.variables["Cs_rho"].valid_max = 0.0
        nc.variables["Cs_rho"][:] = self.ini.Cs_r()

        nc.createVariable("Cs_w", "f8", ("s_w"), zlib=True)
        nc.variables["Cs_w"].long_name = "S-coordinate stretching curves at w-points"
        nc.variables["Cs_w"].units = "nondimensional"
        nc.variables["Cs_w"].valid_min = -1.0
        nc.variables["Cs_w"].valid_max = 0.0
        nc.variables["Cs_w"][:] = self.ini.Cs_w()

        # time
        nc.createVariable("ocean_time", "f8", ("time"), zlib=True)
        nc.variables["ocean_time"].long_name = "time since initialization"
        nc.variables["ocean_time"].units = "seconds"
        nc.variables["ocean_time"][:] = oceant

        nc.createVariable("scrum_time", "f8", ("time"), zlib=True)
        nc.variables["scrum_time"].long_name = "time since initialization"
        nc.variables["scrum_time"].units = "seconds since %s-%s-%s %s:00:00" % (
            config["Time_origin"]["Yorig"],
            f"{config['Time_origin']['Morig']:02d}",
            f"{config['Time_origin']['Dorig']:02d}",
            f"{config['Time_origin']['Horig']:02d}",
        )
        # nc.variables["scrum_time"].units = "seconds"
        nc.variables["scrum_time"][:] = scrumt

        nc.createVariable("tstart", "f8", ("one"), zlib=True)
        nc.variables["tstart"].long_name = "start processing day"
        nc.variables["tstart"].units = "days"
        nc.variables["tstart"][:] = tstart

        nc.createVariable("tend", "f8", ("one"), zlib=True)
        nc.variables["tend"].long_name = "end processing day"
        nc.variables["tend"].units = "days"
        nc.variables["tend"][:] = tend

        # dictionary for the prognostic variables
        prog_vars = OrderedDict()
        prog_vars["u"] = ["u3d", "initial u-momentum component", "meters second-1"]
        prog_vars["v"] = ["v3d", "initial v-momentum component", "meters second-1"]
        prog_vars["ubar"] = [
            "u2d",
            "initial vertically integrated u-momentum component",
            "meters second-1",
        ]
        prog_vars["vbar"] = [
            "v2d",
            "initial vertically integrated v-momentum component",
            "meters second-1",
        ]
        prog_vars["zeta"] = ["rho2d", "initial sea surface height", "meters"]
        for trc in config["Ini_options"]["tracers"]:
            if trc == "temp":
                prog_vars["temp"] = [
                    "rho3d",
                    "initial potential temperature",
                    "Celsius",
                ]
            elif trc == "salt":
                prog_vars["salt"] = ["rho3d", "initial salinity", "psu"]
            else:
                prog_vars[trc] = ["rho3d", "", ""]

        for varname, value in zip(prog_vars.keys(), prog_vars.values()):
            if "rho3d" in value[0]:
                dims = ("time", "s_rho", "eta_rho", "xi_rho")

            elif "u3d" in value[0]:
                dims = ("time", "s_rho", "eta_rho", "xi_u")

            elif "v3d" in value[0]:
                dims = ("time", "s_rho", "eta_v", "xi_rho")

            elif "u2d" in value[0]:
                dims = ("time", "eta_rho", "xi_u")

            elif "v2d" in value[0]:
                dims = ("time", "eta_v", "xi_rho")

            elif "rho2d" in value[0]:
                dims = ("time", "eta_rho", "xi_rho")

            else:
                raise ValueError("Unrecognized dimension key encountered")

            nc.createVariable(varname, "f8", dims, zlib=True)  # fill_value=fillval
            nc.variables[varname].long_name = value[1]
            nc.variables[varname].units = value[2]

        nc.variables["zeta"][0, :, :] = self.ini.zeta * self.ini.grid.maskr
        for tracer in config["Ini_options"]["tracers"]:
            nc.variables[tracer][0, :, :, :] = (
                getattr(self.ini, tracer) * self.ini.mask3d()
            )

        nc.variables["u"][0, :, :, :] = self.ini.u * self.ini.umask3d()
        nc.variables["v"][0, :, :, :] = self.ini.v * self.ini.vmask3d()
        nc.variables["ubar"][0, :, :] = self.ini.ubar * self.ini.grid.umask
        nc.variables["vbar"][0, :, :] = self.ini.vbar * self.ini.grid.vmask

        nc.close()

    def create_bry_nc(
        self,
        filename,
        grdobj,
        obc_dict,
        cycle,
        created_by="make_bdy.py",
        tracers=["temp", "salt"],
    ):  # fillval
        # Global attributes
        nc = netcdf.Dataset(filename, "w", format="NETCDF4")
        nc.created = datetime.now().isoformat()
        nc.type = "CROCO boundary file produced by %s" % created_by
        nc.grd_file = grdobj.grid_file
        nc.hc = grdobj.hc
        nc.theta_s = grdobj.theta_s
        nc.theta_b = grdobj.theta_b
        nc.Tcline = grdobj.hc
        nc.Cs_r = grdobj.Cs_r()
        nc.Cs_w = grdobj.Cs_w()
        nc.VertCoordType = "NEW"

        # Dimensions
        nc.createDimension("xi_rho", grdobj.lon.shape[1])
        nc.createDimension("xi_u", grdobj.lon.shape[1] - 1)
        nc.createDimension("eta_rho", grdobj.lon.shape[0])
        nc.createDimension("eta_v", grdobj.lon.shape[0] - 1)
        nc.createDimension("s_rho", grdobj.N)
        nc.createDimension("s_w", grdobj.N + 1)
        nc.createDimension("bry_time", None)
        nc.createDimension("one", 1)

        # Create the variables and write...
        nc.createVariable("theta_s", "f", ("one"))
        nc.variables["theta_s"].long_name = "S-coordinate surface control parameter"
        nc.variables["theta_s"].units = "nondimensional"
        nc.variables["theta_s"][:] = grdobj.theta_s

        nc.createVariable("theta_b", "f", ("one"))
        nc.variables["theta_b"].long_name = "S-coordinate bottom control parameter"
        nc.variables["theta_b"].units = "nondimensional"
        nc.variables["theta_b"][:] = grdobj.theta_b

        nc.createVariable("Tcline", "f", ("one"))
        nc.variables["Tcline"].long_name = "S-coordinate surface/bottom layer width"
        nc.variables["Tcline"].units = "meters"
        nc.variables["Tcline"][:] = grdobj.hc

        nc.createVariable("hc", "f", ("one"))
        nc.variables["hc"].long_name = "S-coordinate parameter, critical depth"
        nc.variables["hc"].units = "meters"
        nc.variables["hc"][:] = grdobj.hc

        nc.createVariable("s_rho", "f8", ("s_rho"))
        nc.variables["s_rho"].long_name = "S-coordinate at RHO-points"
        nc.variables["s_rho"].units = "nondimensional"
        nc.variables["s_rho"].valid_min = -1.0
        nc.variables["s_rho"].valid_max = 0.0
        nc.variables["s_rho"][:] = grdobj.s_rho()

        nc.createVariable("Cs_rho", "f8", ("s_rho"))
        nc.variables[
            "Cs_rho"
        ].long_name = "S-coordinate stretching curves at RHO-points"
        nc.variables["Cs_rho"].units = "nondimensional"
        nc.variables["Cs_rho"].valid_min = -1.0
        nc.variables["Cs_rho"].valid_max = 0.0
        nc.variables["Cs_rho"][:] = grdobj.Cs_r()

        nc.createVariable("Cs_w", "f8", ("s_w"))
        nc.variables["Cs_w"].long_name = "S-coordinate stretching curves at w-points"
        nc.variables["Cs_w"].units = "nondimensional"
        nc.variables["Cs_w"].valid_min = -1.0
        nc.variables["Cs_w"].valid_max = 0.0
        nc.variables["Cs_w"][:] = grdobj.Cs_w()

        nc.createVariable("bry_time", "f8", ("bry_time"), zlib=True)
        nc.variables["bry_time"].long_name = "time for boundary data"
        nc.variables["bry_time"].units = "days"

        # dictionary for the prognostic variables
        prog_vars = OrderedDict()
        prog_vars["u_"] = ["u2", " boundary u-momentum component", "meters second-1"]
        prog_vars["v_"] = ["v2", " boundary v-momentum component", "meters second-1"]
        prog_vars["ubar_"] = [
            "u1",
            " boundary vertically integrated u-momentum component",
            "meters second-1",
        ]
        prog_vars["vbar_"] = [
            "v1",
            " boundary vertically integrated v-momentum component",
            "meters second-1",
        ]
        prog_vars["zeta_"] = ["rho1", " boundary sea surface height", "meters"]
        for trc in tracers:
            if trc == "temp":
                prog_vars["temp_"] = [
                    "rho2",
                    " boundary potential temperature",
                    "Celsius",
                ]
            elif trc == "salt":
                prog_vars["salt_"] = ["rho2", " boundary salinity", "psu"]
            else:
                prog_vars[f"{trc}_"] = ["rho2", "", ""]

        # Loop over boundary
        for boundary, flag in zip(obc_dict.keys(), obc_dict.values()):
            if flag:
                varlabel = "%sern" % boundary
                for key, value in zip(prog_vars.keys(), prog_vars.values()):
                    if "rho2" in value[0]:
                        if boundary == "east" or boundary == "west":
                            dims = ("bry_time", "s_rho", "eta_rho")
                        elif boundary == "south" or boundary == "north":
                            dims = ("bry_time", "s_rho", "xi_rho")
                    elif "u2" in value[0]:
                        if boundary == "south" or boundary == "north":
                            dims = ("bry_time", "s_rho", "xi_u")
                        else:
                            dims = ("bry_time", "s_rho", "eta_rho")
                    elif "v2" in value[0]:
                        if boundary == "east" or boundary == "west":
                            dims = ("bry_time", "s_rho", "eta_v")
                        else:
                            dims = ("bry_time", "s_rho", "xi_rho")
                    elif "u1" in value[0]:
                        if boundary == "south" or boundary == "north":
                            dims = ("bry_time", "xi_u")
                        else:
                            dims = ("bry_time", "eta_rho")
                    elif "v1" in value[0]:
                        if boundary == "east" or boundary == "west":
                            dims = ("bry_time", "eta_v")
                        else:
                            dims = ("bry_time", "xi_rho")
                    elif "rho1" in value[0]:
                        if boundary == "east" or boundary == "west":
                            dims = ("bry_time", "eta_rho")
                        elif boundary == "south" or boundary == "north":
                            dims = ("bry_time", "xi_rho")
                    else:
                        raise ValueError("Unrecognized dimension key encountered")

                    varname = "".join((key, "%s" % boundary))
                    nc.createVariable(varname, "f8", dims, zlib=True)
                    nc.variables[varname].long_name = varlabel + value[1]
                    nc.variables[varname].units = value[2]

        nc.close()

    def save_grid_nc(self):
        """
        Create and save a new CROCO grid file
        """
        #        prt_grd=[AGRIF,prt_file,coef,imi,imax,jmin,jmax]
        # if prt_grd is not None:
        #    if prt_grd[0]:  # Means we are in AGRIF
        #        lev = prt_grd[1][-1]
        #        if not lev.isnumeric():
        #            grid_name = "croco_grd.nc.1"
        #            output_file = output_file + grid_name
        #        else:
        #            grid_name = prt_grd[1][0:-1] + str(int(lev) + 1)
        #            output_file = grid_name

        config = self.config
        outputs = self.grid
        if "Agrif" in config:
            prt_grd = [
                True,
                config["Files"]["parent_grid"],
                config["Agrif"]["coef"],
                config["Agrif"]["imin"],
                config["Agrif"]["imax"],
                config["Agrif"]["jmin"],
                config["Agrif"]["jmax"],
            ]
        else:
            prt_grd = None
        output_file = config["Files"]["output_file"]

        nc = netcdf.Dataset(output_file, "w", format="NETCDF4")

        # create global variables
        nc.created = datetime.now().isoformat()
        nc.type = "CROCO grid file produced by easygrid_python.py"
        nc.createDimension("one", 1)

        if prt_grd is not None and prt_grd[0]:  # AGRIF case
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
            nc.nx = np.int32(config["Grid"]["nx"])
            nc.ny = np.int32(config["Grid"]["ny"])
            nc.size_x = config["Grid"]["size_x"]
            nc.size_y = config["Grid"]["size_y"]
            nc.tra_lon = config["Grid"]["tra_lon"]
            nc.tra_lat = config["Grid"]["tra_lat"]
            nc.rotation = config["Grid"]["rot"]

            # create dimensions
            nc.createDimension("xi_rho", config["Grid"]["nx"] + 2)
            nc.createDimension("eta_rho", config["Grid"]["ny"] + 2)
            nc.createDimension("xi_u", config["Grid"]["nx"] + 1)
            nc.createDimension("eta_v", config["Grid"]["ny"] + 1)
            nc.createDimension("xi_psi", config["Grid"]["nx"] + 1)
            nc.createDimension("eta_psi", config["Grid"]["ny"] + 1)

            nc.createVariable("xl", "f8", ("one"))
            nc.variables["xl"].long_name = "domain length in the XI-direction"
            nc.variables["xl"].units = "meters"
            nc.variables["xl"][:] = config["Grid"]["size_x"] * 1000

            nc.createVariable("el", "f8", ("one"))
            nc.variables["el"].long_name = "domain length in the ETA-direction"
            nc.variables["el"].units = "meters"
            nc.variables["el"][:] = config["Grid"]["size_y"] * 1000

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
        if prt_grd is not None and prt_grd[0]:
            nc.variables["lon_psi"][:] = outputs.lonp
        else:
            nc.variables["lon_psi"][:] = outputs.lonp[1:-1, 1:-1]

        nc.createVariable("lat_psi", "f8", ("eta_psi", "xi_psi"))
        nc.variables["lat_psi"].long_name = "latitude of PSI-points"
        nc.variables["lat_psi"].units = "degree_north"
        if prt_grd is not None and prt_grd[0]:
            nc.variables["lat_psi"][:] = outputs.latp
        else:
            nc.variables["lat_psi"][:] = outputs.latp[1:-1, 1:-1]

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

        if prt_grd is not None and prt_grd[0]:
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

        if prt_grd is not None and prt_grd[0]:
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

    def create_tide_nc(
        self, filename, grdobj, created_by="make_tides.py", cur=False, pot=False
    ):
        # Global attributes
        nc = netcdf.Dataset(filename, "w", format="NETCDF4")
        nc.created = datetime.now().isoformat()
        nc.type = "CROCO tide file produced by %s" % created_by

        # Dimensions
        nc.createDimension("xi_rho", grdobj.lon.shape[1])
        nc.createDimension("eta_rho", grdobj.lon.shape[0])
        nc.createDimension("tide_period", None)

        # Create the variables and write...
        nc.createVariable("tide_period", "f8", ("tide_period"))
        nc.variables["tide_period"].long_name = "Tide angular period"
        nc.variables["tide_period"].units = "Hours"

        nc.createVariable("tide_Ephase", "f8", ("tide_period", "eta_rho", "xi_rho"))
        nc.variables["tide_Ephase"].long_name = "Tidal elevation phase angle"
        nc.variables["tide_Ephase"].units = "Degrees"

        nc.createVariable("tide_Eamp", "f8", ("tide_period", "eta_rho", "xi_rho"))
        nc.variables["tide_Eamp"].long_name = "Tidal elevation amplitude"
        nc.variables["tide_Eamp"].units = "Meter"

        if cur:
            nc.createVariable("tide_Cmin", "f8", ("tide_period", "eta_rho", "xi_rho"))
            nc.variables[
                "tide_Cmin"
            ].long_name = "Tidal current ellipse semi-minor axis"
            nc.variables["tide_Cmin"].units = "m.s-1"

            nc.createVariable("tide_Cmax", "f8", ("tide_period", "eta_rho", "xi_rho"))
            nc.variables[
                "tide_Cmax"
            ].long_name = "Tidal current, ellipse semi-major axis"
            nc.variables["tide_Cmax"].units = "m.s-1"

            nc.createVariable("tide_Cangle", "f8", ("tide_period", "eta_rho", "xi_rho"))
            nc.variables["tide_Cangle"].long_name = "Tidal current inclination angle"
            nc.variables["tide_Cangle"].units = "Degrees"

            nc.createVariable("tide_Cphase", "f8", ("tide_period", "eta_rho", "xi_rho"))
            nc.variables["tide_Cphase"].long_name = "Tidal current phase angle"
            nc.variables["tide_Cphase"].units = "Meter"

        if pot:
            nc.createVariable("tide_Pamp", "f8", ("tide_period", "eta_rho", "xi_rho"))
            nc.variables["tide_Pamp"].long_name = "Tidal potential amplitude"
            nc.variables["tide_Pamp"].units = "Meter"

            nc.createVariable("tide_Pphase", "f8", ("tide_period", "eta_rho", "xi_rho"))
            nc.variables["tide_Pphase"].long_name = "Tidal potential phase angle"
            nc.variables["tide_Pphase"].units = "Degrees"

        nc.close()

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
