# ==============================================================================
# Adapted and extended from original work by Mathieu Le Corre (SHOM)
# ==============================================================================

__author__ = "Thibault Delahaye"
__email__ = "thibault.delahaye@ird.fr"
__date__ = "2025-06"
__license__ = "GPL3"

"""
Based on original work by:
Mathieu Le Corre <mathieu.le.corre@shom.fr>, SHOM, 2023
"""

# ==============================================================================
# === Dependencies ===
# ==============================================================================

# Import standard modules
import os
import sys
from datetime import datetime
from dateutil.relativedelta import relativedelta

# Local libraries
sys.path.extend(["./Modules/", "./Readers/", "./Modules/graphicUI_tools/"])
import croco_class as Croco
import tools_make_river as riv_tools

# Third-Party Library Imports
import numpy as np
import xarray as xr
import cftime
import netCDF4 as netcdf
import matplotlib.pyplot as plt
from matplotlib.dates import date2num

# IPython / Jupyter Widgets and Display
import ipywidgets as widgets
from ipywidgets import (
    Dropdown,
    IntText,
    FloatText,
    Button,
    HBox,
    VBox,
    Output,
    ToggleButton,
)
from IPython.display import display, clear_output

# File and Pattern Handling
import glob


# ==============================================================================
# === Functions ===
# ==============================================================================
def load_river_data(river_config):
    """
    Load and process river configuration from river_config dictionary.
    Returns all key variables separately.
    """

    # Dates
    Yorig = int(river_config["DATES"]["Yorig"])
    Ystart = int(river_config["DATES"]["Ystart"])
    Mstart = int(river_config["DATES"]["Mstart"])
    Yend = int(river_config["DATES"]["Yend"])
    Mend = int(river_config["DATES"]["Mend"])

    # Input data
    input_dir = river_config["INPUT_DATA"]["input_dir"]
    input_file = river_config["INPUT_DATA"]["input_file"]
    Crange = int(river_config["INPUT_DATA"]["Crange"])

    # CROCO config
    croco_dir = river_config["CROCO_FILES"]["croco_dir"]
    croco_grd = river_config["CROCO_FILES"]["croco_grd"]

    # Output config
    river_filename = river_config["RIVER_OUTPUT"]["river_filename"]
    river_file_format = river_config["RIVER_OUTPUT"]["river_file_format"]
    rivers_cyl = float(river_config["RIVER_OUTPUT"]["rivers_cyl"])
    rivers_output_frequency = river_config["RIVER_OUTPUT"]["rivers_output_frequency"]

    add_ts = False  # Script does not handle temperature/salinity yet

    # Handle time
    time_units = f"days since {Yorig}-01-01"
    # rstr = datetime(Ystart, Mstart, 1, 0, 0, 0)
    # rend = datetime(Yend, Mend, 1, 12, 0, 0) + relativedelta(months=1, days=-1)
    rstr = datetime(Ystart, Mstart, 1, 0, 0, 0)
    rend = datetime(Yend, Mend, 1, 12, 0, 0) + relativedelta(months=1, days=-1)

    # Load CROCO grid
    crocogrd = Croco.CROCO_grd(croco_dir + croco_grd)
    geolim = [
        crocogrd.lonmin(),
        crocogrd.lonmax(),
        crocogrd.latmin(),
        crocogrd.latmax(),
    ]

    # Read river input file
    data = np.genfromtxt(input_file, dtype=str, comments="#")
    if data.ndim == 1:
        data = data.reshape((1, 3))

    if data.ndim == 0 or data.shape[1] != 3:
        raise ValueError("Input file must have 3 columns: river_file lon lat")

    list_river_files = np.array([x[0] for x in data])
    lon_river = []
    lat_river = []

    for x in data:
        try:
            lon_river.append(float(x[1]))
        except:
            lon_river.append(np.nan)
        try:
            lat_river.append(float(x[2]))
        except:
            lat_river.append(np.nan)

    lon_river = np.array(lon_river)
    lat_river = np.array(lat_river)

    # Read river data
    river_obs = riv_tools.read_river(
        list_river_files,
        lon_river,
        lat_river,
        rstr,
        rend,
        time_units,
        geolim=geolim,
        Crange=Crange,
    )

    # Get default indexes on grid
    river_obs = riv_tools.get_river_index(river_obs, crocogrd)

    # Fill full period
    river_ext = riv_tools.fill_period(
        river_obs, rstr, rend, time_units, rivers_output_frequency
    )

    #   """   return (
    #         Yorig, rstr, rend, time_units, river_obs, river_ext,
    #         crocogrd, geolim, list_river_files, lon_river, lat_river,
    #         river_filename, rivers_cyl, rivers_output_frequency
    #     ) """

    return (
        Yorig,
        Ystart,
        Mstart,
        Yend,
        Mend,
        rstr,
        rend,
        time_units,
        input_dir,
        input_file,
        Crange,
        croco_dir,
        croco_grd,
        crocogrd,
        geolim,
        river_filename,
        river_file_format,
        rivers_cyl,
        rivers_output_frequency,
        add_ts,
        list_river_files,
        lon_river,
        lat_river,
        river_obs,
        river_ext,
    )


# ----#


def generate_river_netcdf(
    Ystart,
    Mstart,
    Yend,
    rend,
    river_file_format,
    river_ext,
    river_filename,
    croco_dir,
    crocogrd,
    add_ts,
    time_units,
):
    """
    Generate river NetCDF files in MONTHLY, YEARLY, or FULL mode.

    Parameters:
    -----------
    Ystart : int
        Start year
    Mstart : int
        Start month
    Yend : int
        End year
    rend : datetime
        End datetime
    river_file_format : str
        File splitting mode: 'MONTHLY', 'YEARLY', or 'FULL'
    river_ext : dict
        Dictionary of river data with keys and 'time', 'flow', optionally 'temp' and 'salt'
    river_filename : str
        Base filename for output
    croco_dir : str
        Directory where output files are saved
    crocogrd : any
        CROCO grid object
    add_ts : bool
        Whether to include temperature and salinity
    time_units : str
        Time units for NetCDF (e.g., 'days since ...')
    """

    startloc = datetime(Ystart, Mstart, 1)

    if river_file_format.upper() == "MONTHLY":
        endloc = startloc + relativedelta(months=1)
    elif river_file_format.upper() == "YEARLY":
        if startloc.year == int(Yend):
            endloc = rend.replace(tzinfo=None)
        else:
            endloc = datetime(
                int(startloc[:4]) + 1, 1, 1
            )  # startloc au lieu de start_date inexistante
    elif river_file_format.upper() == "FULL":
        endloc = rend.replace(tzinfo=None)
    else:
        print(
            f'\n Output file format "{river_file_format}" is not supported. Please change it to MONTHLY, YEARLY or FULL'
        )
        sys.exit()

    while date2num(endloc) <= date2num(rend):
        loc_time = river_ext[list(river_ext.keys())[0]]["time"]
        ind = np.where(
            (loc_time >= cftime.date2num(startloc, time_units))
            & (loc_time <= cftime.date2num(endloc, time_units))
        )

        if len(ind[0]) == 0:
            sys.exit(f"Data missing for range {startloc} to {endloc}")

        dtmin, dtmax = np.min(ind), np.max(ind)

        tmp_date = datetime.strptime(str(startloc), "%Y-%m-%d %H:%M:%S")
        if river_file_format.upper() == "MONTHLY":
            river_outname = croco_dir + river_filename.replace(
                ".nc", f"_Y{tmp_date.year}M{tmp_date.month:02d}.nc"
            )
        elif river_file_format.upper() == "YEARLY":
            river_outname = croco_dir + river_filename.replace(
                ".nc", f"_Y{tmp_date.year}.nc"
            )
        elif river_file_format.upper() == "FULL":
            river_outname = croco_dir + river_filename

        Croco.CROCO.create_river_nc(
            None, river_outname, crocogrd, len(river_ext.keys()), add_ts
        )

        dtmin -= 1
        dtmax += 1

        with netcdf.Dataset(river_outname, "a") as nc:
            nc.variables["qbar_time"][:] = loc_time[dtmin : dtmax + 1]
            nc.variables["qbar_time"].units = time_units

            if add_ts:
                nc.variables["temp_time"][:] = loc_time[dtmin : dtmax + 1]
                nc.variables["temp_time"].units = time_units
                nc.variables["salt_time"][:] = loc_time[dtmin : dtmax + 1]
                nc.variables["salt_time"].units = time_units

            for ir, r in enumerate(river_ext):
                nc.variables["runoff_name"][ir] = r
                nc["Qbar"][ir] = river_ext[r]["flow"][dtmin : dtmax + 1]
                if add_ts:
                    nc["temp_src"][ir] = river_ext[r]["temp"][dtmin : dtmax + 1]
                    nc["salt_src"][ir] = river_ext[r]["salt"][dtmin : dtmax + 1]

        # Prepare next loop
        startloc = endloc
        if river_file_format.upper() == "MONTHLY":
            endloc = startloc + relativedelta(months=1)
        elif river_file_format.upper() == "YEARLY":
            if startloc == rend:
                endloc = startloc + relativedelta(days=1)
            elif startloc.year == int(Yend):
                endloc = rend.replace(tzinfo=None)
            else:
                endloc = datetime(startloc.year + 1, 1, 1)
        elif river_file_format.upper() == "FULL":
            endloc = startloc + relativedelta(days=1)

        print("Finished writing:", river_outname)

    # --- Write runoff file for croco.in ----------------------------------
    riv_tools.write_croco_in(
        river_ext, croco_dir, river_filename, filw="for_croco_in.txt"
    )


# ==============================================================================
# === Widget Definitions ===
# ==============================================================================


def setup_river_widgets():
    """
    Widget interface to configure river forcing parameters,
    save to config file, and return values as a dictionary.
    """

    import ipywidgets as widgets
    from ipywidgets import VBox, HBox
    from IPython.display import display, clear_output
    import IPython
    import configparser

    saved_config = {}

    # --- Widgets ---
    Yorig = widgets.IntText(description="Year Origin:", value=2013)
    Ystart = widgets.IntText(description="Start Year:", value=2013)
    Mstart = widgets.IntText(description="Start Month:", value=1)
    Yend = widgets.IntText(description="End Year:", value=2013)
    Mend = widgets.IntText(description="End Month:", value=3)

    input_dir = widgets.Text(description="Input Dir:", value="./")
    input_file = widgets.Text(description="Input File:", value="river_list.txt")
    Crange = widgets.IntText(description="Coast Mask Range:", value=3)

    croco_dir = widgets.Text(description="CROCO Dir:", value="../../CROCO_FILES/")
    croco_grd = widgets.Text(description="Grid File:", value="croco_grd.nc")

    river_filename = widgets.Text(description="River File:", value="croco_runoff.nc")
    river_file_format = widgets.Dropdown(
        description="File Format:",
        options=["MONTHLY", "YEARLY", "FULL"],
        value="MONTHLY",
    )
    rivers_cyl = widgets.FloatText(description="Cycle:", value=0.0)
    rivers_output_frequency = widgets.Dropdown(
        description="Output Freq:",
        options=["HOURLY", "DAILY", "MONTHLY"],
        value="DAILY",
    )

    save_button = widgets.Button(description="Save River Settings")
    output = widgets.Output()

    load_button = widgets.Button(description="Load River Settings")

    def load_values(b):
        nonlocal saved_config
        config = configparser.ConfigParser()
        if os.path.exists("rivers.nml"):
            config.read("rivers.nml")
            try:
                Yorig.value = int(config["DATES"]["Yorig"])
                Ystart.value = int(config["DATES"]["Ystart"])
                Mstart.value = int(config["DATES"]["Mstart"])
                Yend.value = int(config["DATES"]["Yend"])
                Mend.value = int(config["DATES"]["Mend"])

                input_dir.value = config["INPUT_DATA"]["input_dir"]
                input_file.value = config["INPUT_DATA"]["input_file"]
                Crange.value = int(config["INPUT_DATA"]["Crange"])

                croco_dir.value = config["CROCO_FILES"]["croco_dir"]
                croco_grd.value = config["CROCO_FILES"]["croco_grd"]

                river_filename.value = config["RIVER_OUTPUT"]["river_filename"]
                river_file_format.value = config["RIVER_OUTPUT"]["river_file_format"]
                rivers_cyl.value = float(config["RIVER_OUTPUT"]["rivers_cyl"])
                rivers_output_frequency.value = config["RIVER_OUTPUT"][
                    "rivers_output_frequency"
                ]

                # Mettre à jour le dictionnaire et l'injecter dans l'espace global
                saved_config = {
                    "DATES": {
                        "Yorig": Yorig.value,
                        "Ystart": Ystart.value,
                        "Mstart": Mstart.value,
                        "Yend": Yend.value,
                        "Mend": Mend.value,
                    },
                    "INPUT_DATA": {
                        "input_dir": input_dir.value,
                        "input_file": input_file.value,
                        "Crange": Crange.value,
                    },
                    "CROCO_FILES": {
                        "croco_dir": croco_dir.value,
                        "croco_grd": croco_grd.value,
                    },
                    "RIVER_OUTPUT": {
                        "river_filename": river_filename.value,
                        "river_file_format": river_file_format.value,
                        "rivers_cyl": rivers_cyl.value,
                        "rivers_output_frequency": rivers_output_frequency.value,
                    },
                }

                # globals()["river_config"] = saved_config
                IPython.get_ipython().user_global_ns["river_config"] = saved_config

                with output:
                    clear_output()
                    print("📂 Parameters loaded from 'rivers.nml'.")
            except Exception as e:
                with output:
                    clear_output()
                    print("⚠️ Failed to load config:", e)
        else:
            with output:
                clear_output()
                print("⚠️ No config file found.")

    load_button.on_click(load_values)

    def save_values(b):
        nonlocal saved_config

        if (Yend.value < Ystart.value) or (
            Ystart.value == Yend.value and Mend.value < Mstart.value
        ):
            with output:
                clear_output()
                print("❌ Error: End date must be after start date.")
            return

        saved_config = {
            "DATES": {
                "Yorig": Yorig.value,
                "Ystart": Ystart.value,
                "Mstart": Mstart.value,
                "Yend": Yend.value,
                "Mend": Mend.value,
            },
            "INPUT_DATA": {
                "input_dir": input_dir.value,
                "input_file": input_file.value,
                "Crange": Crange.value,
            },
            "CROCO_FILES": {"croco_dir": croco_dir.value, "croco_grd": croco_grd.value},
            "RIVER_OUTPUT": {
                "river_filename": river_filename.value,
                "river_file_format": river_file_format.value,
                "rivers_cyl": rivers_cyl.value,
                "rivers_output_frequency": rivers_output_frequency.value,
            },
        }

        # Save to .nml
        config = configparser.ConfigParser()
        for section, params in saved_config.items():
            config[section] = {k: str(v) for k, v in params.items()}

        with open("rivers.nml", "w") as configfile:
            config.write(configfile)

        with output:
            clear_output()
            print("✅ River settings saved to 'rivers.nml'.")
            print("📦 Dictionary `river_config` is now available for use.")

        # Inject in global namespace (optional but useful in Jupyter)
        # globals()["river_config"] = saved_config
        IPython.get_ipython().user_global_ns["river_config"] = saved_config

    save_button.on_click(save_values)

    display(
        VBox(
            [
                widgets.Label(value="Date Settings"),
                HBox([Yorig, Ystart, Mstart, Yend, Mend]),
                widgets.Label(value="Input Data Information"),
                HBox([input_dir, input_file, Crange]),
                widgets.Label(value="CROCO File Information"),
                HBox([croco_dir, croco_grd]),
                widgets.Label(value="River File Output Settings"),
                HBox([river_filename, river_file_format]),
                HBox([rivers_cyl, rivers_output_frequency]),
                HBox([load_button, save_button]),
                output,
            ]
        )
    )


# ----#


def river_interface_all(
    river_ext, maskr, masku, maskv, lonr, lonu, lonv, latr, latu, latv
):

    def lonlat_to_m(lon, lat, xref, yref):
        """Compute distance (m) from all points in lon/lat to reference point xref/yref."""
        R = 6371000  # Earth radius in meters
        lon_rad = np.radians(lon)
        lat_rad = np.radians(lat)
        xref_rad = np.radians(xref)
        yref_rad = np.radians(yref)

        dlat = lat_rad - yref_rad
        dlon = lon_rad - xref_rad
        a = (
            np.sin(dlat / 2) ** 2
            + np.cos(lat_rad) * np.cos(yref_rad) * np.sin(dlon / 2) ** 2
        )
        c = 2 * np.arcsin(np.sqrt(a))
        return R * c

    output = Output()
    fig, ax = plt.subplots(figsize=(6, 6))

    river_dropdown = Dropdown(
        options=list(river_ext.keys()), description="River:", layout={"width": "250px"}
    )

    dsrc_input = IntText(description="dsrc:", layout={"width": "120px"})
    qbardir_input = FloatText(description="qbardir:", layout={"width": "160px"})
    delete_button = Button(
        description="❌ Delete", button_style="danger", layout={"width": "120px"}
    )
    mesh_toggle = ToggleButton(
        description="Show Mesh", value=False, layout={"width": "130px"}
    )
    add_point_toggle = ToggleButton(
        description="Add Point to River", value=False, layout={"width": "160px"}
    )
    delete_point_toggle = ToggleButton(
        description="🗑️ Delete Points", value=False, layout={"width": "160px"}
    )

    updating_flag = {"active": False}
    mesh_obj = {"quad": None}
    last_point_artists = {"point": None, "quiver": None}

    def plot_selected_river(river_name):
        ax.clear()
        if river_name not in river_ext:
            fig.canvas.draw()
            return

        r = river_ext[river_name]
        updating_flag["active"] = True
        dsrc_input.value = int(r["dsrc"])
        qbardir_input.value = float(r["qbardir"])
        updating_flag["active"] = False

        # Affichage du mesh
        quad = ax.pcolormesh(lonr, latr, maskr, zorder=0)
        mesh_obj["quad"] = quad

        # Affichage des points de la rivière
        if "points" in r:
            for pt_dict in r["points"]:
                lon = pt_dict["longitude"]
                lat = pt_dict["latitude"]
                dsrc = pt_dict["dsrc"]
                qbardir = pt_dict["qbardir"]
                ax.plot(lon, lat, "oc")
                if dsrc == 0:
                    ax.quiver(lon, lat, qbardir, 0)
                elif dsrc == 1:
                    ax.quiver(lon, lat, 0, qbardir)
        else:
            # Affiche le point unique par défaut
            ax.plot(r["longitude"], r["latitude"], "+g")

        # Affiche point unique "principal" pour remplacement
        ii, jj = int(r["ii"]), int(r["jj"])
        dsrc = int(r["dsrc"])
        qbardir = float(r["qbardir"])

        if dsrc == 0:
            pt = ax.plot(lonu[jj - 1, ii - 1], latu[jj - 1, ii - 1], "or")
            qv = ax.quiver(lonu[jj - 1, ii - 1], latu[jj - 1, ii - 1], [qbardir], [0])
        elif dsrc == 1:
            pt = ax.plot(lonv[jj - 1, ii - 1], latv[jj - 1, ii - 1], "or")
            qv = ax.quiver(lonv[jj - 1, ii - 1], latv[jj - 1, ii - 1], [0], [qbardir])
        else:
            pt, qv = None, None

        last_point_artists["point"] = pt
        last_point_artists["quiver"] = qv

        ax.set_title(f"{river_name}: dsrc={dsrc}, qbardir={qbardir}")
        fig.canvas.draw()

    def on_river_change(change):
        if change["type"] == "change" and change["name"] == "value":
            with output:
                plot_selected_river(change["new"])

    def on_value_change(change):
        if updating_flag["active"]:
            return
        river_name = river_dropdown.value
        if river_name is None:
            return

        # Mise à jour des valeurs globales
        river_ext[river_name]["dsrc"] = dsrc_input.value
        river_ext[river_name]["qbardir"] = qbardir_input.value

        # Mise à jour dans tous les points ajoutés s'ils existent
        points = river_ext[river_name].get("points", [])
        for pt in points:
            pt["dsrc"] = dsrc_input.value
            pt["qbardir"] = qbardir_input.value

        with output:
            plot_selected_river(river_name)

    def on_delete_clicked(b):
        river_name = river_dropdown.value
        if river_name in river_ext:
            del river_ext[river_name]
            river_dropdown.options = list(river_ext.keys())
            if river_ext:
                river_dropdown.value = list(river_ext.keys())[0]
            else:
                ax.clear()
                fig.canvas.draw()

    def on_mesh_toggle(change):
        if mesh_obj["quad"] is None:
            return
        if change["new"]:  # Show mesh with edges
            mesh_obj["quad"].remove()
            mesh_obj["quad"] = ax.pcolormesh(
                lonr, latr, maskr, edgecolor="black", lw=0.01, zorder=0
            )
        else:  # Hide mesh edges
            mesh_obj["quad"].remove()
            mesh_obj["quad"] = ax.pcolormesh(lonr, latr, maskr, zorder=0)
        fig.canvas.draw()

    def on_right_click(event):
        if event.button != 3 or river_dropdown.value is None:
            return
        river_name = river_dropdown.value
        r = river_ext[river_name]

        if event.xdata is None or event.ydata is None:
            return

        dist = lonlat_to_m(lonr, latr, event.xdata, event.ydata)
        jz, iz = np.where(dist == np.min(dist))
        jz = jz[0] + 1
        iz = iz[0] + 1

        dsrc = int(r["dsrc"])
        qbardir = float(r["qbardir"])

        if dsrc == 0:
            lon, lat = lonu[jz - 1, iz - 1], latu[jz - 1, iz - 1]
        elif dsrc == 1:
            lon, lat = lonv[jz - 1, iz - 1], latv[jz - 1, iz - 1]
        else:
            lon, lat = np.nan, np.nan

        if add_point_toggle.value:
            # Ajout multiple
            if "points" not in r:
                r["points"] = []

            r["points"].append(
                {
                    "ii": iz,
                    "jj": jz,
                    "longitude": lon,
                    "latitude": lat,
                    "dsrc": dsrc,
                    "qbardir": qbardir,
                }
            )

            ax.plot(lon, lat, "oc")
            if dsrc == 0:
                ax.quiver(lon, lat, qbardir, 0)
            elif dsrc == 1:
                ax.quiver(lon, lat, 0, qbardir)

            ax.set_title(f"{river_name}: {len(r['points'])} points added")
            fig.canvas.draw()

        elif delete_point_toggle.value:
            if "points" in r:
                for i, pt in enumerate(r["points"]):
                    if np.isclose(pt["longitude"], lon, atol=1e-4) and np.isclose(
                        pt["latitude"], lat, atol=1e-4
                    ):
                        r["points"].pop(i)
                        with output:
                            plot_selected_river(river_dropdown.value)
                        return

        else:
            # Mode remplacement (ancien comportement)
            r["ii"] = iz
            r["jj"] = jz
            r["longitude"] = lon
            r["latitude"] = lat

            if last_point_artists["point"]:
                for p in last_point_artists["point"]:
                    p.remove()
            if last_point_artists["quiver"]:
                last_point_artists["quiver"].remove()

            pt = ax.plot(lon, lat, "oc")
            if dsrc == 0:
                qv = ax.quiver(lon, lat, qbardir, 0)
            elif dsrc == 1:
                qv = ax.quiver(lon, lat, 0, qbardir)

            last_point_artists["point"] = pt
            last_point_artists["quiver"] = qv

            ax.set_title(f"{river_name}: dsrc={dsrc}, qbardir={qbardir}")
            fig.canvas.draw()

    # Connexion des événements
    river_dropdown.observe(on_river_change, names="value")
    dsrc_input.observe(on_value_change, names="value")
    qbardir_input.observe(on_value_change, names="value")
    delete_button.on_click(on_delete_clicked)
    mesh_toggle.observe(on_mesh_toggle, names="value")
    fig.canvas.mpl_connect("button_press_event", on_right_click)

    controls = HBox(
        [
            river_dropdown,
            dsrc_input,
            qbardir_input,
            delete_button,
            mesh_toggle,
            add_point_toggle,
            delete_point_toggle,
        ]
    )
    display(VBox([controls, output]))

    plot_selected_river(river_dropdown.value)


# ----#


def launch_river_modification_prompt(crocogrd, river_ext):
    """
    Launches a confirmation widget to optionally open the river editing interface.

    Parameters:
    -----------
    crocogrd : object
        CROCO grid object with attributes lon, lat, lonu, latu, lonv, latv, maskr, umask, vmask.
    river_ext : object
        River data or extension object used by the river_interface_all function.
    """

    # Extract necessary grid attributes
    lonr = crocogrd.lon
    latr = crocogrd.lat
    lonu = crocogrd.lonu
    latu = crocogrd.latu
    lonv = crocogrd.lonv
    latv = crocogrd.latv
    maskr = crocogrd.maskr
    masku = crocogrd.umask  # 0 = masked, 1 = unmasked
    maskv = crocogrd.vmask

    # Define widgets
    choice = widgets.RadioButtons(
        options=["Yes", "No"],
        description="Modify/delete rivers?",
        style={"description_width": "initial"},
    )

    validate_button = widgets.Button(description="Validate")
    output = widgets.Output()

    # Define callback
    def on_validate_clicked(b):
        with output:
            clear_output()
            if choice.value == "Yes":
                print("➡️ Launching the River Editing Interface...")
                river_interface_all(
                    river_ext, maskr, masku, maskv, lonr, lonu, lonv, latr, latu, latv
                )
            else:
                print("✅ No changes on rivers.")

    # Bind callback
    validate_button.on_click(on_validate_clicked)

    # Display the UI
    display(widgets.VBox([choice, validate_button, output]))


# --- #


def append_river_directions_to_nml(rivers_ext, nml_path="rivers.nml"):
    import configparser

    config = configparser.ConfigParser()
    config.read(nml_path)

    for river_name, river_data in rivers_ext.items():
        section_name = f"RIVER_DIRECTION_{river_name}"
        dsrc_val = int(river_data.get("dsrc", 0))
        qbardir_val = int(river_data.get("qbardir", 1))

        config[section_name] = {"dsrc": str(dsrc_val), "qbardir": str(qbardir_val)}

    with open(nml_path, "w") as configfile:
        config.write(configfile)

    print(f"✅ Added direction info for {len(rivers_ext)} river(s) to '{nml_path}'.")

    # --- #


# def update_rivers_ext_from_namelist(rivers_ext, filename="rivers.nml"):
#     import configparser

#     config = configparser.ConfigParser()
#     config.read(filename)

#     if "RIVERS_DIRECTION" not in config:
#         print("No RIVERS_DIRECTION section found in namelist.")
#         return rivers_ext  # No update

#     for river_name, dir_str in config["RIVERS_DIRECTION"].items():
#         # dir_str format: "dsrc: 0, qbardir: 1"
#         parts = dir_str.split(",")
#         dsrc = None
#         qbardir = None
#         for part in parts:
#             key_val = part.strip().split(":")
#             if len(key_val) == 2:
#                 key, val = key_val[0].strip(), key_val[1].strip()
#                 if key == "dsrc":
#                     dsrc = int(val)
#                 elif key == "qbardir":
#                     qbardir = int(val)

#         if river_name in rivers_ext:
#             if dsrc is not None:
#                 rivers_ext[river_name]["dsrc"] = dsrc
#             if qbardir is not None:
#                 rivers_ext[river_name]["qbardir"] = qbardir
#         else:
#             print(f"Warning: {river_name} not found in rivers_ext")

#     return rivers_ext


def update_rivers_ext_from_namelist(rivers_ext, filename="rivers.nml"):
    import configparser

    config = configparser.ConfigParser()
    config.read(filename)

    prefix = "RIVER_DIRECTION_"

    for section in config.sections():
        if section.startswith(prefix):
            river_name = section[len(prefix) :]  # Extrait 'river_0', 'river_1', etc.
            if river_name in rivers_ext:
                dsrc = config.getint(section, "dsrc", fallback=None)
                qbardir = config.getint(section, "qbardir", fallback=None)

                if dsrc is not None:
                    rivers_ext[river_name]["dsrc"] = dsrc
                if qbardir is not None:
                    rivers_ext[river_name]["qbardir"] = qbardir
            else:
                print(
                    f"Warning: Section {section} corresponds to '{river_name}' which is not in rivers_ext"
                )

    return rivers_ext


# --- #


def load_namelist(filename="rivers.nml"):
    import configparser

    config = configparser.ConfigParser()
    config.read(filename)

    config_dict = {}
    for section in config.sections():
        if section == "RIVERS_DIRECTION":
            config_dict[section] = {}
            for river_key, value in config[section].items():
                try:
                    parts = value.split(",")
                    d = {}
                    for part in parts:
                        k, v = part.strip().split(":")
                        d[k.strip()] = int(v.strip())
                    config_dict[section][river_key] = d
                except Exception as e:
                    print(f"⚠️ Failed to parse {river_key} in {section}: {e}")
        else:
            config_dict[section] = {}
            for key, val in config[section].items():
                if val.isdigit():
                    config_dict[section][key] = int(val)
                else:
                    try:
                        config_dict[section][key] = float(val)
                    except ValueError:
                        config_dict[section][key] = val
    return config_dict
