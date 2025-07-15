# --- Dependencies ---------------------------------------------------------
import os
import configparser
from IPython.display import display, clear_output
from ipywidgets import widgets, VBox, HBox, HTML, Accordion, Button, Output

# --- Functions ------------------------------------------------------------


def load_namelist(filename, parent_grid=False):
    """
    Load the namelist variables from the specified configuration file.

    Parameters:
    - filename (str): Path to the configuration file.
    - parent_grid (bool): Flag indicating if the Open_Boundary_Condition section should be read.

    Returns:
    - dict: A dictionary with the configuration parameters.
    """
    if not os.path.isfile(filename):
        raise FileNotFoundError(f"The file '{filename}' does not exist.")

    config = configparser.ConfigParser()
    config.read(filename)

    # Initialize the return dictionary
    params = {}

    # Load Grid section
    if "Grid" in config:
        grid = config["Grid"]
        try:
            params["tra_lon"] = float(grid.get("tra_lon", 0))
            params["tra_lat"] = float(grid.get("tra_lat", 0))
            params["size_x"] = int(grid.get("size_x", 0))
            params["size_y"] = int(grid.get("size_y", 0))
            params["nx"] = int(grid.get("nx", 0))
            params["ny"] = int(grid.get("ny", 0))
            params["rot"] = float(grid.get("rot", 0))
        except ValueError as e:
            raise ValueError(f"Error parsing 'Grid' section: {e}")

    # Load Smoothing section
    if "Smoothing_params" in config:
        depth = config["Smoothing_params"]
        try:
            params["hmin"] = float(depth.get("hmin", 0))
            params["hmax"] = float(depth.get("hmax", 0))
            params["interp_rad"] = int(depth.get("interp_rad", 0))
            params["rfact"] = float(depth.get("rfact", 0))
            params["smooth_meth"] = depth.get("smooth_meth", "default_method")
        except ValueError as e:
            raise ValueError(f"Error parsing 'Smoothing_params' section: {e}")

    # Load Files section
    if "Files" in config:
        files = config["Files"]
        params["topofile"] = files.get("topofile", "")
        params["shp_file"] = files.get("shp_file", "")
        params["output_file"] = files.get("output_file", "")

        if parent_grid:
            params["parent_grid"] = files.get("parent_grid", "")

    # Load Single Connect section
    if "Single_Connect" in config:
        single_connect = config["Single_Connect"]
        try:
            # params['sgl_connect'] = single_connect.getboolean('sgl_connect')
            # params['sgl_index1'] = int(single_connect.get('sgl_index1', 0))
            # params['sgl_index2'] = int(single_connect.get('sgl_index2', 0))
            sgl_connect = single_connect.getboolean("sgl_connect")
            sgl_index1 = int(single_connect.get("sgl_index1", 20))
            sgl_index2 = int(single_connect.get("sgl_index2", 20))
            params["sgl_connect"] = [sgl_connect, sgl_index1, sgl_index2]
        except ValueError as e:
            raise ValueError(f"Error parsing 'Single_Connect' section: {e}")

    # Load Open Boundary Condition section if parent_grid=True
    if parent_grid and "Open_Boundary_Condition" in config:
        open_boundary = config["Open_Boundary_Condition"]
        try:
            params["north"] = open_boundary.getboolean("north")
            params["south"] = open_boundary.getboolean("south")
            params["west"] = open_boundary.getboolean("west")
            params["east"] = open_boundary.getboolean("east")
            params["merging_area"] = int(open_boundary.get("merging_area", 5))
            # Read and process 'dirs'
            dirs_string = open_boundary.get("dirs", "")
            params["dirs"] = [
                d.strip() for d in dirs_string.split(",") if d.strip()
            ]  # Split by commas and strip whitespace

        except ValueError as e:
            raise ValueError(f"Error parsing 'Open_Boundary_Condition' section: {e}")

    return params


# --


def load_namelist_agrif(filename):
    """
    Load the AGRIF-related settings from the specified configuration file.

    Parameters:
    - filename (str): Path to the configuration file.

    Returns:
    - dict: A dictionary with the configuration parameters.
    """
    if not os.path.isfile(filename):
        raise FileNotFoundError(f"The file '{filename}' does not exist.")

    config = configparser.ConfigParser()
    config.read(filename)

    # Initialize the return dictionary
    settings = {}

    # Load AGRIF section
    if "AGRIF" in config:
        agrif = config["AGRIF"]
        try:
            settings["coef"] = int(agrif.get("coef", 3))
            settings["imin"] = int(agrif.get("imin", 10))
            settings["imax"] = int(agrif.get("imax", 27))
            settings["jmin"] = int(agrif.get("jmin", 8))
            settings["jmax"] = int(agrif.get("jmax", 28))
        except ValueError as e:
            raise ValueError(f"Error parsing 'AGRIF' section: {e}")

    # Load Smoothing_params section
    if "Smoothing_params" in config:
        smoothing = config["Smoothing_params"]
        try:
            settings["hmin"] = float(smoothing.get("hmin", 50))
            settings["hmax"] = float(smoothing.get("hmax", 6000))
            settings["interp_rad"] = int(smoothing.get("interp_rad", 2))
            settings["rfact"] = float(smoothing.get("rfact", 0.2))
            settings["smooth_meth"] = smoothing.get("smooth_meth", "lsmooth")
        except ValueError as e:
            raise ValueError(f"Error parsing 'Smoothing_params' section: {e}")

    # Load Files section
    if "Files" in config:
        files = config["Files"]
        settings["topofile"] = files.get(
            "topofile", "../../DATASETS_CROCOTOOLS/Topo/etopo2.nc"
        )
        settings["shp_file"] = files.get(
            "shp_file", "../../DATASETS_CROCOTOOLS/gshhs/GSHHS_shp/i/GSHHS_i_L1.shp"
        )
        settings["output_file"] = files.get(
            "output_file", "../../CROCO_FILES/croco_grd.nc"
        )
        settings["parent_grid"] = files.get("parent_grid", "")

    # Load Single_Connect section
    if "Single_Connect" in config:
        single_connect = config["Single_Connect"]
        try:
            # settings["sgl_connect"] = single_connect.getboolean("sgl_connect", False)
            # settings["sgl_index1"] = int(single_connect.get("sgl_index1", 20))
            # settings["sgl_index2"] = int(single_connect.get("sgl_index2", 20))
            sgl_connect = single_connect.getboolean("sgl_connect")
            sgl_index1 = int(single_connect.get("sgl_index1", 20))
            sgl_index2 = int(single_connect.get("sgl_index2", 20))
            settings["sgl_connect"] = [sgl_connect, sgl_index1, sgl_index2]
        except ValueError as e:
            raise ValueError(f"Error parsing 'Single_Connect' section: {e}")

    # Load Open_Boundary_Condition section
    if "Open_Boundary_Condition" in config:
        open_boundary = config["Open_Boundary_Condition"]
        try:
            settings["north"] = open_boundary.getboolean("north", True)
            settings["south"] = open_boundary.getboolean("south", True)
            settings["west"] = open_boundary.getboolean("west", True)
            settings["east"] = open_boundary.getboolean("east", True)
            settings["merging_area"] = int(open_boundary.get("merging_area", 5))
            # Read and process 'dirs'
            dirs_string = open_boundary.get("dirs", "North,South,West,East")
            settings["dirs"] = [
                d.strip() for d in dirs_string.split(",") if d.strip()
            ]  # Split by commas and strip whitespace

        except ValueError as e:
            raise ValueError(f"Error parsing 'Open_Boundary_Condition' section: {e}")

    return settings


# ---
# def prepare_variables(config_dict):
#     variables = {}
#     # Ajouter les variables non sectionnées au dictionnaire
#     for key, value in config_dict.items():
#         if key not in ["Grid", "Smoothing_params", "Files", "Single_Connect"]:
#             variables[key] = value

#     # Ajouter les variables des sections en excluant 'output_file'
#     for section in ["Grid", "Smoothing_params", "Files", "Single_Connect"]:
#         if section in config_dict:
#             for key, value in config_dict[section].items():
#                 if key != "output_file" and key not in [
#                     "sgl_index1",
#                     "sgl_index2",
#                 ]:  # Exclure 'output_file', 'sgl_index1', 'sgl_index2'
#                     variables[key] = value

#     if "Single_Connect" in config_dict:
#         variables["sgl_connect"] = [
#             config_dict["Single_Connect"]["sgl_connect"],
#             config_dict["Single_Connect"]["sgl_index1"],
#             config_dict["Single_Connect"]["sgl_index2"],
#         ]
#     else:
#         variables["sgl_connect"] = [
#             config_dict["sgl_connect"],
#             config_dict["sgl_index1"],
#             config_dict["sgl_index2"],
#         ]

#         variables.pop("sgl_index1", None)
#         variables.pop("sgl_index2", None)
#         # variables.pop("output_file", None)
#     return variables


def prepare_variables(config_dict):
    variables = {}

    # Ajout des variables de haut niveau (non sectionnées)
    for key, value in config_dict.items():
        if key not in ["Grid", "Smoothing_params", "Files", "Single_Connect"]:
            variables[key] = value

    # Ajout des variables contenues dans certaines sections, en excluant certains champs spécifiques
    excluded_keys = {
        "sgl_index1",
        "sgl_index2",
    }  # {"output_file", "sgl_index1", "sgl_index2"}
    for section in ["Grid", "Smoothing_params", "Files", "Single_Connect"]:
        if section in config_dict:
            for key, value in config_dict[section].items():
                if key not in excluded_keys:
                    variables[key] = value

    # Gestion spécifique de la section "Single_Connect"
    if "Single_Connect" in config_dict:
        sc = config_dict["Single_Connect"]
        variables["sgl_connect"] = [
            sc["sgl_connect"],
            sc["sgl_index1"],
            sc["sgl_index2"],
        ]
    else:
        # Si pas de section "Single_Connect", prendre les clés au niveau racine
        variables["sgl_connect"] = [
            config_dict.get("sgl_connect"),
            config_dict.get("sgl_index1"),
            config_dict.get("sgl_index2"),
        ]
        # Nettoyage des clés individuelles si elles ont été ajoutées précédemment
        variables.pop("sgl_index1", None)
        variables.pop("sgl_index2", None)

    return variables


# --- Widgets'stuff ---------------------------------------------------------


def setup_widgets(parent_grid=False):
    """
    Widgets for notebook make_grid.ipynb user's changes section
    """
    import configparser
    from IPython.display import display, clear_output
    import ipywidgets as widgets
    from ipywidgets import VBox, HBox, HTML, Accordion

    saved_config = {}

    # Définir une largeur standard pour tous les labels
    label_width = "140px"
    input_width = "400px"

    # Helper pour FloatText / IntText avec labels larges
    def wide_label_widget(widget):
        widget.layout = widgets.Layout(width=input_width)
        widget.style = {"description_width": label_width}
        return widget

    # Text widgets with long paths
    def long_path_widget(widget):
        widget.layout = widgets.Layout(width="600px")
        widget.style = {"description_width": label_width}
        return widget

    # Define the widgets
    tra_lon = wide_label_widget(widgets.FloatText(description="Longitude:", value=15))
    tra_lat = wide_label_widget(widgets.FloatText(description="Latitude:", value=-32))
    size_x = wide_label_widget(widgets.IntText(description="Size X (km):", value=1556))
    size_y = wide_label_widget(widgets.IntText(description="Size Y (km):", value=1334))
    nx = wide_label_widget(widgets.IntText(description="NX:", value=39))
    ny = wide_label_widget(widgets.IntText(description="NY:", value=40))
    rot = wide_label_widget(widgets.FloatText(description="Rotation:", value=0))
    hmin = wide_label_widget(widgets.FloatText(description="Min Depth (m):", value=50))
    hmax = wide_label_widget(
        widgets.FloatText(description="Max Depth (m):", value=6000)
    )
    interp_rad = wide_label_widget(
        widgets.IntText(description="Interp Radius:", value=2)
    )
    rfact = wide_label_widget(widgets.FloatText(description="R-Fact:", value=0.2))
    smooth_meth = widgets.Dropdown(
        description="Smooth Method:",
        options=[
            "smooth",
            "lsmooth",
            "lsmooth_legacy",
            "lsmooth2",
            "lsmooth1",
            "cond_rx0_topo",
        ],
        value="lsmooth",
    )
    smooth_meth.layout = widgets.Layout(width=input_width)
    smooth_meth.style = {"description_width": label_width}

    topofile = long_path_widget(
        widgets.Text(
            description="Topo File:", value="../../DATASETS_CROCOTOOLS/Topo/etopo2.nc"
        )
    )
    shp_file = long_path_widget(
        widgets.Text(
            description="Shapefile:",
            value="../../DATASETS_CROCOTOOLS/gshhs/GSHHS_shp/i/GSHHS_i_L1.shp",
        )
    )
    output_file = long_path_widget(
        widgets.Text(description="Output File:", value="../../CROCO_FILES/croco_grd.nc")
    )

    sgl_connect = widgets.Checkbox(description="Single Connect?", value=False)
    sgl_index1 = wide_label_widget(
        widgets.IntText(description="SGI Index 1:", value=20)
    )
    sgl_index2 = wide_label_widget(
        widgets.IntText(description="SGI Index 2:", value=20)
    )

    # Boutons
    save_button = widgets.Button(description="Save Settings")
    load_button = widgets.Button(description="Load data from ini file")
    output = widgets.Output()

    # Initialize
    open_boundary_box = None

    if parent_grid:
        parent_grid_field = long_path_widget(
            widgets.Text(
                description="Parent Grid:", value="../../CROCO_FILES/croco_grd.nc"
            )
        )
        output_file = long_path_widget(
            widgets.Text(
                description="Output File:", value="../../CROCO_FILES/croco_chd_grd.nc"
            )
        )
        settings = {
            "NORTH": True,
            "SOUTH": True,
            "WEST": True,
            "EAST": True,
            "MERGING_AREA": 5,
        }
        north_checkbox = widgets.Checkbox(
            value=settings["NORTH"], description="North Border ⬆️"
        )
        south_checkbox = widgets.Checkbox(
            value=settings["SOUTH"], description="South Border ⬇️"
        )
        west_checkbox = widgets.Checkbox(
            value=settings["WEST"], description="West Border ⬅️"
        )
        east_checkbox = widgets.Checkbox(
            value=settings["EAST"], description="East Border ➡️"
        )

        merging_area_text = widgets.IntText(
            value=settings["MERGING_AREA"], layout=widgets.Layout(width="100px")
        )
        merging_area_label = widgets.Label(
            "Merging Area:",
            layout=widgets.Layout(width="150px", justify_content="flex-end"),
        )
        merging_area_box = HBox([merging_area_label, merging_area_text])

        open_boundary_box = VBox(
            [
                north_checkbox,
                south_checkbox,
                west_checkbox,
                east_checkbox,
                merging_area_box,
            ]
        )

    # Save function
    def save_values(b):
        nonlocal saved_config
        saved_config = {
            "Grid": {
                "tra_lon": tra_lon.value,
                "tra_lat": tra_lat.value,
                "size_x": size_x.value,
                "size_y": size_y.value,
                "nx": nx.value,
                "ny": ny.value,
                "rot": rot.value,
            },
            "Smoothing_params": {
                "hmin": hmin.value,
                "hmax": hmax.value,
                "interp_rad": interp_rad.value,
                "rfact": rfact.value,
                "smooth_meth": smooth_meth.value,
            },
            "Files": {
                "topofile": topofile.value,
                "shp_file": shp_file.value,
                "output_file": output_file.value,
            },
            "Single_Connect": {
                "sgl_connect": sgl_connect.value,
                "sgl_index1": sgl_index1.value,
                "sgl_index2": sgl_index2.value,
            },
        }

        if parent_grid:
            saved_config["Files"]["parent_grid"] = parent_grid_field.value
            directions = []
            if north_checkbox.value:
                directions.append("North")
            if south_checkbox.value:
                directions.append("South")
            if west_checkbox.value:
                directions.append("West")
            if east_checkbox.value:
                directions.append("East")
            saved_config["open_boundary"] = {
                "NORTH": north_checkbox.value,
                "SOUTH": south_checkbox.value,
                "WEST": west_checkbox.value,
                "EAST": east_checkbox.value,
                "MERGING_AREA": merging_area_text.value,
                "dirs": ",".join(directions),
            }

        config = configparser.ConfigParser()
        for section, params in saved_config.items():
            config[section] = {key: str(value) for key, value in params.items()}

        config_file_path = "zoom_offline.nml" if parent_grid else "grid.nml"
        with open(config_file_path, "w") as configfile:
            config.write(configfile)

        with output:
            clear_output()
            print(f"Settings have been saved to '{config_file_path}'.")
            print(saved_config)

    save_button.on_click(save_values)

    # Load function
    """ def load_values(b):
        from tkinter import Tk, filedialog
        import os

        Tk().withdraw()
        ini_path = filedialog.askopenfilename(filetypes=[("INI files", "*.nml")])
        if not ini_path or not os.path.exists(ini_path):
            return
        config = configparser.ConfigParser()
        config.read(ini_path)

        if "Grid" in config:
            tra_lon.value = float(config["Grid"].get("tra_lon", tra_lon.value))
            tra_lat.value = float(config["Grid"].get("tra_lat", tra_lat.value))
            size_x.value = float(config["Grid"].get("size_x", size_x.value))
            size_y.value = float(config["Grid"].get("size_y", size_y.value))
            nx.value = int(config["Grid"].get("nx", nx.value))
            ny.value = int(config["Grid"].get("ny", ny.value))
            rot.value = float(config["Grid"].get("rot", rot.value))
        if "Smoothing_params" in config:
            hmin.value = float(config["Smoothing_params"].get("hmin", hmin.value))
            hmax.value = float(config["Smoothing_params"].get("hmax", hmax.value))
            interp_rad.value = int(
                config["Smoothing_params"].get("interp_rad", interp_rad.value)
            )
            rfact.value = float(config["Smoothing_params"].get("rfact", rfact.value))
            smooth_meth.value = config["Smoothing_params"].get(
                "smooth_meth", smooth_meth.value
            )
        if "Files" in config:
            topofile.value = config["Files"].get("topofile", topofile.value)
            shp_file.value = config["Files"].get("shp_file", shp_file.value)
            output_file.value = config["Files"].get("output_file", output_file.value)
            if parent_grid:
                parent_grid_field.value = config["Files"].get(
                    "parent_grid", parent_grid_field.value
                )
        if "Single_Connect" in config:
            sgl_connect.value = config["Single_Connect"].getboolean(
                "sgl_connect", sgl_connect.value
            )
            sgl_index1.value = int(
                config["Single_Connect"].get("sgl_index1", sgl_index1.value)
            )
            sgl_index2.value = int(
                config["Single_Connect"].get("sgl_index2", sgl_index2.value)
            )
        if parent_grid and "open_boundary" in config:
            north_checkbox.value = config["open_boundary"].getboolean(
                "NORTH", north_checkbox.value
            )
            south_checkbox.value = config["open_boundary"].getboolean(
                "SOUTH", south_checkbox.value
            )
            west_checkbox.value = config["open_boundary"].getboolean(
                "WEST", west_checkbox.value
            )
            east_checkbox.value = config["open_boundary"].getboolean(
                "EAST", east_checkbox.value
            )
            merging_area_text.value = int(
                config["open_boundary"].get("MERGING_AREA", merging_area_text.value)
            )

        with output:
            clear_output()
            print(f"Settings loaded from '{ini_path}'.") """

    # def load_values(b):
    #     from pathlib import Path
    #     import configparser
    #     import os

    #     ini_path = None
    #     config = None

    #     try:
    #         import tkinter as tk
    #         from tkinter import filedialog

    #         root = tk.Tk()
    #         root.withdraw()
    #         try:
    #             ini_path = filedialog.askopenfilename(
    #                 filetypes=[("Namelist files", "*.nml")]
    #             )
    #             if not ini_path or not Path(ini_path).exists():
    #                 raise FileNotFoundError("No file selected or file doesn't exist")
    #             config = configparser.ConfigParser()
    #             config.read(ini_path)
    #             print(f"✅ Loaded with tkinter: {ini_path}")
    #         finally:
    #             root.destroy()

    #     except Exception as e:
    #         from IPython.display import display, clear_output
    #         import ipywidgets as widgets

    #         def is_running_in_jupyter():
    #             try:
    #                 from IPython import get_ipython

    #                 return get_ipython() is not None
    #             except:
    #                 return False

    #         if is_running_in_jupyter():
    #             nml_files = sorted(Path(".").glob("*.nml"))
    #             options = (
    #                 [str(p) for p in nml_files]
    #                 if nml_files
    #                 else ["(no .nml files found)"]
    #             )
    #             default_file = options[0] if nml_files else None

    #             file_dropdown = widgets.Dropdown(
    #                 options=options,
    #                 value=default_file,
    #                 description="Select .nml:",
    #                 layout=widgets.Layout(width="80%"),
    #             )
    #             manual_input = widgets.Text(
    #                 value="",
    #                 placeholder="Or enter file path manually",
    #                 description="File Path:",
    #                 layout=widgets.Layout(width="80%"),
    #             )
    #             load_btn = widgets.Button(description="Load")
    #             msg_output = widgets.Output()

    #             def manual_load_clicked(btn):
    #                 nonlocal ini_path, config
    #                 with msg_output:
    #                     clear_output()
    #                     # Use manual input if filled, otherwise dropdown selection
    #                     path_str = manual_input.value.strip() or file_dropdown.value
    #                     ini_path = Path(path_str)
    #                     if not ini_path.exists():
    #                         print(f"❌ File not found: {ini_path}")
    #                         return
    #                     config = configparser.ConfigParser()
    #                     config.read(ini_path)
    #                     print(f"✅ Loaded file: {ini_path}")
    #                     print(f"Sections: {config.sections()}")

    #                     # Update widgets with loaded config values
    #                     if "Grid" in config:
    #                         tra_lon.value = float(
    #                             config["Grid"].get("tra_lon", tra_lon.value)
    #                         )
    #                         tra_lat.value = float(
    #                             config["Grid"].get("tra_lat", tra_lat.value)
    #                         )
    #                         size_x.value = float(
    #                             config["Grid"].get("size_x", size_x.value)
    #                         )
    #                         size_y.value = float(
    #                             config["Grid"].get("size_y", size_y.value)
    #                         )
    #                         nx.value = int(config["Grid"].get("nx", nx.value))
    #                         ny.value = int(config["Grid"].get("ny", ny.value))
    #                         rot.value = float(config["Grid"].get("rot", rot.value))
    #                     if "Smoothing_params" in config:
    #                         hmin.value = float(
    #                             config["Smoothing_params"].get("hmin", hmin.value)
    #                         )
    #                         hmax.value = float(
    #                             config["Smoothing_params"].get("hmax", hmax.value)
    #                         )
    #                         interp_rad.value = int(
    #                             config["Smoothing_params"].get(
    #                                 "interp_rad", interp_rad.value
    #                             )
    #                         )
    #                         rfact.value = float(
    #                             config["Smoothing_params"].get("rfact", rfact.value)
    #                         )
    #                         smooth_meth.value = config["Smoothing_params"].get(
    #                             "smooth_meth", smooth_meth.value
    #                         )
    #                     if "Files" in config:
    #                         topofile.value = config["Files"].get(
    #                             "topofile", topofile.value
    #                         )
    #                         shp_file.value = config["Files"].get(
    #                             "shp_file", shp_file.value
    #                         )
    #                         output_file.value = config["Files"].get(
    #                             "output_file", output_file.value
    #                         )
    #                         if parent_grid:
    #                             parent_grid_field.value = config["Files"].get(
    #                                 "parent_grid", parent_grid_field.value
    #                             )
    #                     if "Single_Connect" in config:
    #                         sgl_connect.value = config["Single_Connect"].getboolean(
    #                             "sgl_connect", sgl_connect.value
    #                         )
    #                         sgl_index1.value = int(
    #                             config["Single_Connect"].get(
    #                                 "sgl_index1", sgl_index1.value
    #                             )
    #                         )
    #                         sgl_index2.value = int(
    #                             config["Single_Connect"].get(
    #                                 "sgl_index2", sgl_index2.value
    #                             )
    #                         )
    #                     if parent_grid and "open_boundary" in config:
    #                         north_checkbox.value = config["open_boundary"].getboolean(
    #                             "NORTH", north_checkbox.value
    #                         )
    #                         south_checkbox.value = config["open_boundary"].getboolean(
    #                             "SOUTH", south_checkbox.value
    #                         )
    #                         west_checkbox.value = config["open_boundary"].getboolean(
    #                             "WEST", west_checkbox.value
    #                         )
    #                         east_checkbox.value = config["open_boundary"].getboolean(
    #                             "EAST", east_checkbox.value
    #                         )
    #                         merging_area_text.value = int(
    #                             config["open_boundary"].get(
    #                                 "MERGING_AREA", merging_area_text.value
    #                             )
    #                         )

    #             load_btn.on_click(manual_load_clicked)

    #             with output:
    #                 clear_output()
    #                 display(
    #                     widgets.VBox(
    #                         [
    #                             widgets.HTML("<b>🧭 Manual selection of .nml file</b>"),
    #                             file_dropdown,
    #                             manual_input,
    #                             load_btn,
    #                             msg_output,
    #                         ]
    #                     )
    #                 )

    #         else:
    #             with output:
    #                 clear_output()
    #                 print(
    #                     "❌ Unable to load ini file: tkinter not available and not running in Jupyter."
    #                 )
    #                 print("Error:", e)

    # load_button.on_click(load_values)

    def load_values(b):
        from pathlib import Path
        import configparser
        import os

        ini_path = None
        config = None

        def update_widgets_from_config(config):
            if "Grid" in config:
                tra_lon.value = float(config["Grid"].get("tra_lon", tra_lon.value))
                tra_lat.value = float(config["Grid"].get("tra_lat", tra_lat.value))
                size_x.value = float(config["Grid"].get("size_x", size_x.value))
                size_y.value = float(config["Grid"].get("size_y", size_y.value))
                nx.value = int(config["Grid"].get("nx", nx.value))
                ny.value = int(config["Grid"].get("ny", ny.value))
                rot.value = float(config["Grid"].get("rot", rot.value))

            if "Smoothing_params" in config:
                hmin.value = float(config["Smoothing_params"].get("hmin", hmin.value))
                hmax.value = float(config["Smoothing_params"].get("hmax", hmax.value))
                interp_rad.value = int(
                    config["Smoothing_params"].get("interp_rad", interp_rad.value)
                )
                rfact.value = float(
                    config["Smoothing_params"].get("rfact", rfact.value)
                )
                smooth_meth.value = config["Smoothing_params"].get(
                    "smooth_meth", smooth_meth.value
                )

            if "Files" in config:
                topofile.value = config["Files"].get("topofile", topofile.value)
                shp_file.value = config["Files"].get("shp_file", shp_file.value)
                output_file.value = config["Files"].get(
                    "output_file", output_file.value
                )
                if parent_grid:
                    parent_grid_field.value = config["Files"].get(
                        "parent_grid", parent_grid_field.value
                    )

            if "Single_Connect" in config:
                sgl_connect.value = config["Single_Connect"].getboolean(
                    "sgl_connect", sgl_connect.value
                )
                sgl_index1.value = int(
                    config["Single_Connect"].get("sgl_index1", sgl_index1.value)
                )
                sgl_index2.value = int(
                    config["Single_Connect"].get("sgl_index2", sgl_index2.value)
                )

            if parent_grid and "open_boundary" in config:
                north_checkbox.value = config["open_boundary"].getboolean(
                    "NORTH", north_checkbox.value
                )
                south_checkbox.value = config["open_boundary"].getboolean(
                    "SOUTH", south_checkbox.value
                )
                west_checkbox.value = config["open_boundary"].getboolean(
                    "WEST", west_checkbox.value
                )
                east_checkbox.value = config["open_boundary"].getboolean(
                    "EAST", east_checkbox.value
                )
                merging_area_text.value = int(
                    config["open_boundary"].get("MERGING_AREA", merging_area_text.value)
                )

        try:
            import tkinter as tk
            from tkinter import filedialog

            root = tk.Tk()
            root.withdraw()
            try:
                ini_path = filedialog.askopenfilename(
                    filetypes=[("Namelist files", "*.nml")]
                )
                if not ini_path or not Path(ini_path).exists():
                    raise FileNotFoundError("No file selected or file doesn't exist")
                config = configparser.ConfigParser()
                config.read(ini_path)
                print(f"✅ Loaded with tkinter: {ini_path}")

                # ✅ MAJ des widgets
                update_widgets_from_config(config)
            finally:
                root.destroy()

        except Exception as e:
            from IPython.display import display, clear_output
            import ipywidgets as widgets

            def is_running_in_jupyter():
                try:
                    from IPython import get_ipython

                    return get_ipython() is not None
                except:
                    return False

            if is_running_in_jupyter():
                nml_files = sorted(Path(".").glob("*.nml"))
                options = (
                    [str(p) for p in nml_files]
                    if nml_files
                    else ["(no .nml files found)"]
                )
                default_file = options[0] if nml_files else None

                file_dropdown = widgets.Dropdown(
                    options=options,
                    value=default_file,
                    description="Select .nml:",
                    layout=widgets.Layout(width="80%"),
                )
                manual_input = widgets.Text(
                    value="",
                    placeholder="Or enter file path manually",
                    description="File Path:",
                    layout=widgets.Layout(width="80%"),
                )
                load_btn = widgets.Button(description="Load")
                msg_output = widgets.Output()

                def manual_load_clicked(btn):
                    nonlocal ini_path, config
                    with msg_output:
                        clear_output()
                        path_str = manual_input.value.strip() or file_dropdown.value
                        ini_path = Path(path_str)
                        if not ini_path.exists():
                            print(f"❌ File not found: {ini_path}")
                            return
                        config = configparser.ConfigParser()
                        config.read(ini_path)
                        print(f"✅ Loaded file: {ini_path}")
                        print(f"Sections: {config.sections()}")

                        # ✅ MAJ des widgets
                        update_widgets_from_config(config)

                load_btn.on_click(manual_load_clicked)

                with output:
                    clear_output()
                    display(
                        widgets.VBox(
                            [
                                widgets.HTML("<b>🧭 Manual selection of .nml file</b>"),
                                file_dropdown,
                                manual_input,
                                load_btn,
                                msg_output,
                            ]
                        )
                    )

            else:
                with output:
                    clear_output()
                    print(
                        "❌ Unable to load ini file: tkinter not available and not running in Jupyter."
                    )
                    print("Error:", e)

    load_button.on_click(load_values)

    # Sections
    def create_section(title, *widgets):
        return VBox([HTML(f"<h3>{title}</h3>")] + list(widgets))

    sections = [
        create_section("Grid Center", tra_lon, tra_lat),
        create_section("Grid Size", size_x, size_y, nx, ny),
        create_section("Grid Rotation", rot),
        create_section(
            "Smoothing Parameters", hmin, hmax, interp_rad, rfact, smooth_meth
        ),
    ]

    if parent_grid:
        sections.append(
            create_section("Files", topofile, shp_file, output_file, parent_grid_field)
        )
    else:
        sections.append(create_section("Files", topofile, shp_file, output_file))

    if open_boundary_box is not None:
        sections.append(create_section("Open Boundary Conditions", open_boundary_box))
    sections.append(
        create_section("Single Connect", sgl_connect, sgl_index1, sgl_index2)
    )

    accordion = Accordion(children=sections)
    titles = [
        "Grid Center",
        "Grid Size",
        "Grid Rotation",
        "Smoothing Parameters",
        "Files",
    ]
    if open_boundary_box:
        titles.append("Open Boundary Conditions")
    titles.append("Single Connect")

    # Assigne les titres aux sections
    for i, title in enumerate(titles):
        accordion.set_title(i, title)

    display(VBox([accordion, HBox([save_button, load_button]), output]))

    return lambda: saved_config

    # def setup_widgets_old(parent_grid=False):
    #     """
    #     Widgets for notebook make_grid.ipynb user's changes section
    #     """
    #     # Initialize the saved_config dictionary
    #     saved_config = {}

    #     # Define the widgets for each section
    #     tra_lon = widgets.FloatText(description="Longitude:", value=15)
    #     tra_lat = widgets.FloatText(description="Latitude:", value=-32)
    #     size_x = widgets.IntText(description="Size X (km):", value=1556)
    #     size_y = widgets.IntText(description="Size Y (km):", value=1334)
    #     nx = widgets.IntText(description="NX:", value=39)
    #     ny = widgets.IntText(description="NY:", value=40)
    #     rot = widgets.FloatText(description="Rotation:", value=0)
    #     hmin = widgets.FloatText(description="Min Depth (m):", value=50)
    #     hmax = widgets.FloatText(description="Max Depth (m):", value=6000)
    #     interp_rad = widgets.IntText(description="Interp Radius:", value=2)
    #     rfact = widgets.FloatText(description="R-Fact:", value=0.2)
    #     smooth_meth = widgets.Dropdown(
    #         description="Smooth Method:",
    #         options=[
    #             "smooth",
    #             "lsmooth",
    #             "lsmooth_legacy",
    #             "lsmooth2",
    #             "lsmooth1",
    #             "cond_rx0_topo",
    #         ],
    #         value="lsmooth",
    #     )
    #     topofile = widgets.Text(
    #         description="Topo File:", value="../../DATASETS_CROCOTOOLS/Topo/etopo2.nc"
    #     )
    #     shp_file = widgets.Text(
    #         description="Shapefile:",
    #         value="../../DATASETS_CROCOTOOLS/gshhs/GSHHS_shp/i/GSHHS_i_L1.shp",
    #     )
    #     output_file = widgets.Text(
    #         description="Output File:", value="../../CROCO_FILES/croco_grd.nc"
    #     )
    #     sgl_connect = widgets.Checkbox(description="Single Connect?", value=False)
    #     sgl_index1 = widgets.IntText(description="SGI Index 1:", value=20)
    #     sgl_index2 = widgets.IntText(description="SGI Index 2:", value=20)

    #     # Create a button to save the settings
    #     save_button = widgets.Button(description="Save Settings")
    #     output = widgets.Output()

    #     # Function to handle saving values
    #     def save_values(b):
    #         nonlocal saved_config  # Allow modification of saved_config inside this function

    #         # Save to saved_config

    #         saved_config = {
    #             "Grid": {
    #                 "tra_lon": tra_lon.value,
    #                 "tra_lat": tra_lat.value,
    #                 "size_x": size_x.value,
    #                 "size_y": size_y.value,
    #                 "nx": nx.value,
    #                 "ny": ny.value,
    #                 "rot": rot.value,
    #             },
    #             "Smoothing_params": {
    #                 "hmin": hmin.value,
    #                 "hmax": hmax.value,
    #                 "interp_rad": interp_rad.value,
    #                 "rfact": rfact.value,
    #                 "smooth_meth": smooth_meth.value,
    #             },
    #             "Files": {
    #                 "topofile": topofile.value,
    #                 "shp_file": shp_file.value,
    #                 "output_file": output_file.value,
    #             },
    #             "Single_Connect": {
    #                 "sgl_connect": sgl_connect.value,
    #                 "sgl_index1": sgl_index1.value,
    #                 "sgl_index2": sgl_index2.value,
    #             },
    #         }

    #         # If parent_grid is True, save Open Boundary Conditions and parent_grid fields
    #         if parent_grid:
    #             saved_config["Files"]["parent_grid"] = parent_grid_field.value

    #             # Compute directions based on checkboxes
    #             directions = []
    #             if north_checkbox.value:
    #                 directions.append("North")
    #             if south_checkbox.value:
    #                 directions.append("South")
    #             if west_checkbox.value:
    #                 directions.append("West")
    #             if east_checkbox.value:
    #                 directions.append("East")

    #             # Update Open_Boundary_Condition section
    #             saved_config["open_boundary"] = {
    #                 "NORTH": north_checkbox.value,
    #                 "SOUTH": south_checkbox.value,
    #                 "WEST": west_checkbox.value,
    #                 "EAST": east_checkbox.value,
    #                 "MERGING_AREA": merging_area_text.value,
    #                 "dirs": ",".join(directions),  # Convert list to comma-separated string
    #             }

    #         # Save configuration to .nml file
    #         config = configparser.ConfigParser()

    #         for section, params in saved_config.items():
    #             config[section] = {key: str(value) for key, value in params.items()}

    #         config_file_path = (
    #             "config_grid_offline_notebook.nml"
    #             if parent_grid
    #             else "config_grid_notebook.nml"
    #         )

    #         with open(config_file_path, "w") as configfile:
    #             config.write(configfile)

    #         # Display confirmation message
    #         with output:
    #             clear_output()
    #             print(f"Settings have been saved to '{config_file_path}'.")
    #             print(saved_config)  # Display current settings for verification

    #     save_button.on_click(save_values)

    #     # Simplified "Open Boundary Conditions" section if parent_grid=True
    #     open_boundary_box = None
    #     if parent_grid:
    #         parent_grid_field = widgets.Text(
    #             description="Parent Grid:", value="../../CROCO_FILES/croco_grd.nc"
    #         )
    #         output_file = widgets.Text(
    #             description="Output File:", value="../../CROCO_FILES/croco_chd_grd.nc"
    #         )

    #         # Settings for the open boundary conditions
    #         settings = {
    #             "NORTH": True,
    #             "SOUTH": True,
    #             "WEST": True,
    #             "EAST": True,
    #             "MERGING_AREA": 5,  # Set default value to 5
    #         }

    #         # Create checkboxes for each border
    #         north_checkbox = widgets.Checkbox(
    #             value=settings["NORTH"], description="North Border ⬆️"
    #         )
    #         south_checkbox = widgets.Checkbox(
    #             value=settings["SOUTH"], description="South Border ⬇️"
    #         )
    #         west_checkbox = widgets.Checkbox(
    #             value=settings["WEST"], description="West Border ⬅️"
    #         )
    #         east_checkbox = widgets.Checkbox(
    #             value=settings["EAST"], description="East Border ➡️"
    #         )

    #         # Create a field for the "Merging Area" parameter as an integer with default value 5
    #         merging_area_text = widgets.IntText(
    #             value=settings["MERGING_AREA"],
    #             layout=widgets.Layout(width="100px"),  # Adjust width of the input field
    #         )
    #         merging_area_label = widgets.Label(
    #             value="Merging Area:",
    #             layout=widgets.Layout(
    #                 width="150px", display="flex", justify_content="flex-end"
    #             ),  # Adjust label width and alignment
    #         )

    #         # Create an HBox for the label and input field
    #         merging_area_box = widgets.HBox(
    #             children=[merging_area_label, merging_area_text]
    #         )

    #         # Create open boundary conditions box
    #         open_boundary_box = VBox(
    #             [
    #                 north_checkbox,
    #                 south_checkbox,
    #                 west_checkbox,
    #                 east_checkbox,
    #                 merging_area_box,
    #             ]
    #         )
    #         open_boundary_box.layout.border = ""
    #         open_boundary_box.layout.padding = ""
    #         open_boundary_box.layout.border_radius = ""
    #         open_boundary_box.layout.margin = "0px"

    #     # Define sections with HTML for separation and titles
    #     def create_section(title, *widgets):
    #         section = VBox([HTML(f"<h3>{title}</h3>")] + list(widgets))
    #         return section

    #     # Create sections
    #     grid_center_box = create_section("Grid Center", tra_lon, tra_lat)
    #     grid_size_box = create_section("Grid Size", size_x, size_y, nx, ny)
    #     grid_rotation_box = create_section("Grid Rotation", rot)
    #     depth_params_box = create_section(
    #         "Smoothing Parameters", hmin, hmax, interp_rad, rfact, smooth_meth
    #     )

    #     if parent_grid:
    #         file_params_box = create_section(
    #             "Files", topofile, shp_file, output_file, parent_grid_field
    #         )
    #     else:
    #         file_params_box = create_section("Files", topofile, shp_file, output_file)

    #     single_connect_box = create_section(
    #         "Single Connect", sgl_connect, sgl_index1, sgl_index2
    #     )

    #     # Create the Accordion widget
    #     children = [
    #         grid_center_box,
    #         grid_size_box,
    #         grid_rotation_box,
    #         depth_params_box,
    #         file_params_box,
    #     ]
    #     if open_boundary_box:
    #         children.append(create_section("Open Boundary Conditions", open_boundary_box))
    #     children.append(single_connect_box)

    #     accordion = Accordion(children=children)

    #     accordion.set_title(0, "Grid Center")
    #     accordion.set_title(1, "Grid Size")
    #     accordion.set_title(2, "Grid Rotation")
    #     accordion.set_title(3, "Smoothing Parameters")
    #     accordion.set_title(4, "Files")
    #     if open_boundary_box:
    #         accordion.set_title(len(children) - 2, "Open Boundary Conditions")
    #     accordion.set_title(len(children) - 1, "Single Connect")

    #     # Display the Accordion and save button
    #     display(VBox([accordion, save_button, output]))

    #     # Return the function to get saved values
    #     return lambda: saved_config

    # - - - - - - - - - - - - - - - - - - - - - - -


def setup_widgets_agrif():
    """
    Widgets for notebook make_grid.ipynb user's changes section with AGRIF parameters.
    """
    # Always consider parent_grid as True
    parent_grid = True
    saved_config = {}

    # # Define widgets
    # coef = widgets.IntText(description="Refinement Coefficient:", value=3)
    # imin = widgets.IntText(description="Imin:", value=10)
    # imax = widgets.IntText(description="Imax:", value=27)
    # jmin = widgets.IntText(description="Jmin:", value=8)
    # jmax = widgets.IntText(description="Jmax:", value=28)

    # hmin = widgets.FloatText(description="Min Depth (m):", value=50)
    # hmax = widgets.FloatText(description="Max Depth (m):", value=6000)
    # interp_rad = widgets.IntText(description="Interp Radius:", value=2)
    # rfact = widgets.FloatText(description="R-Fact:", value=0.2)
    # smooth_meth = widgets.Dropdown(
    #     description="Smooth Method:",
    #     options=[
    #         "smooth",
    #         "lsmooth",
    #         "lsmooth_legacy",
    #         "lsmooth2",
    #         "lsmooth1",
    #         "cond_rx0_topo",
    #     ],
    #     value="lsmooth",
    # )
    # topofile = widgets.Text(
    #     description="Topo File:", value="../../DATASETS_CROCOTOOLS/Topo/etopo2.nc"
    # )
    # shp_file = widgets.Text(
    #     description="Shapefile:",
    #     value="../../DATASETS_CROCOTOOLS/gshhs/GSHHS_shp/i/GSHHS_i_L1.shp",
    # )
    # output_file = widgets.Text(
    #     description="Output File:", value="../../CROCO_FILES/croco_chd_grd.nc"
    # )
    # parent_grid_field = widgets.Text(
    #     description="Parent Grid:", value="../../CROCO_FILES/croco_grd.nc"
    # )

    # sgl_connect = widgets.Checkbox(description="Single Connect?", value=False)
    # sgl_index1 = widgets.IntText(description="SGI Index 1:", value=20)
    # sgl_index2 = widgets.IntText(description="SGI Index 2:", value=20)

    # settings = {
    #     "NORTH": True,
    #     "SOUTH": True,
    #     "WEST": True,
    #     "EAST": True,
    #     "MERGING_AREA": 5,
    # }
    # north_checkbox = widgets.Checkbox(
    #     value=settings["NORTH"], description="North Border ⬆️"
    # )
    # south_checkbox = widgets.Checkbox(
    #     value=settings["SOUTH"], description="South Border ⬇️"
    # )
    # west_checkbox = widgets.Checkbox(
    #     value=settings["WEST"], description="West Border ⬅️"
    # )
    # east_checkbox = widgets.Checkbox(
    #     value=settings["EAST"], description="East Border ➡️"
    # )
    # merging_area_text = widgets.IntText(
    #     value=settings["MERGING_AREA"], layout=widgets.Layout(width="100px")
    # )
    # merging_area_label = widgets.Label(
    #     value="Merging Area:",
    #     layout=widgets.Layout(
    #         width="150px", display="flex", justify_content="flex-end"
    #     ),
    # )
    # merging_area_box = widgets.HBox(children=[merging_area_label, merging_area_text])

    # output = widgets.Output()
    # save_button = widgets.Button(description="Save Settings", button_style="success")
    # load_button = widgets.Button(description="Load Settings", button_style="info")

    # Paramètres de mise en page
    label_width = "140px"
    input_width = "400px"
    path_width = "600px"

    def wide_label_widget(widget):
        widget.layout = widgets.Layout(width=input_width)
        widget.style = {"description_width": label_width}
        return widget

    def long_path_widget(widget):
        widget.layout = widgets.Layout(width=path_width)
        widget.style = {"description_width": label_width}
        return widget

    # Définir les widgets
    coef = wide_label_widget(
        widgets.IntText(description="Refinement Coefficient:", value=3)
    )
    imin = wide_label_widget(widgets.IntText(description="Imin:", value=10))
    imax = wide_label_widget(widgets.IntText(description="Imax:", value=27))
    jmin = wide_label_widget(widgets.IntText(description="Jmin:", value=8))
    jmax = wide_label_widget(widgets.IntText(description="Jmax:", value=28))

    hmin = wide_label_widget(widgets.FloatText(description="Min Depth (m):", value=50))
    hmax = wide_label_widget(
        widgets.FloatText(description="Max Depth (m):", value=6000)
    )
    interp_rad = wide_label_widget(
        widgets.IntText(description="Interp Radius:", value=2)
    )
    rfact = wide_label_widget(widgets.FloatText(description="R-Fact:", value=0.2))

    smooth_meth = widgets.Dropdown(
        description="Smooth Method:",
        options=[
            "smooth",
            "lsmooth",
            "lsmooth_legacy",
            "lsmooth2",
            "lsmooth1",
            "cond_rx0_topo",
        ],
        value="lsmooth",
    )
    smooth_meth.layout = widgets.Layout(width=input_width)
    smooth_meth.style = {"description_width": label_width}

    topofile = long_path_widget(
        widgets.Text(
            description="Topo File:", value="../../DATASETS_CROCOTOOLS/Topo/etopo2.nc"
        )
    )
    shp_file = long_path_widget(
        widgets.Text(
            description="Shapefile:",
            value="../../DATASETS_CROCOTOOLS/gshhs/GSHHS_shp/i/GSHHS_i_L1.shp",
        )
    )
    output_file = long_path_widget(
        widgets.Text(
            description="Output File:", value="../../CROCO_FILES/croco_chd_grd.nc"
        )
    )
    parent_grid_field = long_path_widget(
        widgets.Text(description="Parent Grid:", value="../../CROCO_FILES/croco_grd.nc")
    )

    sgl_connect = widgets.Checkbox(description="Single Connect?", value=False)
    sgl_index1 = wide_label_widget(
        widgets.IntText(description="SGI Index 1:", value=20)
    )
    sgl_index2 = wide_label_widget(
        widgets.IntText(description="SGI Index 2:", value=20)
    )

    # Open boundary settings
    settings = {
        "NORTH": True,
        "SOUTH": True,
        "WEST": True,
        "EAST": True,
        "MERGING_AREA": 5,
    }

    north_checkbox = widgets.Checkbox(
        value=settings["NORTH"], description="North Border ⬆️"
    )
    south_checkbox = widgets.Checkbox(
        value=settings["SOUTH"], description="South Border ⬇️"
    )
    west_checkbox = widgets.Checkbox(
        value=settings["WEST"], description="West Border ⬅️"
    )
    east_checkbox = widgets.Checkbox(
        value=settings["EAST"], description="East Border ➡️"
    )

    merging_area_text = widgets.IntText(
        value=settings["MERGING_AREA"], layout=widgets.Layout(width="100px")
    )
    merging_area_label = widgets.Label(
        value="Merging Area:",
        layout=widgets.Layout(
            width="150px", display="flex", justify_content="flex-end"
        ),
    )
    merging_area_box = HBox(children=[merging_area_label, merging_area_text])

    # Boutons
    save_button = widgets.Button(description="Save Settings", button_style="success")
    load_button = widgets.Button(description="Load Settings", button_style="info")
    output = widgets.Output()

    def save_config(button):
        nonlocal saved_config

        settings.update(
            {
                "NORTH": north_checkbox.value,
                "SOUTH": south_checkbox.value,
                "WEST": west_checkbox.value,
                "EAST": east_checkbox.value,
                "MERGING_AREA": merging_area_text.value,
            }
        )

        directions = [
            d for d in ["West", "East", "South", "North"] if settings[d.upper()]
        ]
        settings["dirs"] = ",".join(directions)

        saved_config = {
            "coef": coef.value,
            "imin": imin.value,
            "imax": imax.value,
            "jmin": jmin.value,
            "jmax": jmax.value,
            "hmin": hmin.value,
            "hmax": hmax.value,
            "interp_rad": interp_rad.value,
            "rfact": rfact.value,
            "smooth_meth": smooth_meth.value,
            "topofile": topofile.value,
            "shp_file": shp_file.value,
            "output_file": output_file.value,
            "sgl_connect": sgl_connect.value,
            "sgl_index1": sgl_index1.value,
            "sgl_index2": sgl_index2.value,
            "open_boundary": settings,
            "parent_grid": parent_grid_field.value,
        }

        config = configparser.ConfigParser()
        config["AGRIF"] = {
            k: str(saved_config[k]) for k in ["coef", "imin", "imax", "jmin", "jmax"]
        }
        config["Smoothing_params"] = {
            k: str(saved_config[k]) for k in ["hmin", "hmax", "interp_rad", "rfact"]
        }
        config["Smoothing_params"]["smooth_meth"] = saved_config["smooth_meth"]
        config["Files"] = {
            "topofile": saved_config["topofile"],
            "shp_file": saved_config["shp_file"],
            "output_file": saved_config["output_file"],
            "parent_grid": saved_config["parent_grid"],
        }
        config["Single_Connect"] = {
            "sgl_connect": str(saved_config["sgl_connect"]),
            "sgl_index1": str(saved_config["sgl_index1"]),
            "sgl_index2": str(saved_config["sgl_index2"]),
        }
        config["Open_Boundary_Condition"] = {
            "north": str(settings["NORTH"]),
            "south": str(settings["SOUTH"]),
            "west": str(settings["WEST"]),
            "east": str(settings["EAST"]),
            "merging_area": str(settings["MERGING_AREA"]),
            "dirs": settings["dirs"],
        }

        with open("zoom_agrif.nml", "w") as configfile:
            config.write(configfile)

        with output:
            clear_output()
            print("Configuration saved to 'zoom_agrif.nml'")
            print(saved_config)

    """ def load_config(button):
        from tkinter import Tk, filedialog
        import os

        def to_bool(value):
            return str(value).strip().lower() in ("true", "1", "yes")

        Tk().withdraw()
        ini_path = filedialog.askopenfilename(filetypes=[("INI files", "*.nml")])
        if not ini_path or not os.path.exists(ini_path):
            return

        try:
            config_loaded = load_namelist_agrif(
                ini_path
            )  # ("config_grid_agrif_notebook.nml")
            coef.value = int(config_loaded.get("coef", coef.value))
            imin.value = int(config_loaded.get("imin", imin.value))
            imax.value = int(config_loaded.get("imax", imax.value))
            jmin.value = int(config_loaded.get("jmin", jmin.value))
            jmax.value = int(config_loaded.get("jmax", jmax.value))
            hmin.value = float(config_loaded.get("hmin", hmin.value))
            hmax.value = float(config_loaded.get("hmax", hmax.value))
            interp_rad.value = int(config_loaded.get("interp_rad", interp_rad.value))
            rfact.value = float(config_loaded.get("rfact", rfact.value))
            smooth_meth.value = config_loaded.get("smooth_meth", smooth_meth.value)
            topofile.value = config_loaded.get("topofile", topofile.value)
            shp_file.value = config_loaded.get("shp_file", shp_file.value)
            output_file.value = config_loaded.get("output_file", output_file.value)
            parent_grid_field.value = config_loaded.get(
                "parent_grid", parent_grid_field.value
            )
            sgl_connect.value = config_loaded.get("sgl_connect", "False") == "True"
            sgl_index1.value = int(config_loaded.get("sgl_index1", sgl_index1.value))
            sgl_index2.value = int(config_loaded.get("sgl_index2", sgl_index2.value))
            # north_checkbox.value = config_loaded.get("north", "True") == "True"
            # south_checkbox.value = config_loaded.get("south", "True") == "True"
            # west_checkbox.value = config_loaded.get("west", "True") == "True"
            # east_checkbox.value = config_loaded.get("east", "True") == "True"
            north_checkbox.value = to_bool(config_loaded.get("north", True))
            south_checkbox.value = to_bool(config_loaded.get("south", True))
            west_checkbox.value = to_bool(config_loaded.get("west", True))
            east_checkbox.value = to_bool(config_loaded.get("east", True))

            with output:
                clear_output()
                print(f"Settings loaded from '{ini_path}'.")

        except Exception as e:
            with output:
                clear_output()
                print("Loading error :", e)
 """

    def load_config(button):
        import os

        def to_bool(value):
            return str(value).strip().lower() in ("true", "1", "yes")

        ini_path = None
        config_loaded = None

        try:
            import tkinter as tk
            from tkinter import filedialog

            root = tk.Tk()
            root.withdraw()
            ini_path = filedialog.askopenfilename(
                filetypes=[("Namelist files", "*.nml")]
            )
            if not ini_path or not os.path.exists(ini_path):
                raise FileNotFoundError("No file selected or file doesn't exist")

            # Assume load_namelist_agrif is defined elsewhere and loads your .nml into a dict-like object
            config_loaded = load_namelist_agrif(ini_path)
            print(f"✅ Loaded with tkinter: {ini_path}")
            root.destroy()

        except Exception as e:
            # If tkinter fails or not available, fallback to Jupyter widgets
            from IPython.display import display, clear_output
            import ipywidgets as widgets

            def is_running_in_jupyter():
                try:
                    from IPython import get_ipython

                    return get_ipython() is not None
                except:
                    return False

            if is_running_in_jupyter():
                from pathlib import Path

                nml_files = sorted(Path(".").glob("*.nml"))
                options = (
                    [str(p) for p in nml_files]
                    if nml_files
                    else ["(no .nml files found)"]
                )
                default_file = options[0] if nml_files else None

                file_dropdown = widgets.Dropdown(
                    options=options,
                    value=default_file,
                    description="Select .nml:",
                    layout=widgets.Layout(width="80%"),
                )
                manual_input = widgets.Text(
                    value="",
                    placeholder="Or enter file path manually",
                    description="File Path:",
                    layout=widgets.Layout(width="80%"),
                )
                load_btn = widgets.Button(description="Load")
                msg_output = widgets.Output()

                def manual_load_clicked(btn):
                    nonlocal ini_path, config_loaded
                    with msg_output:
                        clear_output()
                        path_str = manual_input.value.strip() or file_dropdown.value
                        ini_path = Path(path_str)
                        if not ini_path.exists():
                            print(f"❌ File not found: {ini_path}")
                            return
                        try:
                            config_loaded = load_namelist_agrif(str(ini_path))
                            print(f"✅ Loaded file: {ini_path}")

                            # Update widget values with loaded config
                            coef.value = int(config_loaded.get("coef", coef.value))
                            imin.value = int(config_loaded.get("imin", imin.value))
                            imax.value = int(config_loaded.get("imax", imax.value))
                            jmin.value = int(config_loaded.get("jmin", jmin.value))
                            jmax.value = int(config_loaded.get("jmax", jmax.value))
                            hmin.value = float(config_loaded.get("hmin", hmin.value))
                            hmax.value = float(config_loaded.get("hmax", hmax.value))
                            interp_rad.value = int(
                                config_loaded.get("interp_rad", interp_rad.value)
                            )
                            rfact.value = float(config_loaded.get("rfact", rfact.value))
                            smooth_meth.value = config_loaded.get(
                                "smooth_meth", smooth_meth.value
                            )
                            topofile.value = config_loaded.get(
                                "topofile", topofile.value
                            )
                            shp_file.value = config_loaded.get(
                                "shp_file", shp_file.value
                            )
                            output_file.value = config_loaded.get(
                                "output_file", output_file.value
                            )
                            parent_grid_field.value = config_loaded.get(
                                "parent_grid", parent_grid_field.value
                            )
                            sgl_connect.value = to_bool(
                                config_loaded.get("sgl_connect", "False")
                            )
                            sgl_index1.value = int(
                                config_loaded.get("sgl_index1", sgl_index1.value)
                            )
                            sgl_index2.value = int(
                                config_loaded.get("sgl_index2", sgl_index2.value)
                            )
                            north_checkbox.value = to_bool(
                                config_loaded.get("north", True)
                            )
                            south_checkbox.value = to_bool(
                                config_loaded.get("south", True)
                            )
                            west_checkbox.value = to_bool(
                                config_loaded.get("west", True)
                            )
                            east_checkbox.value = to_bool(
                                config_loaded.get("east", True)
                            )

                        except Exception as err:
                            print(f"Loading error: {err}")

                load_btn.on_click(manual_load_clicked)

                with output:
                    clear_output()
                    display(
                        widgets.VBox(
                            [
                                widgets.HTML("<b>🧭 Manual selection of .nml file</b>"),
                                file_dropdown,
                                manual_input,
                                load_btn,
                                msg_output,
                            ]
                        )
                    )

            else:
                print(
                    "❌ Unable to load config: tkinter not available and not running in Jupyter."
                )
                print("Error:", e)

        else:
            # If tkinter succeeded, update widgets immediately
            coef.value = int(config_loaded.get("coef", coef.value))
            imin.value = int(config_loaded.get("imin", imin.value))
            imax.value = int(config_loaded.get("imax", imax.value))
            jmin.value = int(config_loaded.get("jmin", jmin.value))
            jmax.value = int(config_loaded.get("jmax", jmax.value))
            hmin.value = float(config_loaded.get("hmin", hmin.value))
            hmax.value = float(config_loaded.get("hmax", hmax.value))
            interp_rad.value = int(config_loaded.get("interp_rad", interp_rad.value))
            rfact.value = float(config_loaded.get("rfact", rfact.value))
            smooth_meth.value = config_loaded.get("smooth_meth", smooth_meth.value)
            topofile.value = config_loaded.get("topofile", topofile.value)
            shp_file.value = config_loaded.get("shp_file", shp_file.value)
            output_file.value = config_loaded.get("output_file", output_file.value)
            parent_grid_field.value = config_loaded.get(
                "parent_grid", parent_grid_field.value
            )
            sgl_connect.value = to_bool(config_loaded.get("sgl_connect", "False"))
            sgl_index1.value = int(config_loaded.get("sgl_index1", sgl_index1.value))
            sgl_index2.value = int(config_loaded.get("sgl_index2", sgl_index2.value))
            north_checkbox.value = to_bool(config_loaded.get("north", True))
            south_checkbox.value = to_bool(config_loaded.get("south", True))
            west_checkbox.value = to_bool(config_loaded.get("west", True))
            east_checkbox.value = to_bool(config_loaded.get("east", True))

            with output:
                from IPython.display import clear_output

                clear_output()
                print(f"Settings loaded from '{ini_path}'.")

    save_button.on_click(save_config)
    load_button.on_click(load_config)

    def create_section(title, *widgets_list):
        return VBox([HTML(f"<h3>{title}</h3>")] + list(widgets_list))

    # Accordion sections
    accordion = Accordion(
        children=[
            create_section("AGRIF Parameters", coef, imin, imax, jmin, jmax),
            create_section(
                "Smoothing Parameters", hmin, hmax, interp_rad, rfact, smooth_meth
            ),
            create_section("Files", topofile, shp_file, output_file, parent_grid_field),
            create_section(
                "Open Boundary Conditions",
                north_checkbox,
                south_checkbox,
                west_checkbox,
                east_checkbox,
                merging_area_box,
            ),
            create_section("Single Connect", sgl_connect, sgl_index1, sgl_index2),
        ]
    )
    accordion.set_title(0, "AGRIF Parameters")
    accordion.set_title(1, "Smoothing Parameters")
    accordion.set_title(2, "Files")
    accordion.set_title(3, "Open Boundary Conditions")
    accordion.set_title(4, "Single Connect")

    display(VBox([accordion, HBox([save_button, load_button]), output]))
    return lambda: saved_config
