import ipywidgets as widgets
from IPython.display import clear_output
from scipy.spatial import distance
import numpy as np
from Modules.plot_tools import plot_grid
import matplotlib.pyplot as plt
import cartopy.crs as ccrs
from IPython.display import display

import netCDF4
from matplotlib.widgets import RectangleSelector


def create_edit_widget(config, section):
    if section not in config:
        print(f"Section '{section}' not found.")
        print(f"Available sections : {list(config.keys())}")
        return

    section_data = config[section]

    widgets_dict = {}
    for key, val in section_data.items():
        if isinstance(val, bool):
            w = widgets.Checkbox(value=val, description=key)
        elif isinstance(val, int):
            w = widgets.IntText(value=val, description=key)
        elif isinstance(val, float):
            w = widgets.FloatText(value=val, description=key)
        else:
            w = widgets.Text(
                value=str(val), description=key, layout=widgets.Layout(width="80%")
            )
        widgets_dict[key] = w

    save_button = widgets.Button(description="Save changes")
    output = widgets.Output()

    def on_save_clicked(b):
        with output:
            clear_output()
            for k, widget in widgets_dict.items():
                orig_val = section_data[k]
                new_val = widget.value
                if isinstance(orig_val, bool):
                    section_data[k] = bool(new_val)
                elif isinstance(orig_val, int):
                    try:
                        section_data[k] = int(new_val)
                    except ValueError:
                        print(f"Warning: could not convert {k} to int")
                elif isinstance(orig_val, float):
                    try:
                        section_data[k] = float(new_val)
                    except ValueError:
                        print(f"Warning: could not convert {k} to float")
                else:
                    section_data[k] = str(new_val)
            config[section] = section_data
            print(f"Section '{section}' updated!")

    save_button.on_click(on_save_clicked)

    widget_list = [widgets_dict[k] for k in section_data.keys()]

    return widgets.VBox(widget_list + [save_button, output])


def create_map_edit_widget(value_type="float", on_update=None):
    """
    General editing widget for any field value (float or int).

    Parameters:
    - value_type: 'float' or 'int'
    - on_update: callback function (old_value, new_value) -> None
    """

    old_value_widget = widgets.FloatText(
        value=0.0, description="Old value:", disabled=True
    )
    if value_type == "int":
        new_value_widget = widgets.IntText(value=0, description="New value:")
    else:
        new_value_widget = widgets.FloatText(value=0.0, description="New value:")

    update_button = widgets.Button(description="Update")

    # apply_button = widgets.Button(description="Apply")
    # undo_button = widgets.Button(description="Undo")
    # save_path_widget = widgets.Text(value=f"field_edited.nc", description="Save path:")
    # save_button = widgets.Button(description="Save")
    # status_label = widgets.Label("Click or select an area.")

    # selection_mode = "point"
    # rectangle_selector = None

    output = widgets.Output()

    def on_update_click(b):
        with output:
            clear_output()
            old = old_value_widget.value
            new = new_value_widget.value
            if on_update:
                on_update(old, new)

    update_button.on_click(on_update_click)

    widget_box = widgets.VBox(
        [
            old_value_widget,
            new_value_widget,
            update_button,
            # widgets.HBox([update_button, undo_button]),
            # widgets.HBox([save_path_widget, save_button]),
            # status_label,
        ]
    )

    # return {
    #     "box": widget_box,
    #     # "mode_selector": mode_selector,
    #     "old_value_widget": old_value_widget,
    #     "new_value_widget": new_value_widget,
    #     "status_label": status_label,
    #     "undo_button": undo_button,
    #     "update_button": update_button,
    #     "save_path_widget": save_path_widget,
    #     "save_button": save_button,
    #     "output": output,
    # }
    return {
        "box": widget_box,
        "old_value_widget": old_value_widget,
        "new_value_widget": new_value_widget,
        "update_button": update_button,
        # "status_label": status_label,
        "output": output,
    }


def map_editor_widget(grid, field, shp_file=None, proj=ccrs.PlateCarree()):
    # field data
    x, y = grid.lon, grid.lat
    coords = np.column_stack((x.ravel(), y.ravel()))
    data = getattr(grid, field)
    data_history = [np.copy(data)]

    # prepare widgets
    editor_widgets = create_map_edit_widget(value_type=data.dtype)
    old_value_widget = editor_widgets["old_value_widget"]
    new_value_widget = editor_widgets["new_value_widget"]
    # status_label = editor_widgets["status_label"]
    # undo_button = editor_widgets["undo_button"]
    update_button = editor_widgets["update_button"]

    undo_button = widgets.Button(description="Undo")
    save_path_widget = widgets.Text(value=f"{field}.nc", description="Save path:")
    save_button = widgets.Button(description="Save")
    status_label = widgets.Label("Click or select an area.")

    selection_mode = "point"
    rectangle_selector = None

    # save_path_widget = editor_widgets["save_path_widget"]
    # save_path_widget.value = f"{field}.nc"

    # save_button = editor_widgets["save_button"]

    mode_selector = widgets.Dropdown(
        options=["point", "rectangle"], value="point", description="Mode:"
    )

    # thib
    selection_mode = "point"
    rectangle_selector = None
    selection_bounds = None

    # progress bar defined here
    print("Be patient, it may take a while to create the figure, or to update it!")
    # Create a simple status label instead of a real progress bar
    status = widgets.Label(value="")
    display(status)

    # Create the output container
    figure_output = widgets.Output()

    # Initial plot
    with figure_output:
        figure, ax = plt.subplots(
            figsize=(6, 5), subplot_kw={"projection": proj}, constrained_layout=True
        )
        plot_grid(
            grid,
            figure,
            ax,
            shp_file=shp_file,
            zview=field,
            plot_shape=True,
            plot_mesh=True,
        )
        plt.show()

    # ========== MODE HANDLING ==========

    def on_mode_change(change):
        nonlocal selection_mode, rectangle_selector
        new_mode = change["new"]
        selection_mode = new_mode

        if rectangle_selector:
            rectangle_selector.set_active(False)
            rectangle_selector = None

        if new_mode == "rectangle":
            rectangle_selector = RectangleSelector(
                ax,
                on_rectangle_select,
                useblit=True,
                button=[1],
                minspanx=5,
                minspany=5,
                spancoords="pixels",
                interactive=True,
            )
            status_label.value = "Draw a rectangle to select area"
        elif new_mode == "point":
            status_label.value = "Click on a point to select a cell"

    def on_rectangle_select(eclick, erelease):
        nonlocal selection_bounds
        x1, y1 = eclick.xdata, eclick.ydata
        x2, y2 = erelease.xdata, erelease.ydata
        x_min, x_max = min(x1, x2), max(x1, x2)
        y_min, y_max = min(y1, y2), max(y1, y2)
        selection_bounds = (x_min, x_max, y_min, y_max)

        mask = (x >= x_min) & (x <= x_max) & (y >= y_min) & (y <= y_max)
        values = grid.maskr[mask]
        if values.size > 0:
            old_value_widget.value = int(values[0])
        # focused_i = None
        # focused_j = None
        focused_index[0] = (None, None)
        status_label.value = f"Selected rectangle: ({x_min:.2f}, {y_min:.2f}) → ({x_max:.2f}, {y_max:.2f})"

    # function that will be used to search the good index
    def closest_node(pt, nodes):
        idx = distance.cdist([pt], nodes).argmin()
        return idx, np.unravel_index(idx, x.shape)

    # function to retrieve the value of the field on click
    def on_click(event):
        if event.inaxes != ax or event.xdata is None:
            return
        pt = (event.xdata, event.ydata)
        idx, (i, j) = closest_node(pt, coords)
        focused_index[0] = (i, j)
        old_value_widget.value = data[i, j]

    def on_update(old_val, new_val):
        status.value = "Updating..."

        # Save previous map
        data_history.append(np.copy(data))

        if selection_mode == "point" and focused_index[0] is not None:
            # ===== MODE POINT =====
            i, j = focused_index[0]
            data[i, j] = new_val
            status_label.value = f"Updated cell at ({i}, {j})"

        elif selection_mode == "rectangle" and "selection_bounds" in locals():
            # ===== MODE RECTANGLE =====
            x_min, x_max, y_min, y_max = selection_bounds
            mask = (x >= x_min) & (x <= x_max) & (y >= y_min) & (y <= y_max)

            data[mask] = new_val
            status_label.value = (
                f"Updated {np.count_nonzero(mask)} cells in selected area"
            )

        # redraw figure
        with figure_output:
            clear_output(wait=True)
            fig, ax = plt.subplots(
                figsize=(6, 5), subplot_kw={"projection": proj}, constrained_layout=True
            )

            xlim = ax.get_xlim() if ax.has_data() else None
            ylim = ax.get_ylim() if ax.has_data() else None

            ax.clear()

            plot_grid(
                grid,
                fig,
                ax,
                shp_file=shp_file,
                zview=field,
                plot_shape=True,
                plot_mesh=True,
            )

            if xlim and np.all(np.isfinite(xlim)):
                ax.set_xlim(xlim)
            else:
                ax.set_xlim(x.min(), x.max())

            if ylim and np.all(np.isfinite(ylim)):
                ax.set_ylim(ylim)
            else:
                ax.set_ylim(y.min(), y.max())

            plt.show()

        status.value = "Update complete ✅"

    def on_undo_click(b):
        if len(data_history) > 1:
            data_history.pop()
            data[:, :] = data_history[-1]
            with figure_output:
                clear_output(wait=True)
                fig, ax = plt.subplots(
                    figsize=(6, 5),
                    subplot_kw={"projection": proj},
                    constrained_layout=True,
                )
                plot_grid(
                    grid,
                    fig,
                    ax,
                    shp_file=shp_file,
                    zview=field,
                    plot_shape=True,
                    plot_mesh=True,
                )
                plt.show()

        else:
            print("Nothing to undo.")

    def on_save_click(b):
        path = save_path_widget.value
        array_to_save = data.astype(data.dtype)
        ny, nx = array_to_save.shape
        with netCDF4.Dataset(path, "w", format="NETCDF4") as ds:
            ds.createDimension("eta_rho", ny)
            ds.createDimension("xi_rho", nx)
            var = ds.createVariable(
                field, array_to_save.dtype.str, ("eta_rho", "xi_rho")
            )
            var[:, :] = array_to_save
        print(f"`{field}` saved to: {path}")

    # thib
    focused_index = [None]

    mode_selector.observe(on_mode_change, names="value")
    undo_button.on_click(on_undo_click)
    save_button.on_click(on_save_click)

    editor_widgets["update_button"].on_click(
        lambda b: on_update(old_value_widget.value, new_value_widget.value)
    )
    figure.canvas.mpl_connect("button_press_event", on_click)

    on_mode_change({"new": mode_selector.value})

    widget_box = widgets.VBox(
        [
            old_value_widget,
            new_value_widget,
            widgets.HBox([update_button, undo_button]),
            widgets.HBox([save_path_widget, save_button]),
            status_label,
        ]
    )
    display(mode_selector, widget_box, figure_output)
