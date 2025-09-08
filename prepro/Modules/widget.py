import ipywidgets as widgets
from IPython.display import display, clear_output
from scipy.spatial import distance
import numpy as np
from Modules.plot_tools import plot_grid, create_fig_ax, get_central_longitude
import matplotlib.pyplot as plt
import cartopy.crs as ccrs
import netCDF4
from matplotlib.widgets import RectangleSelector
from functools import partial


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
        ]
    )

    return {
        "box": widget_box,
        "old_value_widget": old_value_widget,
        "new_value_widget": new_value_widget,
        "update_button": update_button,
        "output": output,
    }


def map_editor_widget(grid, field, shp_file=None, proj=ccrs.PlateCarree()):
    # field data
    state = {
        "x_rho": None,
        "y_rho": None,
    }
    data = getattr(grid, field)
    data_history = [np.copy(data)]
    focused_index = [None]
    selection_bounds = [None]
    rectangle_selector = [None]
    mesh_ref = [None]
    fig_ref = [None]  # <-- fig ref
    ax_ref = [None]  # <-- axe ref
    colorbar_ref = [None]
    MAX_HISTORY = 20  # max number of history saved

    # === Widgets ===
    value_type = "int" if np.issubdtype(data.dtype, np.integer) else "float"
    editor_widgets = create_map_edit_widget(value_type=value_type)
    if field == "maskr":
        new_value_widget = widgets.Dropdown(
            options=[0, 1], value=1, description="New value:"
        )
        editor_widgets["new_value_widget"] = new_value_widget
        editor_widgets["box"].children = (
            editor_widgets["box"].children[0],
            new_value_widget,
            editor_widgets["update_button"],
        )

    old_value_widget = editor_widgets["old_value_widget"]

    undo_button = widgets.Button(description="Undo")
    save_path_widget = widgets.Text(
        value=f"../results/{field}.nc", description="Save path:"
    )
    save_button = widgets.Button(description="Save")
    status_label = widgets.HTML("Click or select an area.")
    mode_selector = widgets.Dropdown(
        options=["point", "rectangle"], value="point", description="Mode:"
    )
    title = widgets.HTML("<h2>Map Edition</h2>")
    status = widgets.Label("")

    init_status = widgets.Label(
        "Be patient, it may take a while to create the figure !"
    )
    display(init_status)

    figure_output = widgets.Output()

    # === internal functions ===

    def closest_node(pt, nodes):
        idx = distance.cdist([pt], nodes).argmin()
        return idx, np.unravel_index(idx, grid.lon.shape)

    def redraw_figure():
        with figure_output:
            clear_output(wait=True)

            fig, ax, x_rho, y_rho, x_psi, y_psi = create_fig_ax(grid)
            state["x_rho"] = x_rho
            state["y_rho"] = y_rho
            coords = np.column_stack((x_rho.ravel(), y_rho.ravel()))
            ax, mesh, colorbar = plot_grid(
                fig,
                ax,
                x_rho,
                y_rho,
                x_psi,
                y_psi,
                grid,
                shp_file=shp_file,
                zview=field,
                plot_shape=True,
                plot_mesh=True,
            )
            mesh_ref[0] = mesh
            fig_ref[0] = fig  # <-- Save ref fig
            ax_ref[0] = ax  # <-- Save ref axe
            colorbar_ref[0] = colorbar
            ax.set_title(f"Editing: {field}")
            plt.show()

            def on_rectangle_select(eclick, erelease):
                x1, y1 = eclick.xdata, eclick.ydata
                x2, y2 = erelease.xdata, erelease.ydata
                xmin, xmax = sorted([x1, x2])
                ymin, ymax = sorted([y1, y2])
                selection_bounds[0] = (xmin, xmax, ymin, ymax)

                mask = (
                    (x_rho >= xmin)
                    & (x_rho <= xmax)
                    & (y_rho >= ymin)
                    & (y_rho <= ymax)
                )
                values = grid.maskr[mask]
                if values.size > 0:
                    old_value_widget.value = float(values[0])
                focused_index[0] = (None, None)

                # Undo the shift from plot_tools create_fig_axes for display
                mid = get_central_longitude(ax)
                lonmin = (xmin + mid + 360) % 360
                lonmax = (xmax + mid + 360) % 360

                status_label.value = (
                    f"Rectangle (lon,lat) :<br>"
                    f"({lonmin:.3f},{ymin:.3f}) → ({lonmax:.3f},{ymax:.3f})"
                )
                print(f"Rectangle selection bounds: {selection_bounds[0]}")

            rectangle_selector[0] = RectangleSelector(
                ax,
                on_rectangle_select,
                useblit=True,
                button=[1],
                minspanx=5,
                minspany=5,
                spancoords="pixels",
                interactive=True,
            )
            rectangle_selector[0].set_active(mode_selector.value == "rectangle")

            def on_click(event):
                if event.inaxes != ax or event.xdata is None:
                    return
                # Undo the shift from plot_tools create_fig_axes for display
                mid = get_central_longitude(ax)
                lon = (event.xdata + mid + 360) % 360
                lat = event.ydata
                pt = (event.xdata, event.ydata)
                _, (i, j) = closest_node(pt, coords)
                focused_index[0] = (i, j)
                old_value_widget.value = float(data[i, j])
                status_label.value = (
                    f"Selected indexes : ({j}, {i})<br>"
                    f"Selected coordinates : ({lon:.3f}, {lat:.3f})"
                )

            def update_colorbar_on_zoom(event_ax, colorbar, fig, mesh, lon, lat, data):
                xlim = event_ax.get_xlim()
                ylim = event_ax.get_ylim()

                mask = (
                    (lon >= xlim[0])
                    & (lon <= xlim[1])
                    & (lat >= ylim[0])
                    & (lat <= ylim[1])
                )
                visible_values = data[mask]

                if visible_values.size > 0:
                    vmin = visible_values.min()
                    vmax = visible_values.max()

                    # Update mesh's color limits
                    mesh.set_clim(vmin, vmax)

                    # Update colorbar to reflect new mesh limits
                    colorbar.update_normal(mesh)

                    # Redraw figure
                    fig.canvas.draw_idle()

            handler = partial(
                update_colorbar_on_zoom,
                colorbar=colorbar,
                fig=fig,
                mesh=mesh,
                lon=grid.lon,
                lat=grid.lat,
                data=getattr(grid, field),
            )

            ax.callbacks.connect("xlim_changed", handler)
            ax.callbacks.connect("ylim_changed", handler)
            fig.canvas.mpl_connect("button_press_event", on_click)

    def update_values(old_val, new_val):
        status.value = "Updating..."
        x_rho = state["x_rho"]
        y_rho = state["y_rho"]

        if mode_selector.value == "point" and focused_index[0]:
            i, j = focused_index[0]
            data[i, j] = new_val
            status_label.value = f"Updated cell at ({i}, {j})"

        elif mode_selector.value == "rectangle" and selection_bounds[0]:
            print("selection_bounds:", selection_bounds[0])
            xmin, xmax, ymin, ymax = selection_bounds[0]
            mask = (x_rho >= xmin) & (x_rho <= xmax) & (y_rho >= ymin) & (y_rho <= ymax)
            data[mask] = new_val
            status_label.value = f"Updated {np.count_nonzero(mask)} cells."

        # Save current state to history
        if not np.array_equal(data_history[-1], data):
            data_history.append(np.copy(data))
            if len(data_history) > MAX_HISTORY:
                data_history.pop(0)  # remove the oldest

        # Update mesh quickly
        if mesh_ref[0] is not None and fig_ref[0] is not None:
            mesh_ref[0].set_array(data.ravel())
            fig_ref[0].canvas.draw_idle()

        status.value = "Done ✅"

    def on_mode_change(change):
        if rectangle_selector[0]:
            rectangle_selector[0].set_active(change["new"] == "rectangle")

    def on_undo_click(b):
        if len(data_history) > 1:
            data_history.pop()
            data[:, :] = data_history[-1]
            if mesh_ref[0] is not None and fig_ref[0] is not None:
                mesh_ref[0].set_array(data.ravel())
                fig_ref[0].canvas.draw_idle()
            status_label.value = "Undo done."
        else:
            status_label.value = "Nothing to undo."

    def on_save_click(b):
        path = save_path_widget.value
        with netCDF4.Dataset(path, "w", format="NETCDF4") as ds:
            ds.createDimension("eta_rho", data.shape[0])
            ds.createDimension("xi_rho", data.shape[1])
            var = ds.createVariable(field, data.dtype.str, ("eta_rho", "xi_rho"))
            var[:, :] = data
        status_label.value = f"Saved to {path}"

    # === Link callbacks ===
    mode_selector.observe(on_mode_change, names="value")
    undo_button.on_click(on_undo_click)
    save_button.on_click(on_save_click)
    editor_widgets["update_button"].on_click(
        lambda b: update_values(
            editor_widgets["old_value_widget"].value,
            editor_widgets["new_value_widget"].value,
        )
    )

    # === Initial display ===
    redraw_figure()

    # === User interface ===
    control_box = widgets.VBox(
        [
            title,
            mode_selector,
            editor_widgets["box"],
            widgets.HBox([undo_button, save_button]),
            save_path_widget,
            status_label,
            status,
        ]
    )

    layout = widgets.HBox(
        [control_box, figure_output],
        layout=widgets.Layout(align_items="flex-start"),  # optional: align to top
    )

    # Display them
    display(layout)
    # Clear "be patient..." message after loading
    init_status.value = ""


# --- WIDGETS FOR SIGMA VISU ---


def create_sigma_widget():
    """
    General editing widget for any field value (float or int).

    Parameters:
    - value_type: 'float' or 'int'
    - on_update: callback function (old_value, new_value) -> None
    """
    desc_style = {"description_width": "180px"}
    layout_small = widgets.Layout(width="300px")

    theta_s_slider = widgets.FloatSlider(
        value=5.0,
        min=0.0,
        max=10.0,
        step=0.1,
        description="theta_s (surface stretch)",
        style=desc_style,
        layout=layout_small,
    )
    theta_b_slider = widgets.FloatSlider(
        value=0.4,
        min=0.0,
        max=1.0,
        step=0.05,
        description="theta_b (bottom stretch)",
        style=desc_style,
        layout=layout_small,
    )
    hc_slider = widgets.FloatSlider(
        value=5.0,
        min=0.1,
        max=50.0,
        step=0.5,
        description="hc (critical depth)",
        style=desc_style,
        layout=layout_small,
    )
    rx0_slider = widgets.FloatSlider(
        value=0.1,
        min=0.01,
        max=0.2,
        step=0.005,
        description="Smoothing tol. (rx0)",
        style=desc_style,
        layout=layout_small,
    )
    N_slider = widgets.IntSlider(
        value=20,
        min=5,
        max=60,
        step=1,
        description="Vertical levels (N)",
        style=desc_style,
        layout=layout_small,
    )
    length_slider = widgets.IntSlider(
        value=20,
        min=2,
        max=100,
        step=2,
        description="Number of grid points",
        style=desc_style,
        layout=layout_small,
    )
    Vtransform_toggle = widgets.ToggleButtons(
        options=[1, 2],
        value=2,
        description="Vtransform",
        style=desc_style,
        layout=layout_small,
    )

    return {
        "theta_s": theta_s_slider,
        "theta_b": theta_b_slider,
        "hc": hc_slider,
        "rx0": rx0_slider,
        "N": N_slider,
        "length": length_slider,
        "Vtransform": Vtransform_toggle,
    }


def sigma_editor_widgets(croco_mode=False, grid_shape=None):
    """
    Creates sigma editor widgets and arranges them into a layout.

    Parameters:
    - croco_mode (bool): Whether CROCO grid-specific controls should be included
    - grid_shape (tuple): Required if croco_mode=True. Tuple (eta_rho, xi_rho)

    Returns:
    - editor_box: a VBox containing all widgets in proper layout
    - widgets_dict: dictionary of all individual widgets for programmatic use
    """
    desc_style = {"description_width": "180px"}
    layout_small = widgets.Layout(width="300px")

    sigma_widgets = create_sigma_widget()
    widgets_dict = sigma_widgets.copy()

    layout_rows = []

    # Row 1: theta_s, theta_b, hc
    layout_rows.append(
        widgets.HBox(
            [widgets_dict["theta_s"], widgets_dict["theta_b"], widgets_dict["hc"]]
        )
    )

    # Row 2: Vtransform, rx0, N
    layout_rows.append(
        widgets.HBox(
            [widgets_dict["Vtransform"], widgets_dict["rx0"], widgets_dict["N"]]
        )
    )

    # Row 3: Only length in non-CROCO, + others in CROCO
    if croco_mode:
        if grid_shape is None:
            raise ValueError("grid_shape must be provided when croco_mode=True")

        eta_rho, xi_rho = grid_shape

        # CROCO-specific widgets
        widgets_dict.update(
            {
                "direction": widgets.ToggleButtons(
                    options=["Row", "Column"],
                    description="Orientation:",
                    value="Row",
                    style=desc_style,
                    layout=layout_small,
                ),
                "show_croco": widgets.ToggleButton(
                    value=False,
                    description="Show CROCO Grid Profile",
                    layout=widgets.Layout(width="220px"),
                    style={"button_color": "#007acc", "font_weight": "bold"},
                ),
                "i_idx": widgets.BoundedIntText(
                    value=eta_rho // 2,
                    min=0,
                    max=eta_rho - 1,
                    step=1,
                    description="Index i (row):",
                    style=desc_style,
                    layout=widgets.Layout(width="250px"),
                ),
                "j_idx": widgets.BoundedIntText(
                    value=xi_rho // 2,
                    min=0,
                    max=xi_rho - 1,
                    step=1,
                    description="Index j (col):",
                    style=desc_style,
                    layout=widgets.Layout(width="250px"),
                ),
            }
        )

        layout_rows.append(
            widgets.HBox([widgets_dict["direction"], widgets_dict["length"]])
        )
        layout_rows.append(widgets.HBox([widgets_dict["i_idx"], widgets_dict["j_idx"]]))
        layout_rows.append(widgets.HBox([widgets_dict["show_croco"]]))
    else:
        layout_rows.append(widgets.HBox([widgets_dict["length"]]))

    # Final layout box
    editor_box = widgets.VBox(layout_rows)

    return editor_box, widgets_dict
