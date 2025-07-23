import ipywidgets as widgets
from IPython.display import clear_output
from scipy.spatial import distance
import numpy as np
from Modules.plot_tools import plot_grid
import matplotlib.pyplot as plt
import cartopy.crs as ccrs
from IPython.display import display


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
        [old_value_widget, new_value_widget, update_button, output]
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
    x, y = grid.lon, grid.lat
    coords = np.column_stack((x.ravel(), y.ravel()))
    data = getattr(grid, field)

    # prepare widgets
    editor_widgets = create_map_edit_widget(value_type=data.dtype)
    old_value_widget = editor_widgets["old_value_widget"]
    new_value_widget = editor_widgets["new_value_widget"]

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
        plot_grid(grid, figure, ax, shp_file=shp_file, zview=field, plot_shape=True)
        plt.show()

    display(editor_widgets["box"], figure_output)

    focused_index = [None]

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

        # update data
        i, j = focused_index[0]
        data[i, j] = new_val

        # redraw figure
        with figure_output:
            clear_output(wait=True)
            fig, ax = plt.subplots(
                figsize=(6, 5), subplot_kw={"projection": proj}, constrained_layout=True
            )
            plot_grid(grid, fig, ax, shp_file=shp_file, zview=field, plot_shape=True)
            plt.show()

        status.value = "Update complete ✅"

    # update button action
    editor_widgets["update_button"].on_click(
        lambda b: on_update(old_value_widget.value, new_value_widget.value)
    )
    figure.canvas.mpl_connect("button_press_event", on_click)
