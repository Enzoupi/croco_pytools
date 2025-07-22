import ipywidgets as widgets
from IPython.display import clear_output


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
