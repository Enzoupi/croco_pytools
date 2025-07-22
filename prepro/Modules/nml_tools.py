# --- Dependencies ---------------------------------------------------------
import os
import configparser
#from IPython.display import Javascript, display
from IPython import get_ipython

# --- Functions ------------------------------------------------------------


def load_namelist(filename):
    """
    Load and parse a grid.nml file into a typed dictionary structure.

    Parameters:
        filename (str): Path to the configuration file.

    Returns:
        dict: Parsed and typed configuration.
    """
    if not os.path.isfile(filename):
        raise FileNotFoundError(f"The file '{filename}' does not exist.")

    config = configparser.ConfigParser()
    config.read(filename)

    result = {}

    for section in config.sections():
        result[section] = {}
        for key, value in config[section].items():
            # Auto-detect and convert type
            if value.lower() in ("true", "false"):
                result[section][key] = config.getboolean(section, key)
            else:
                try:
                    result[section][key] = config.getint(section, key)
                except ValueError:
                    try:
                        result[section][key] = config.getfloat(section, key)
                    except ValueError:
                        result[section][key] = value  # Leave as string

    return result


def read_namelist_section(config, Section):
    """
    To create a notebook cell with part of the namelist section

    Parameters:
        namelist dict (obj): config read with load_namelist
        Section (str): selected section of the namelist

    Returns:
        notebook cell
    """
    # Read the appropriate section in the namelist
    section = Section
    section_data = config[section]

    # Format the section's data into Python syntax
    lines = [f'    "{k}": {repr(v)}' for k, v in section_data.items()]
    section_dict = "section_data = {\n" + ",\n".join(lines) + "\n}"
    update_code = (
    "# Save updated section back to config dict\n"
    "config[section] = section_data"
    )
    insert_code = f"# Edit values for section: {section}\nsection = '{section}'\n{section_dict}\n\n{update_code}"


# ---- Full code to insert into the next cell ----



    #param_lines = [f'    "{key}": {config[section][key]}' for key in config[section]]
    #dict_code = "params = {\n" + ",\n".join(param_lines) + "\n}"

    # Create the code for the new cell
    #cell_code = f"# Input / output files \n {dict_code}"
    # code_to_insert = f"""# Input / output files 
    # {dict_code}
    # """

    # Insert a code cell below
    get_ipython().set_next_input(insert_code, replace=False)

    ## Inject new cell with JavaScript
    #js_code = f"""
    #var code = `{code_to_insert}`;
    #var cell = Jupyter.notebook.insert_cell_below('code');
    #cell.set_text(code);
    #cell.execute();
    #"""

    #display(Javascript(js_code))


def save_namelist(filename, saved_config):

    config = configparser.ConfigParser()
    for section, params in saved_config.items():
        config[section] = {key: str(value) for key, value in params.items()}

    with open(filename, "w") as configfile:
        config.write(configfile)
        print(f"Settings have been saved to '{filename}'.")

