# --- Dependencies ---------------------------------------------------------
import os
import configparser
import ast

# --- Functions ------------------------------------------------------------


def load_ini(filename):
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
    config.optionxform = str
    config.read(filename)

    result = {}

    for section in config.sections():
        result[section] = {}
        for key, value in config[section].items():
            try:
                # Safely evaluate as Python literal
                result[section][key] = ast.literal_eval(value)
            except (ValueError, SyntaxError):
                # Fallback: check for booleans manually
                if value.lower() in ("true", "false"):
                    result[section][key] = value.lower() == "true"
                else:
                    result[section][key] = value  # Leave as string

    return result


def save_ini(filename, saved_config):
    config = configparser.ConfigParser()
    for section, params in saved_config.items():
        config[section] = {key: str(value) for key, value in params.items()}

    with open(filename, "w") as configfile:
        config.write(configfile)
        print(f"Settings have been saved to '{filename}'.")
