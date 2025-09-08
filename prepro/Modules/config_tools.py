# --- Dependencies ---------------------------------------------------------
import os
import configparser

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
            if value is None:
                result[section][key] = None
                continue

            value = value.strip()  # remove leading/trailing spaces

            try:
                # Allow lists, numbers, arithmetic expressions
                result[section][key] = eval(value, {"__builtins__": None})
            except Exception:
                # Fallback for booleans
                if isinstance(value, str) and value.lower() in ("true", "false"):
                    result[section][key] = value.lower() == "true"
                else:
                    result[section][key] = value  # leave as string

    return result


def save_ini(filename, saved_config):
    config = configparser.ConfigParser()
    for section, params in saved_config.items():
        config[section] = {key: str(value) for key, value in params.items()}

    with open(filename, "w") as configfile:
        config.write(configfile)
        print(f"Settings have been saved to '{filename}'.")
