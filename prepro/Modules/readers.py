import json
import re


def load_jsonc(path):
    """Load a JSONC (JSON with // and /* */ comments) file."""
    with open(path, "r") as f:
        content = f.read()
    # Remove line and block comments
    content = re.sub(r"//.*?$", "", content, flags=re.MULTILINE)
    content = re.sub(r"/\*.*?\*/", "", content, flags=re.DOTALL)
    return json.loads(content)


def lookvar(section, key, config_file="readers.jsonc"):
    """
    Generalized lookvar function.

    :param section: e.g. 'Topo', 'Tide', 'IBC'
    :param key: e.g. 'etopo5', 'tpxo9', 'mercator'
    :param config_file: path to the JSONC config file
    :return: dict corresponding to the mapping
    """
    config = load_jsonc(config_file)

    try:
        return config[section][key]
    except KeyError as e:
        raise ValueError(
            f"Could not find mapping for section '{section}', key '{key}'"
        ) from e
