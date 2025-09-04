import json
import re
from sympy import sympify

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


class aforc_class:
    def __init__(self):
        self.raw_name = {}
        self.units = {}
        self.conv_cff = {}
        self.iscumul =  {}
        self.filename = {}

    def add_var(self, key, value):
        self.raw_name[key] = value

    def set_conv(self, key, conv_cff):
        self.conv_cff[key] = float(sympify(conv_cff))
        
    def set_cumul(self, key, iscumul):
        self.iscumul[key] = iscumul

    def file_name(self, key, value):
        self.filename[key] = value

    def get_var(self, key):
        return self.raw_name.get(key, None)

    def get_conv_cff(self, key):
        return self.conv_cff.get(key,None)
    
    def get_iscumul(self, key):
        return self.iscumul.get(key,None)

    def get_filename(self, key):
        return self.filename.get(key, None)

def create_class(var_info,multifiles):
    variables = aforc_class()
    for elt in var_info:
        variables.add_var(elt,var_info[elt][0])
        variables.set_conv(elt,var_info[elt][1])
        variables.set_cumul(elt,var_info[elt][2])
        if multifiles:
            variables.file_name(elt,var_info[elt][3])
    return variables


