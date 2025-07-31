import numpy as np


class CrocoTides(object):
    def __init__(self):
        self.tides_Cmin = (None,)
        self.tides_Cmax = (None,)
        self.tides_Cangle = (None,)
        self.tides_Cphase = (None,)
        self.tides_Pamp = (None,)
        self.tides_Pphase = (None,)
        self.tides_Eamp = (None,)
        self.tides_Ephase = (None,)
        self.tides_period = (None,)
        self.nodal_correction = None
        self.date_ini = None
        self.date_orig = None
        self.use_calendar = None
        self.correction_ssh = None
        self.correction_uv = None
        self.tides_list = None
        self.cur = None
        self.pot = None
        self.input_file_ssh = None
        self.input_file_u = None
        self.input_file_v = None
        self.input_type = None  # Amp_Phase or Re_Im

        self.available_tides_periods, self.available_tides_names = (
            get_available_tides_names_periods()
        )

    def read(self, filename):
        print("Reading CROCO tide file: %s" % filename)
        # TODO


def get_available_tides_names_periods():
    tmp_tides_param = np.loadtxt(
        "./Modules/tides.txt", skiprows=3, comments="^", usecols=(0, 4), dtype=str
    )
    tmp_tides_names = tmp_tides_param[:, 0].tolist()
    tmp_tides_names = [x.lower() for x in tmp_tides_names]
    available_tides_periods = tmp_tides_param[:, 1].tolist()
    available_tides_names = np.array(tmp_tides_names)
    return available_tides_periods, available_tides_names
