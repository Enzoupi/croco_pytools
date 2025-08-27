import numpy as np
import Modules.netcdf_tools as nc_tools
import netCDF4 as netcdf
import cftime
from datetime import datetime
import Modules.readers as readers
from Modules.crocogrid import CrocoGrid
from Modules.tides_tools import TidesData, PotTide, EgbertCorrection, PhaseMKB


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

    def create_nc(self, config):
        filename = config["Tides_Output"]["croco_frc"]
        print(f"Saving CROCO tide file: {filename}")

        grdobj = CrocoGrid()
        grdobj.read(config["Tides_Croco_Grid"]["grd_file"])
        tides_data = TidesData(config)

        Correction_ssh = config["Tides_Options"]["Correction_ssh"]
        Correction_uv = config["Tides_Options"]["Correction_uv"]
        Yini = config["Tides_Options"]["Correction_ini_date_Yini"]
        Mini = config["Tides_Options"]["Correction_ini_date_Mini"]
        Dini = config["Tides_Options"]["Correction_ini_date_Dini"]
        Yorig = config["Tides_Options"]["Correction_origin_date_Yorig"]
        Morig = config["Tides_Options"]["Correction_origin_date_Morig"]
        Dorig = config["Tides_Options"]["Correction_origin_date_Dorig"]
        use_calendar = config["Tides_Options"]["use_calendar"]
        if use_calendar:
            print("USE CALENDAR is set to True, Origin date is forced to 1900/01/01")
            Yorig = 1900
            Morig = 1
            Dorig = 1
        invert_phase = readers.lookvar("Tides", tides_data.input_data)["invert_phase"]
        date_ini = cftime.datetime(Yini, Mini, Dini)
        date_orig = cftime.datetime(Yorig, Morig, Dorig)

        available_names = tides_data.available_tides_names
        available_periods = tides_data.available_tides_periods

        # Open once for creating and writing
        with netcdf.Dataset(filename, "w", format="NETCDF4") as nc:
            nc.created = datetime.now().isoformat()
            nc.type = "CROCO tide file produced by croco_pytools"

            # Dimensions
            nc.createDimension("xi_rho", grdobj.lon.shape[1])
            nc.createDimension("eta_rho", grdobj.lon.shape[0])
            nc.createDimension("tide_period", None)

            # Initialize base variables
            var_defs = build_var_defs(cur=tides_data.cur, pot=tides_data.pot)

            # Create all variables from the dictionary
            for var_name, var_info in var_defs.items():
                nc_tools.create_nc_variable(
                    nc,
                    var_name,
                    var_info["dtype"],
                    var_info["dims"],
                    var_info["attrs"],
                )

            nc.Nodal_Correction = (
                f"Origin time is {str(date_orig)}"
                if (Correction_ssh or Correction_uv)
                else "No nodal correction"
            )
            nc.Nodal_Correction_Info = (
                f"Nodal correction on ssh: {Correction_ssh}, "
                f"Nodal correction on uv: {Correction_uv}"
            )
            nc.setncattr("Correction_ssh", int(Correction_ssh))
            nc.setncattr("Correction_uv", int(Correction_uv))
            nc.Date_Origin = str(date_orig)
            nc.Date_Init = str(date_ini)
            nc.setncattr("cur", int(tides_data.cur))
            nc.setncattr("pot", int(tides_data.pot))
            nc.setncattr("use_calendar", int(use_calendar))
            nc.reader = tides_data.input_data
            nc.setncattr("invert_phase", int(invert_phase))

            tides_list = [
                t.strip() for t in config["Tides_Options"]["tides_waves"].split(",")
            ]
            multi_files = config["Tides_Input"]["multi_files"]
            vars_list = (
                ["H"]
                + (["cur"] if tides_data.cur else [])
                + (["pot"] if tides_data.pot else [])
            )

            for i, tide in enumerate(tides_list):
                print(f"\nProcessing wave: {tide}")
                index = np.argwhere(available_names == tide.lower())
                if not len(index):
                    print(f"  Wave '{tide}' not found.")
                    continue
                index = index[0][0]
                period = float(available_periods[index])
                nc["tide_period"][i] = period

                if multi_files:
                    tndx = i
                else:
                    tndx = np.argwhere(np.abs(tides_data.ntides - period) < 1e-3)
                    if len(tndx) == 0:
                        raise ValueError(f"Wave '{tide}' not found in input")
                    tndx = (
                        tndx[0]
                        if len(tndx) == 1
                        else np.argwhere(np.abs(tides_data.ntides - period) < 1e-4)[0]
                    )

                amp_corr, phase_corr = nodal_correction(
                    tide, date_ini, date_orig, period, Correction_ssh, Correction_uv
                )

                process_wave_component(
                    nc,
                    i,
                    tide,
                    period,
                    invert_phase,
                    amp_corr,
                    phase_corr,
                    grdobj,
                    tides_data,
                    vars_list,
                )


def get_available_tides_names_periods():
    tmp_tides_param = np.loadtxt(
        "./Modules/tides.txt", skiprows=3, comments="^", usecols=(0, 4), dtype=str
    )
    tmp_tides_names = tmp_tides_param[:, 0].tolist()
    tmp_tides_names = [x.lower() for x in tmp_tides_names]
    available_tides_periods = tmp_tides_param[:, 1].tolist()
    available_tides_names = np.array(tmp_tides_names)
    return available_tides_periods, available_tides_names


def apply_correction(data_complex, cor_amp, cor_phase, invert_phase=False):
    amp = np.ma.abs(data_complex) * cor_amp
    angle = np.ma.angle(data_complex)
    if invert_phase:
        phase = angle * (-180) / np.pi - cor_phase * 180 / np.pi
    else:
        phase = angle * 180 / np.pi - cor_phase * 180 / np.pi

    return amp, np.mod(phase, 360)


def process_wave_component(
    nc,
    i,
    tide,
    period,
    invert_phase,
    correction_amp,
    correction_phase,
    grdobj,
    tides_data,
    vars_list,
):
    tndx = tides_data.get_index_for_tide(period, tide)

    for var in vars_list:
        if var == "H":
            tide_complex, _ = tides_data.interp_tides("H", tndx)
            amp, phase = apply_correction(
                tide_complex,
                correction_amp,
                correction_phase,
                invert_phase,
            )
            nc["tide_Eamp"][i, :, :] = amp * grdobj.maskr
            nc["tide_Ephase"][i, :, :] = phase * grdobj.maskr

        elif var == "cur":
            u_complex, v_complex, _ = tides_data.interp_tides("cur", tndx)
            u_amp, u_phase = apply_correction(
                u_complex,
                correction_amp,
                correction_phase,
                invert_phase,
            )
            v_amp, v_phase = apply_correction(
                v_complex,
                correction_amp,
                correction_phase,
                invert_phase,
            )
            major, ecc, inc, cur_phase = tides_data.ap2ep(
                u_amp, u_phase, v_amp, v_phase
            )
            nc["tide_Cmin"][i, :, :] = major * ecc * grdobj.maskr
            nc["tide_Cmax"][i, :, :] = major * grdobj.maskr
            nc["tide_Cangle"][i, :, :] = inc * grdobj.maskr
            nc["tide_Cphase"][i, :, :] = cur_phase * grdobj.maskr

        elif var == "pot":
            coef = PotTide.get(tide.lower(), [1, 0])

            lon, lat = grdobj.lon, grdobj.lat
            coslat2 = np.cos(np.deg2rad(lat)) ** 2
            sin2lat = np.sin(2.0 * np.deg2rad(lat))
            if period < 13:
                Pamp = correction_amp * coef[0] * coef[1] * coslat2
                Ppha = np.mod(-2 * lon - correction_phase * 180 / np.pi, 360)
            elif period < 26:
                Pamp = correction_amp * coef[0] * coef[1] * sin2lat
                Ppha = np.mod(-lon - correction_phase * 180 / np.pi, 360)
            else:
                Pamp = correction_amp * coef[0] * coef[1] * (1 - 1.5 * coslat2)
                Ppha = np.mod(-correction_phase * 180 / np.pi, 360)
            nc["tide_Pamp"][i, :, :] = Pamp * grdobj.maskr
            nc["tide_Pphase"][i, :, :] = Ppha * grdobj.maskr


def nodal_correction(
    tide, date_ini, date_orig, period, correction_ssh=False, correction_uv=False
):
    """
    Compute amplitude and phase corrections for a given tide.

    Returns:
        amp_corr, phase_corr
    """
    t0 = cftime.date2num(date_orig, "seconds since 1992-01-01:00:00:00")

    if correction_ssh or correction_uv:
        correction = EgbertCorrection(date_ini)
        pf, pu, mkB = correction.correct(tide)
        phase_ref = mkB + np.deg2rad(t0 / (period * 10))
        amp_corr = pf
        phase_corr = phase_ref + pu
    else:
        mkB = PhaseMKB.get(tide)
        phase_ref = mkB + np.deg2rad(t0 / (period * 10))
        amp_corr = 1
        phase_corr = phase_ref

    return amp_corr, phase_corr


def build_var_defs(cur=False, pot=False):
    """Build NetCDF variable definitions for tide file creation."""
    var_defs = {
        "tide_period": {
            "dtype": "f8",
            "dims": ("tide_period",),
            "attrs": {"long_name": "Tide angular period", "units": "Hours"},
        },
        "tide_Ephase": {
            "dtype": "f8",
            "dims": ("tide_period", "eta_rho", "xi_rho"),
            "attrs": {"long_name": "Tidal elevation phase angle", "units": "Degrees"},
        },
        "tide_Eamp": {
            "dtype": "f8",
            "dims": ("tide_period", "eta_rho", "xi_rho"),
            "attrs": {"long_name": "Tidal elevation amplitude", "units": "Meter"},
        },
    }

    if cur:
        var_defs.update(
            {
                "tide_Cmin": {
                    "dtype": "f8",
                    "dims": ("tide_period", "eta_rho", "xi_rho"),
                    "attrs": {
                        "long_name": "Tidal current ellipse semi-minor axis",
                        "units": "m.s-1",
                    },
                },
                "tide_Cmax": {
                    "dtype": "f8",
                    "dims": ("tide_period", "eta_rho", "xi_rho"),
                    "attrs": {
                        "long_name": "Tidal current ellipse semi-major axis",
                        "units": "m.s-1",
                    },
                },
                "tide_Cangle": {
                    "dtype": "f8",
                    "dims": ("tide_period", "eta_rho", "xi_rho"),
                    "attrs": {
                        "long_name": "Tidal current inclination angle",
                        "units": "Degrees",
                    },
                },
                "tide_Cphase": {
                    "dtype": "f8",
                    "dims": ("tide_period", "eta_rho", "xi_rho"),
                    "attrs": {
                        "long_name": "Tidal current phase angle",
                        "units": "Degrees",
                    },
                },
            }
        )

    if pot:
        var_defs.update(
            {
                "tide_Pamp": {
                    "dtype": "f8",
                    "dims": ("tide_period", "eta_rho", "xi_rho"),
                    "attrs": {
                        "long_name": "Tidal potential amplitude",
                        "units": "Meter",
                    },
                },
                "tide_Pphase": {
                    "dtype": "f8",
                    "dims": ("tide_period", "eta_rho", "xi_rho"),
                    "attrs": {
                        "long_name": "Tidal potential phase angle",
                        "units": "Degrees",
                    },
                },
            }
        )

    return var_defs
