import xarray as xr
import numpy as np


def get_lon_convention(lonvals):
    lonmax = np.nanmax(lonvals)
    return "0_360" if lonmax > 180 else "-180_180"


class InputData:
    """
    Class for input data: functions to read dataset,
    and manage indices of the domain (manage continuity around 0 and 180°)
    """

    def __repr__(self):
        return str(self.__dict__.keys())

    def __init__(self, **kwargs):
        self.input_file = kwargs.pop("input_file", [])
        self.dico = kwargs.pop("dico", [])
        self.ds = kwargs.pop("ds", [])

    def select_area(self, crocogrd, bry=None):
        def lon_conv(self, lonname, crocogrd):
            """
            Detect data longitude convention,
            if it differs from croco, reorganize the dataset
            to match croco convention
            """
            # Get CROCO convetion
            croco_convention = crocogrd.lon_conv()

            # Detect input data longitude convention
            londata = getattr(self.ds, lonname)
            ds_convention = get_lon_convention(londata)
            # print(f"  Dataset longitude convention: {ds_convention}")

            # Normalize if conventions differ
            if croco_convention != ds_convention:
                # print("  Longitude conventions differ, dataset will be re-organized")
                if croco_convention == "-180_180":
                    new_lon = ((londata + 180) % 360) - 180
                else:
                    new_lon = londata % 360
                # Sort only if needed
                if not np.all(np.diff(new_lon) > 0):
                    # print("  Sorting dataset by new longitude")
                    self.ds = self.ds.assign_coords({lonname: new_lon}).sortby(new_lon)
                else:
                    self.ds = self.ds.assign_coords({lonname: new_lon})
            else:
                # print("  Longitude conventions match, no transformation needed")
                new_lon = londata

            return self.ds, new_lon

        # Open dataset
        print("  Read file(s): ", self.input_file)
        self.ds = xr.open_dataset(self.input_file, decode_times=True)

        for lonname, latname in zip(
            [self.dico["lonr"], self.dico["lonu"], self.dico["lonv"]],
            [self.dico["latr"], self.dico["latu"], self.dico["latv"]],
        ):
            if lonname in self.ds:
                # print("\n  Checking data longitude coordinate: ", lonname)
                # print("  Manage longitude conventions")
                # Put the dataset in the same convention than CROCO
                self.ds, new_lon = lon_conv(self, lonname, crocogrd)

                # Add buffer zone (e.g. slightly larger zone) to extract data around CROCO grid or boundary
                # to be consolidated, as the factor 5 was set manually and it did not work with a factor 2 on benguela...
                dl = 5.0 * np.abs(np.diff(new_lon)[0])
                # print(
                #    "  Add buffer zone (e.g. slightly larger zone) to extract data around CROCO grid or boundary. Buffer zone size is: ",
                #    dl,
                # )

                lonmin = crocogrd.lonmin() - dl
                lonmax = crocogrd.lonmax() + dl
                latmin = crocogrd.latmin() - dl
                latmax = crocogrd.latmax() + dl

                print(
                    "  Input data extracted within ",
                    lonmin,
                    "_",
                    lonmax,
                    "\n                             ",
                    latmin,
                    "_",
                    latmax,
                )

                # Select sub-domain around the croco grid area
                self.ds = self.ds.where(
                    (self.ds[latname] >= latmin) & (self.ds[latname] <= latmax) &
                    (self.ds[lonname] >= lonmin) & (self.ds[lonname] <= lonmax),
                    drop=True
                )

