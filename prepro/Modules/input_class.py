import xarray as xr
import numpy as np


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
        # self.ds = []

    def open_dataset(self):

        print("  Read file(s):")
        for f in self.input_file:
            print(f"    {f}")

        # First pass to inspect shape (e.g., depth dimension size)
        tmp = xr.open_mfdataset(
            self.input_file, combine="nested", concat_dim=self.dico["time_dim"]
        )
        depth = tmp[self.dico["depth"]]

        # Now open with consistent Dask behavior
        self.ds = xr.open_mfdataset(
            self.input_file,
            chunks={self.dico["depth"]: len(depth)},
            decode_times=True,
            combine="nested",
            concat_dim=self.dico["time_dim"],
        )

    def select_area(self, crocogrd, bry=None):
        def get_lon_convention(lonvals):
            lonmax = np.nanmax(lonvals)
            return "0_360" if lonmax > 180 else "-180_180"

        def croco_lon_conv(crocogrd):
            # Detect croco grid longitude convention
            croco_convention = get_lon_convention(crocogrd.lon)
            print(f"  CROCO longitude convention: {croco_convention}")
            # Information about the domain
            if croco_convention == "-180_180":
                crosses_0 = crocogrd.lonmin() < 0 and crocogrd.lonmax() > 0
                print(f"  CROCO grid crosses prime meridian: {crosses_0}")
            else:
                crosses_dl = (crocogrd.lonmax() - crocogrd.lonmin()) > 180
                print(f"  CROCO grid crosses dateline: {crosses_dl}")

            return croco_convention

        def data_lon_conv(self, lonname, croco_convention):
            londata = getattr(self.ds, lonname)
            # Detect input data longitude convention
            ds_convention = get_lon_convention(londata)
            print(f"  Dataset longitude convention: {ds_convention}")
            # Normalize if conventions differ
            if croco_convention != ds_convention:
                print("  Longitude conventions differ, dataset will be re-organized")
                if croco_convention == "-180_180":
                    new_lon = ((londata + 180) % 360) - 180
                else:
                    new_lon = londata % 360
                # Sort only if needed
                if not np.all(np.diff(new_lon) > 0):
                    print("  Sorting dataset by new longitude")
                    self.ds = self.ds.assign_coords({lonname: new_lon}).sortby(new_lon)
                else:
                    self.ds = self.ds.assign_coords({lonname: new_lon})
            else:
                print("  Longitude conventions match, no transformation needed")
                new_lon = londata

            return self.ds, new_lon

        # Get CROCO convetion
        croco_convention = croco_lon_conv(crocogrd)

        # Open dataset
        self.open_dataset()

        for lonname, latname in zip(
            [self.dico["lonr"], self.dico["lonu"], self.dico["lonv"]],
            [self.dico["latr"], self.dico["latu"], self.dico["latv"]],
        ):
            if lonname in self.ds:
                print("\n  Checking data longitude coordinate: ", lonname)
                print("  Manage longitude conventions")
                # Put the dataset in the same convention than CROCO
                self.ds, new_lon = data_lon_conv(self, lonname, croco_convention)

                # Add buffer zone (e.g. slightly larger zone) to extract data around CROCO grid or boundary
                # to be consolidated, as the factor 5 was set manually and it did not work with a factor 2 on benguela...
                dl = 4.0 * np.abs(np.diff(new_lon)[0])
                print(
                    "  Add buffer zone (e.g. slightly larger zone) to extract data around CROCO grid or boundary. Buffer zone size is: ",
                    dl,
                )

                if bry is None:
                    lonmin = crocogrd.lonmin() - dl
                    lonmax = crocogrd.lonmax() + dl
                    latmin = crocogrd.latmin() - dl
                    latmax = crocogrd.latmax() + dl

                elif bry == "east":
                    dl = dl * 10
                    lonmin = crocogrd.lonmax() - dl
                    lonmax = crocogrd.lonmax() + dl
                    latmin = crocogrd.latmin() - dl
                    latmax = crocogrd.latmax() + dl

                elif bry == "west":
                    dl = dl * 10
                    lonmin = crocogrd.lonmin() - dl
                    lonmax = crocogrd.lonmin() + dl
                    latmin = crocogrd.latmin() - dl
                    latmax = crocogrd.latmax() + dl

                elif bry == "south":
                    dl = dl * 10
                    lonmin = crocogrd.lonmin() - dl
                    lonmax = crocogrd.lonmax() + dl
                    latmin = crocogrd.latmin() - dl
                    latmax = crocogrd.latmin() + dl

                elif bry == "north":
                    dl = dl * 10
                    lonmin = crocogrd.lonmin() - dl
                    lonmax = crocogrd.lonmax() + dl
                    latmin = crocogrd.latmax() - dl
                    latmax = crocogrd.latmax() + dl

                # Note: TODO in the previous version of the tools bdy was selected on rho,u,v points.
                #       here I have chosen to search for rho points only, then put the interpolated
                #       to u,v grid if necessary.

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
                self.ds = self.ds.sel(
                    {
                        latname: slice(latmin, latmax),
                        lonname: slice(lonmin, lonmax),
                    }
                )
