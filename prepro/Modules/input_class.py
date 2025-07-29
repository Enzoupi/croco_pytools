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
        self.ds = []

    def open_dataset(self):
        self.ds = xr.open_dataset(self.input_file)
        # put depth negative
        # if self.dico["depth"] in self.ds:
        #    depthname = self.dico["depth"]
        #    if self.ds[depthname][0]>0:
        #        self.ds[depthname] = self.ds[depthname] * (-1)

    def select_area(self, crocogrd):
        def get_lon_convention(lonvals):
            lonmax = np.nanmax(lonvals)
            return "0_360" if lonmax > 180 else "-180_180"

        # Detect croco grid longitude convention
        croco_convention = get_lon_convention(crocogrd.lon)
        print(f"→ CROCO longitude convention: {croco_convention}")
        # Information about the domain
        if croco_convention == "-180_180":
            crosses_0 = crocogrd.lonmin() < 0 and crocogrd.lonmax() > 0
            print(f"→ CROCO grid crosses prime meridian: {crosses_0}")
        else:
            crosses_dl = (crocogrd.lonmax() - crocogrd.lonmin()) > 180
            print(f"→ CROCO grid crosses dateline: {crosses_dl}")

        self.open_dataset()

        for lonname, latname in zip(
            [self.dico["lonr"], self.dico["lonu"], self.dico["lonv"]],
            [self.dico["latr"], self.dico["latu"], self.dico["latv"]],
        ):
            if lonname in self.ds:
                londata = getattr(self.ds, lonname)

                # Detect input data longitude convention
                ds_convention = get_lon_convention(londata)
                print(f"→ Dataset longitude convention: {ds_convention}")

                # Normalize if conventions differ
                if croco_convention != ds_convention:
                    print(
                        "→ Longitude conventions differ, dataset will be re-organized"
                    )
                    if croco_convention == "-180_180":
                        new_lon = ((londata + 180) % 360) - 180
                    else:
                        new_lon = londata % 360

                    # Sort only if needed
                    if not np.all(np.diff(new_lon) > 0):
                        print("→ Sorting dataset by new longitude")
                        self.ds = self.ds.assign_coords({lonname: new_lon}).sortby(
                            new_lon
                        )
                    else:
                        self.ds = self.ds.assign_coords({lonname: new_lon})
                else:
                    print("→ Longitude conventions match, no transformation needed")
                    new_lon = londata

                # Add buffer zone (e.g. slightly larger zone)
                # to extract data around CROCO grid
                # to be consolidated, as the factor 5 was set manually and it did not work with a factor 2 on benguela...
                dl = 10.0 * np.abs(np.diff(new_lon)[0])
                # dl = np.abs(new_lon[-1] - new_lon[-2]) * 2
                print("→ Buffer zone is ", dl)

                # Select sub-domain around the croco grid area
                self.ds = self.ds.sel(
                    {
                        latname: slice(crocogrd.latmin() - dl, crocogrd.latmax() + dl),
                        lonname: slice(crocogrd.lonmin() - dl, crocogrd.lonmax() + dl),
                    }
                )
