import xarray as xr
import numpy as np
import ibc_reader as dico

class ERA5Data:
    def __init__(self, era5_dir, year, month, crocogrd, variables):
        self.var = dico.lookvar('era5')
        self.crocogrd = crocogrd
        self.ncglo = {}

        for var in variables:
            try:
                filepath = f"{era5_dir}{self.var[var]}_Y{year}M{str(month).zfill(2)}.nc"
                self.ncglo[var] = xr.open_dataset(filepath)
            except FileNotFoundError:
                print(f"Warning: File not found for variable '{var}' at {filepath}")
                self.ncglo[var] = None
            except Exception as e:
                print(f"Error opening file for variable '{var}': {e}")
                self.ncglo[var] = None

        if 'T2M' in self.ncglo and self.ncglo['T2M'] is not None:
            ds = self.ncglo['T2M']
            self.time = ds.time.values
            if 'latitude' in ds.coords and 'longitude' in ds.coords:
                self.lat = ds.latitude.values
                self.lon = ds.longitude.values
            elif 'lat' in ds.coords and 'lon' in ds.coords:
                self.lat = ds.lat.values
                self.lon = ds.lon.values
            else:
                raise ValueError("Could not find latitude/longitude or lat/lon coordinates in the ERA5 file.")
            self.lonT, self.latT, self.idmin, self.idmax, self.jdmin, self.jdmax, self.period = self.handle_periodicity(self.crocogrd, 'r')
        else:
            self.time, self.lon, self.lat = [], [], []

    def get_var(self, var_name, time_idx):
        if var_name in self.ncglo and self.ncglo[var_name] is not None:
            return self.ncglo[var_name][self.var[var_name]].isel(time=time_idx).values
        else:
            print(f"Warning: Variable '{var_name}' not available.")
            return None

    def indx_bound(self, x, x0):
        n = x.shape[0]
        # Handle out of bounds cases first
        if x[1] > x[0]:  # Increasing array
            if x0 < x[0]: return -1
            if x0 >= x[-1]: return n
        else:  # Decreasing array
            if x0 > x[0]: return -1
            if x0 <= x[-1]: return n

        # Find the index using searchsorted, which is robust
        if x[1] > x[0]:  # Increasing
            return np.searchsorted(x, x0, side='right') - 1
        else:  # Decreasing
            return np.searchsorted(-x, -x0, side='right') - 1

    def handle_periodicity(self, crocogrd, grid, bdy=None):
        lon = self.lon
        lat = self.lat
        buffer_zone = np.abs(lon[-1] - lon[-2]) * 2
        geolim = [crocogrd.lonmin() - buffer_zone, crocogrd.lonmax() + buffer_zone, 
                  crocogrd.latmin() - buffer_zone, crocogrd.latmax() + buffer_zone]

        jmin = self.indx_bound(lat, geolim[2])
        jmax = self.indx_bound(lat, geolim[3])
        if jmin > 0: jmin -= 1
        if jmax < lat.shape[0] -1: jmax += 2

        imin = self.indx_bound(lon, geolim[0])
        imax = self.indx_bound(lon, geolim[1])

        period = 0
        if imin == -1 or imax == lon.shape[0]:
            lon_shifted = lon + 360
            imin = self.indx_bound(lon_shifted, geolim[0])
            imax = self.indx_bound(lon_shifted, geolim[1])
            if imin != -1 and imax != lon_shifted.shape[0]:
                lon = lon_shifted
                period = 360
            else: # Check other direction
                lon_shifted = lon - 360
                imin = self.indx_bound(lon_shifted, geolim[0])
                imax = self.indx_bound(lon_shifted, geolim[1])
                if imin != -1 and imax != lon_shifted.shape[0]:
                    lon = lon_shifted
                    period = -360

        if imin > 0: imin -= 1
        if imax < lon.shape[0] -1: imax += 1
        
        lon_out, lat_out = np.meshgrid(lon[imin:imax], lat[jmin:jmax])
        return lon_out, lat_out, imin, imax, jmin, jmax, period

    def var_periodicity(self, vname, l, k, bdy=""):
        imin, imax, jmin, jmax = self.idmin, self.idmax, self.jdmin, self.jdmax
        var_data = self.ncglo[vname][self.var[vname]]
        return var_data.isel(time=l, lat=slice(jmin, jmax), lon=slice(imin, imax)).values

    def close(self):
        for ds in self.ncglo.values():
            if ds is not None:
                ds.close()
