#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
xarray horizontal regridder
"""
import os
import numpy as np
from scipy import sparse
import xarray as xr

from .__init__ import PyCrocoError

from .grid import ds2grid
from .core.xyregrid import XYRegridder as CoreXYRegridder


class XYRegridder:
    """Horizontal regridder"""

    allowed_methods = ["conservative", "bilinear"]

    def __init__(
        self, ds_src_grid, ds_dst_grid, method, weights_file=None, src_mask=None, dst_mask=None, num_threads=0
    ):
        self.ds_src_grid = ds_src_grid
        self.ds_dst_grid = ds_dst_grid
        src_grid = ds2grid(ds_src_grid, src_mask)
        dst_grid = ds2grid(ds_dst_grid, dst_mask)

        self.core_regridder = CoreXYRegridder(src_grid, dst_grid, method, num_threads=num_threads)

        # Load weights
        self.weights_file = weights_file
        if weights_file and os.path.exists(weights_file):
            self.load_weights(weights_file)

    @property
    def src_grid(self):
        return self.core_regridder.src_grid

    @property
    def dst_grid(self):
        return self.core_regridder.dst_grid

    def compute_weights(self):
        self.core_regridder.compute_weights()

    def save_weights(self, weights_file):
        ww = self.core_regridder.weights_args
        ds = xr.Dataset(
            {
                "row_indices": ("nsparse", ww["row_indices"]),
                "col_indices": ("nsparse", ww["col_indices"]),
                "weights_data": ("nsparse", ww["weights_data"]),
                "valid_dst_points": ("n_dst", ww["valid_dst_points"]),
            },
            attrs={"shape": ww["shape"]},
        )
        if os.path.exists(weights_file):
            os.remove(weights_file)
        ds.to_netcdf(weights_file)
        return ds

    def load_weights(self, weights_file):
        ds = xr.open_dataset(weights_file)
        shape = tuple(ds.attrs["shape"])
        self.core_regridder.weights_args = ww = {
            "row_indices": ds["row_indices"].values,
            "col_indices": ds["col_indices"].values,
            "weights_data": ds["weights_data"].values,
            "valid_dst_points": ds["valid_dst_points"].values,
            "shape": shape,
        }
        self.core_regridder.weights = sparse.csr_matrix(
            (ww["weights_data"], (ww["row_indices"], ww["col_indices"])), shape=shape
        )
        self.core_regridder._valid_dst_mask = ww["valid_dst_points"]
        ds.close()

    def regrid(self, data: xr.DataArray, skipna=False, na_thres=1.0) -> xr.DataArray:

        # Regrid data
        da = xr.apply_ufunc(
            self.core_regridder.regrid,
            data,
            input_core_dims=[self.src_grid["dims"]],
            output_core_dims=[self.dst_grid["dims"]],
            exclude_dims=set(self.src_grid["dims"]),
            kwargs={"skipna": skipna, "na_thres": na_thres},
            vectorize=True,
            dask="parallel",
            keep_attrs=True,
            dask_gufunc_kwargs={"output_size": self.dst_grid["sizes"]},
            output_dtypes=[np.float64],
        )

        # Coordinates
        dst_coords = dict(
            (name, dac)
            for (name, dac) in da.coords.items()
            if not set(dac.dims).intersection(self.dst_grid["dims"])
        )
        dst_coords.update(self.dst_grid["coords"])
        da = da.assign_coords(dst_coords)

        # Save weights
        if self.weights_file and not os.path.exists(self.weights_file):
            self.save_weights(self.weights_file)

        return da
