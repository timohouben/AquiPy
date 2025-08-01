# -*- coding: utf-8 -*-
import unittest
import numpy as np
import pandas as pd
from aquipy.netcdf_helpers import extract_timeseries_kernel
from aquipy.head import Head


class TestExtractTimeseriesKernel(unittest.TestCase):
    def setUp(self):
        """Set up the parameters"""
        self.path = "data/netcdf/"
        self.fname = "recharge_adjust_1950-2020_GDM_DE1_monmean_box_7_7.1_50.1_50.nc"
        self.xvalue = 7.0354
        self.yvalue = 50.0523
        self.varstring = "recharge"
        self.xstring = "lon"
        self.ystring = "lat"
        self.timestring = "time"
        self.scaler = 1

    def test_kernel1(self):
        """Test the extract_timeseries_kernel function with kernel = 1"""
        kernel = 1
        time_timeseries_df, center_location = extract_timeseries_kernel(
            self.path,
            self.fname,
            self.xvalue,
            self.yvalue,
            self.varstring,
            self.xstring,
            self.ystring,
            self.timestring,
            kernel,
            self.scaler,
            wellid="TestExtractTimeseriesKernel1"
        )
        time_series_compare = np.round(
            pd.read_csv(
                "data/netcdf/7.0354_50.0523_7.0390625_50.0546875_kernel_1_recharge_compare.txt"
            )["recharge"].values,
            5,
        )
        self.assertListEqual(
            list(time_series_compare),
            list(np.round(time_timeseries_df["recharge"].values, 5)),
        )

    def test_kernel5(self):
        """Test the extract_timeseries_kernel function with kernel = 5"""
        kernel = 5
        time_timeseries_df, center_location = extract_timeseries_kernel(
            self.path,
            self.fname,
            self.xvalue,
            self.yvalue,
            self.varstring,
            self.xstring,
            self.ystring,
            self.timestring,
            kernel,
            self.scaler,
            wellid="TestExtractTimeseriesKernel5"
        )
        time_series_compare = np.round(
            pd.read_csv(
                "data/netcdf/7.0354_50.0523_7.0390625_50.0546875_kernel_5_recharge_compare.txt"
            )["recharge"].values,
            5,
        )
        self.assertListEqual(
            list(time_series_compare),
            list(np.round(time_timeseries_df["recharge"].values, 5)),
        )


class TestExtractTimeseriesKernelFromHead(unittest.TestCase):
    def setUp(self):
        """Set up the parameters"""
        self.head1 = Head("data/netcdf", id="TestExtractTimeseriesKernelFromHead")
        self.head1.output_dir=self.head1.project_dir
        self.head1.location = (7.0354, 50.0523)
        self.fname = "recharge_adjust_1950-2020_GDM_DE1_monmean_box_7_7.1_50.1_50.nc"
        self.head1.varstring = "recharge"
        self.head1.xstring = "lon"
        self.head1.ystring = "lat"
        self.head1.timestring = "time"
        self.head1.scaler = (1,)

    def test_kernel5_from_head(self):
        """Test the extract_timeseries_kernel function with kernel = 5 called from head class"""
        time_step_size = 86400
        self.head1.load_recharge_ts_nc(
            self.fname,
            self.head1.varstring,
            self.head1.xstring,
            self.head1.ystring,
            self.head1.timestring,
            self.head1.scaler,
            kernel=5,
        )
        time_series_compare = time_series_compare = np.round(
            pd.read_csv(
                "data/netcdf/7.0354_50.0523_7.0390625_50.0546875_kernel_5_recharge_compare.txt"
            )["recharge"].values,
            5,
        )
        self.assertListEqual(
            list(time_series_compare), list(np.round(self.head1.recharge, 5))
        )

if __name__ == "__main__":
    unittest.main()
