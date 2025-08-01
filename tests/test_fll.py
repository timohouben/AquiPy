# -*- coding: utf-8 -*-
import unittest
from aquipy.head import Head
from aquipy.baseflow import BaseFlow
import numpy as np


class TestFllSingleFaccProvided(unittest.TestCase):
    def setUp(self):
        """"""
        project_dir = "data/spaital"
        self.head1 = Head(project_dir, id="testfll1")
        self.head1.dem_tiff = "data/spaital/srtm_final_test.tiff"
        self.head1.river_tiff = "data/spaital/river_final_test.tiff"
        self.head1.location = (633064, 5516011)
        self.head1.facc_thresh = 100

    def test_fll_l0(self):
        """Test the calculation of a flow line length."""
        self.head1.get_fll(which="direct", layers=["flowdir", "river"])
        self.assertAlmostEqual(self.head1.aquifer_length, 954, 1)
        self.assertAlmostEqual(self.head1.x, 534, 5)

    def test_fll_l1(self):
        """Test the calculation of a flow line length."""
        self.head1.get_fll(which="direct", smooth_fldir=1, layers=["flowdir", "river"])
        self.assertAlmostEqual(self.head1.aquifer_length, 2173, 1)
        self.assertAlmostEqual(self.head1.x, 1753, 1)

    def test_fll_l2(self):
        """Test the calculation of a flow line length."""
        self.head1.get_fll(which="direct", smooth_fldir=2, layers=["flowdir", "river"])
        self.assertAlmostEqual(self.head1.aquifer_length, 2230, 1)
        self.assertAlmostEqual(self.head1.x, 1810, 1)

    def test_fll_l3(self):
        """Test the calculation of a flow line length."""
        self.head1.get_fll(which="direct", smooth_fldir=3, layers=["flowdir", "river"])
        self.assertAlmostEqual(self.head1.aquifer_length, 2973, 1)
        self.assertAlmostEqual(self.head1.x, 2553, 1)

    def test_fll_l4(self):
        """Test the calculation of a flow line length."""
        self.head1.get_fll(which="direct", smooth_fldir=4, layers=["flowdir", "river"])
        self.assertAlmostEqual(self.head1.aquifer_length, 2973, 1)
        self.assertAlmostEqual(self.head1.x, 2553, 1)


class TestFllSingleFaccCalculated100IsBoundary(unittest.TestCase):
    def setUp(self):
        """"""
        project_dir = "data/spaital/is_boundary"
        self.head1 = Head(project_dir, id="testfll2")
        self.head1.dem_tiff = (
            "data/spaital/is_boundary/SRTM_final_clip_for_boundary_test-32767.tiff"
        )
        self.head1.location = (510532, 5508653)
        self.head1.facc_thresh = 100

    def test_fll_l0(self):
        """Test the calculation of a flow line length."""
        self.head1.get_fll(
            which="direct", layers=["dem", "river"], no_data_value=-32767
        )
        self.assertAlmostEqual(self.head1.aquifer_length, 935, 1)
        self.assertAlmostEqual(self.head1.x, 578, 1)


class TestFllSingleFaccProvided(unittest.TestCase):
    def setUp(self):
        """"""
        project_dir = "data/spaital"
        self.head1 = Head(project_dir, id="testfll3")
        self.head1.dem_tiff = "data/spaital/srtm_final_test.tiff"
        self.head1.river_tiff = "data/spaital/river_final_test.tiff"
        self.head1.location = (633064, 5516011)
        self.head1.facc_thresh = 100

    def test_fll_l0(self):
        """Test the calculation of a flow line length."""
        self.head1.get_fll(which="direct", layers=["flowdir", "river"])
        self.assertAlmostEqual(self.head1.aquifer_length, 954, 1)
        self.assertAlmostEqual(self.head1.x, 534, 5)

    def test_fll_l1(self):
        """Test the calculation of a flow line length."""
        self.head1.get_fll(which="direct", smooth_fldir=1, layers=["flowdir", "river"])
        self.assertAlmostEqual(self.head1.aquifer_length, 2173, 1)
        self.assertAlmostEqual(self.head1.x, 1753, 1)

    def test_fll_l2(self):
        """Test the calculation of a flow line length."""
        self.head1.get_fll(which="direct", smooth_fldir=2, layers=["flowdir", "river"])
        self.assertAlmostEqual(self.head1.aquifer_length, 2230, 1)
        self.assertAlmostEqual(self.head1.x, 1810, 1)

    def test_fll_l3(self):
        """Test the calculation of a flow line length."""
        self.head1.get_fll(which="direct", smooth_fldir=3, layers=["flowdir", "river"])
        self.assertAlmostEqual(self.head1.aquifer_length, 2973, 1)
        self.assertAlmostEqual(self.head1.x, 2553, 1)

    def test_fll_l4(self):
        """Test the calculation of a flow line length."""
        self.head1.get_fll(which="direct", smooth_fldir=4, layers=["flowdir", "river"])
        self.assertAlmostEqual(self.head1.aquifer_length, 2973, 1)
        self.assertAlmostEqual(self.head1.x, 2553, 1)

    def tearDown(self):
        """Will be run after each test"""
        pass


class TestFllSingleFaccCalculated100(unittest.TestCase):
    def setUp(self):
        """"""
        project_dir = "data/spaital"
        self.head1 = Head(project_dir, id="testfll4")
        self.head1.dem_tiff = "data/spaital/srtm_final_test.tiff"
        # loading synthetic series which do not fit to the point
        self.head1.head = np.loadtxt(
            "data/ogs_models/1000_38.5802_1.00e-05_1.00e-06/head_ogs_obs_00500_mean.txt"
        )
        self.head1.recharge = np.loadtxt(
            "data/ogs_models/1000_38.5802_1.00e-05_1.00e-06/rfd_curve#1_y_values.txt"
        )
        self.head1.time_step_size = 86400
        self.head1.location = (633064, 5516011)
        self.head1.facc_thresh = 100
        self.head1.export_series()

    def test_fll_l0(self):
        """Test the calculation of a flow line length."""
        self.head1.get_fll(which="direct", layers=["dem", "river"])
        self.assertAlmostEqual(self.head1.aquifer_length, 690, 1)
        self.assertAlmostEqual(self.head1.x, 534, 1)

    def test_fll_l2(self):
        """Test the calculation of a flow line length."""
        self.head1.get_fll(which="direct", smooth_fldir=2, layers=["dem", "river"])
        self.assertAlmostEqual(self.head1.aquifer_length, 2090, 1)
        self.assertAlmostEqual(self.head1.x, 1810, 1)

    def test_fll_l3(self):
        """Test the calculation of a flow line length."""
        self.head1.get_fll(which="direct", smooth_fldir=3, layers=["dem", "river"])
        self.assertAlmostEqual(self.head1.aquifer_length, 2833, 1)
        self.assertAlmostEqual(self.head1.x, 2553, 1)

    def test_fll_l4(self):
        """Test the calculation of a flow line length."""
        self.head1.get_fll(which="direct", smooth_fldir=4, layers=["dem", "river"])
        self.assertAlmostEqual(self.head1.aquifer_length, 2833, 1)
        self.assertAlmostEqual(self.head1.x, 2553, 1)


class TestFllSingleFaccCalculated500(unittest.TestCase):
    def setUp(self):
        """"""
        project_dir = "data/spaital"
        self.head1 = Head(project_dir, id="testfll5")
        self.head1.dem_tiff = "data/spaital/srtm_final_test.tiff"
        self.head1.location = (633064, 5516011)
        self.head1.facc_thresh = 500

    def test_fll_l0(self):
        """Test the calculation of a flow line length."""
        self.head1.get_fll(which="direct", layers=["dem", "river"])
        self.assertAlmostEqual(self.head1.aquifer_length, 690, 1)
        self.assertAlmostEqual(self.head1.x, 534, 1)

    def test_fll_l2(self):
        """Test the calculation of a flow line length."""
        self.head1.get_fll(which="direct", smooth_fldir=2, layers=["dem", "river"])
        self.assertAlmostEqual(self.head1.aquifer_length, 2090, 1)
        self.assertAlmostEqual(self.head1.x, 1810, 1)

    def test_fll_l3(self):
        """Test the calculation of a flow line length."""
        self.head1.get_fll(which="direct", smooth_fldir=3, layers=["dem", "river"])
        self.assertAlmostEqual(self.head1.aquifer_length, 2833, 1)
        self.assertAlmostEqual(self.head1.x, 2553, 1)

    def test_fll_l4(self):
        """Test the calculation of a flow line length."""
        self.head1.get_fll(which="direct", smooth_fldir=4, layers=["dem", "river"])
        self.assertAlmostEqual(self.head1.aquifer_length, 2833, 1)
        self.assertAlmostEqual(self.head1.x, 2553, 1)


class TestFllSingleFaccCalculated(unittest.TestCase):
    def setUp(self):
        """"""
        project_dir = "data/spaital"
        self.head1 = Head(project_dir, id="testfll6")
        self.head1.dem_tiff = "data/spaital/srtm_final_test.tiff"
        self.head1.location = (633064, 5516011)
        self.head1.facc_thresh = 1000

    def test_fll_l0(self):
        """Test the calculation of a flow line length."""
        self.head1.get_fll(which="direct", layers=["dem", "river"])
        self.assertAlmostEqual(self.head1.aquifer_length, 690, 1)
        self.assertAlmostEqual(self.head1.x, 534, 1)

    def test_fll_l2(self):
        """Test the calculation of a flow line length."""
        self.head1.get_fll(which="direct", smooth_fldir=2, layers=["dem", "river"])
        self.assertAlmostEqual(self.head1.aquifer_length, 2090, 1)
        self.assertAlmostEqual(self.head1.x, 1810, 1)

    def test_fll_l3(self):
        """Test the calculation of a flow line length."""
        self.head1.get_fll(which="direct", smooth_fldir=3, layers=["dem", "river"])
        self.assertAlmostEqual(self.head1.aquifer_length, 2833, 1)
        self.assertAlmostEqual(self.head1.x, 2553, 1)

    def test_fll_l4(self):
        """Test the calculation of a flow line length."""
        self.head1.get_fll(which="direct", smooth_fldir=4, layers=["dem", "river"])
        self.assertAlmostEqual(self.head1.aquifer_length, 2833, 1)
        self.assertAlmostEqual(self.head1.x, 2553, 1)


if __name__ == "__main__":
    unittest.main()
