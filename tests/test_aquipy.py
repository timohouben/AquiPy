# -*- coding: utf-8 -*-
import unittest
from aquipy.head import Head
from aquipy.baseflow import BaseFlow
import numpy as np


class TestHeadSynthFrange(unittest.TestCase):
    def setUp(self):
        """Will be run before each test"""
        time_series = np.loadtxt(
            "data/ogs_models/1000_38.5802_1.00e-05_1.00e-06/head_ogs_obs_00500_mean.txt"
        )
        recharge = np.loadtxt(
            "data/ogs_models/1000_38.5802_1.00e-05_1.00e-06/rfd_curve#1_y_values.txt"
        )
        time_step_size = 86400
        self.head1 = Head(project_dir="data/", id="TestHeadSynthFrange")
        self.head1.head = time_series
        self.head1.time_step_size = time_step_size
        self.head1.recharge = recharge
        self.head1.output_dir = "test1_test_head_synth"
        self.head1.set_comment("testing head synthetic with scipyffthalf")
        self.head1.aquifer_length = 1000
        self.head1.x = 500

    def test_fit(self):
        """Test the calculation of the spectrum for synthetic data"""
        self.head1.calculate_head_spectrum()
        self.head1.calculate_recharge_spectrum()
        print("\nFitting power spectrum of head for synthetic data...")
        f5years = 1/(86400*365*5)
        f1week = 1/(86400*7)
        self.head1.fit(frange=[f5years, f1week])
        self.head1.plot_spectra(savefig=True)
        self.assertAlmostEqual(self.head1.T, 1.001052412227314e-06)
        self.assertAlmostEqual(self.head1.S, 1.0221672814986595e-05)
        self.head1.plot_timeseries()
        self.head1.export_series(generate_times = True)


class TestHeadSynth(unittest.TestCase):
    def setUp(self):
        """Will be run before each test"""
        time_series = np.loadtxt(
            "data/ogs_models/1000_38.5802_1.00e-05_1.00e-06/head_ogs_obs_00500_mean.txt"
        )
        recharge = np.loadtxt(
            "data/ogs_models/1000_38.5802_1.00e-05_1.00e-06/rfd_curve#1_y_values.txt"
        )
        time_step_size = 86400
        self.head1 = Head(project_dir="data/", id="TestHeadSynth")
        self.head1.head = time_series
        self.head1.time_step_size = time_step_size
        self.head1.recharge = recharge
        self.head1.output_dir = "test1_test_head_synth"
        self.head1.set_comment("testing head synthetic with scipyffthalf")
        self.head1.aquifer_length = 1000
        self.head1.x = 500

    def test_fit(self):
        """Test the calculation of the spectrum for synthetic data"""
        self.head1.calculate_head_spectrum()
        self.head1.calculate_recharge_spectrum()
        print("\nFitting power spectrum of head for synthetic data...")
        self.head1.fit()
        self.head1.plot_spectra(savefig=True)
        for i, j in zip(
            self.head1.res_means,
            [
                -0.00357,
                0.002349146301830553,
                0.00717614672756282,
                -0.004625121286176504,
                0.020067135025969664,
                0.19440044438807683,
            ],
        ):
            self.assertAlmostEqual(i, j, 5)
        self.assertAlmostEqual(self.head1.T, 1.001052412227314e-06)
        self.assertAlmostEqual(self.head1.S, 1.0221672814986595e-05)
        self.head1.plot_timeseries()
        self.head1.export_series(generate_times = True)


class TestHeadSynthXEqualL(unittest.TestCase):
    def setUp(self):
        """Check if error is correctly thrown when x = L"""
        time_series = np.loadtxt(
            "data/ogs_models/1000_38.5802_1.00e-05_1.00e-06/head_ogs_obs_00500_mean.txt"
        )
        recharge = np.loadtxt(
            "data/ogs_models/1000_38.5802_1.00e-05_1.00e-06/rfd_curve#1_y_values.txt"
        )
        time_step_size = 86400
        self.head1 = Head(project_dir="data/", id="TestHeadSynthXEqualL")
        self.head1.head = time_series
        self.head1.time_step_size = time_step_size
        self.head1.recharge = recharge
        self.head1.comment = "scipyffthalf"
        self.head1.aquifer_length = 1000
        self.head1.x = 1000

    def test_fit(self):
        """Test the calculation of the spectrum for synthetic data with x == L"""
        self.head1.calculate_head_spectrum()
        self.head1.calculate_recharge_spectrum()
        print("\nFitting power spectrum of head for synthetic data...")
        self.head1.fit()
        self.assertEqual(self.head1.T, None)
        self.assertEqual(self.head1.S, None)
        self.head1.plot_spectra(savefig=True)
        self.head1.export_series()
        self.assertEqual(self.head1.error, "x must not be equal to L")


class TestHeadSynthWelch(unittest.TestCase):
    def setUp(self):
        """Estimate power spectral density using Welch’s method. This leads to
        little errors in the estimated parameters compared to the 'scipyffthalf'
        option. Tested with numerical models.
        """
        time_series = np.loadtxt(
            "data/ogs_models/1000_38.5802_1.00e-05_1.00e-06/head_ogs_obs_00500_mean.txt"
        )
        recharge = np.loadtxt(
            "data/ogs_models/1000_38.5802_1.00e-05_1.00e-06/rfd_curve#1_y_values.txt"
        )
        time_step_size = 86400
        self.head1 = Head("data/", id="TestHeadSynthWelch")
        self.head1.comment = "scipywelch"
        self.head1.head = time_series
        self.head1.time_step_size = time_step_size
        self.head1.recharge = recharge
        self.head1.aquifer_length = 1000
        self.head1.x = 500

    def test_fit(self):
        """Test the calculation of the spectrum for synthetic data"""
        self.head1.calculate_head_spectrum(method="scipywelch")
        self.head1.calculate_recharge_spectrum(method="scipywelch")
        self.head1.fit()
        self.head1.plot_spectra(savefig=True)
        print("\nFitting power spectrum of head for synthetic data...")
        self.assertTrue(np.isnan(self.head1.res_means[0]))
        for i, j in zip(
            self.head1.res_means[1:],
          #  [0.036506, -0.006859, 4.2354203e-05, -0.016351, 0.002384, 0.178922],
          [-0.006859145814411605, 4.235420375534223e-05, -0.01635109075210082, 0.002384301494287066, 0.17892298942640167]
        ):
            self.assertAlmostEqual(i, j, 5)
        self.assertAlmostEqual(self.head1.T, 1.001052e-06)
        self.assertAlmostEqual(self.head1.S, 1.005507e-05)


class TestFllSingleFaccProvided(unittest.TestCase):
    def setUp(self):
        """Will be run before each test"""
        project_dir = "data/spaital"
        self.head1 = Head(project_dir, id="TestFllSingleFaccProvided")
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


class TestHeadRealGOF(unittest.TestCase):
    def setUp(self):
        """Will be run before each test"""
        self.head1 = Head("data/realistic", id="TestHeadRealGOF")
        self.head1.aquifer_length = 3000
        self.head1.x = 2500

    def test_fit(self):
        """Test the calculation of the spectrum for real data including GOF"""
        time_step_size = 86400
        self.head1.load_head_ts("gw_heads.csv", "gw_head_A", time_step_size)
        self.head1.load_recharge_ts("recharge.csv", "recharge", scaler=(0.001 / 86400))
        self.head1.prepare_time_series()
        self.head1.calculate_head_spectrum()
        self.head1.calculate_recharge_spectrum()
        print("\nFitting power spectrum of head for real data...")
        gof_bins_days = [365*30, 365 * 10, 365 * 1.2, 365 * 0.8, 90, 30, 7, 2]
        gof_bins = [1/(i*86400) for i in gof_bins_days]
        self.head1.fit(usegam=False, bins=gof_bins)
        self.head1.export_series()
        for i, j in zip(
            self.head1.res_means,
            [
                -0.0735606,
                0.1326094,
                0.0098567,
                0.5963502,
                1.1108963,
                2.2337796,
                3.2543183,
                ]
        ):
            self.assertAlmostEqual(i, j, 5)
        self.assertAlmostEqual(self.head1.T, 0.01193384349700203, 5)
        self.assertAlmostEqual(self.head1.S, 0.01779867146446858, 5)

    def tearDown(self):
        self.head1.plot_spectra()


class TestHeadReal(unittest.TestCase):
    def setUp(self):
        """Will be run before each test"""
        self.head1 = Head("data/realistic", id="TestHeadReal")
        self.head1.aquifer_length = 3000
        self.head1.x = 2500

    def test_fit(self):
        """Test the calculation of the spectrum for real data"""
        time_step_size = 86400
        self.head1.load_head_ts("gw_heads.csv", "gw_head_A", time_step_size)
        self.head1.load_recharge_ts("recharge.csv", "recharge", scaler=(0.001 / 86400))
        self.head1.prepare_time_series()
        self.head1.calculate_head_spectrum()
        self.head1.calculate_recharge_spectrum()
        print("\nFitting power spectrum of head for real data...")
        self.head1.fit(usegam=False, bins=[1e-9, 1e-8, 4e-8, 2e-7, 5e-7, 1e-6, 6e-6])
        self.head1.export_series()
        self.head1.save_attributes()
        for i, j in zip(
            self.head1.res_means,
                [
                    -0.04415218,
                    0.144732278,
                    0.694859026,
                    1.373392162,
                    2.038350462,
                    3.150561502,
                                 ]
        ):
            self.assertAlmostEqual(i, j, 5)
        self.assertAlmostEqual(self.head1.T, 0.01193384349700203, 5)
        self.assertAlmostEqual(self.head1.S, 0.01779867146446858, 5)

    def tearDown(self):
        self.head1.plot_spectra()


class TestHeadMhmGK(unittest.TestCase):
    """Test for mHM data set with Gauss Krüger coordinates."""

    def setUp(self):
        """Will be run before each test"""
        project_dir = "data/netcdf"
        self.head1 = Head(project_dir, id="TestHeadMhmGK")
        self.head1.aquifer_length = 3000
        self.head1.x = 2500

    def test_fit(self):
        """Test the calculation of the spectrum for real data and an mHM dataset
        for daily time step and Gauss Krüger CRS."""
        time_step_size = 86400
        self.head1.load_head_ts("gw_heads.csv", "gw_head_A", time_step_size)
        fname_recharge = (
            "mHM_recharge_Main_basin_1955-2019_daily_box_12_12.1_73_73.1.nc"
        )
        varstring = "recharge"
        xstring = "easting"
        ystring = "northing"
        timestring = "time"
        self.head1.location = (4388000.0, 5538000.0)
        self.head1.load_recharge_ts_nc(
            fname_recharge,
            varstring,
            xstring,
            ystring,
            timestring,
            scaler=(0.001 / 86400),
        )
        self.head1.prepare_time_series()
        self.head1.calculate_head_spectrum()
        self.head1.calculate_recharge_spectrum()
        print("\nFitting power spectrum of head for mHMGK...")
        self.head1.fit()
        self.assertAlmostEqual(self.head1.T, 0.0021379150328576283, 5)
        self.assertAlmostEqual(self.head1.S, 0.032585923458520814, 5)
        self.head1.plot_spectra()


class TestHeadMhmLatLon(unittest.TestCase):
    def setUp(self):
        """Will be run before each test"""
        project_dir = "data/netcdf"
        self.head1 = Head(project_dir, id="TestHeadMhmLatLon")
        self.head1.aquifer_length = 3000
        self.head1.x = 2500

    def test_fit(self):
        """Test the calculation of the spectrum for real data and an mHM dataset
        for daily time step and Lat/Lon CRS."""
        time_step_size = 86400
        self.head1.load_head_ts("gw_heads.csv", "gw_head_A", time_step_size)
        fname_recharge = "recharge_GDM_DE1_1951-2019_box_10_10.016_50_50.016.nc"
        varstring = "recharge"
        xstring = "lon"
        ystring = "lat"
        timestring = "time"
        self.head1.location = (50, 10)
        self.head1.load_recharge_ts_nc(
            fname_recharge,
            varstring,
            xstring,
            ystring,
            timestring,
            scaler=(0.001 / 86400),
        )
        self.head1.prepare_time_series()
        self.head1.calculate_head_spectrum()
        self.head1.calculate_recharge_spectrum()
        print("\nFitting power spectrum of head for MhmLatLon...")
        self.head1.fit()
        self.head1.plot_spectra(savefig=True)
        self.head1.export_series()
        self.assertAlmostEqual(self.head1.T, 0.001421901729515031, 5)
        self.assertAlmostEqual(self.head1.S, 0.026986233702609073, 5)


class TestHeadMhmLatLonDetrend(unittest.TestCase):
    def setUp(self):
        """Will be run before each test"""
        project_dir = "data/netcdf"
        self.head1 = Head(project_dir, id="TestHeadMhmLatLonDetrend")
        self.head1.aquifer_length = 3000
        self.head1.x = 2500

    def test_fit(self):
        """Test the calculation of the spectrum for real data and an mHM dataset
        for daily time step and Lat/Lon CRS."""
        time_step_size = 86400
        self.head1.load_head_ts("gw_heads.csv", "gw_head_A", time_step_size)
        fname_recharge = "recharge_GDM_DE1_1951-2019_box_10_10.016_50_50.016.nc"
        varstring = "recharge"
        xstring = "lon"
        ystring = "lat"
        timestring = "time"
        self.head1.location = (50, 10)
        self.head1.load_recharge_ts_nc(
            fname_recharge,
            varstring,
            xstring,
            ystring,
            timestring,
            scaler=(0.001 / 86400),
        )
        self.head1.prepare_time_series(detrend="both")
        self.head1.calculate_head_spectrum()
        self.head1.calculate_recharge_spectrum()
        print("\nFitting power spectrum of head for MhmLatLon detrended...")
        self.head1.fit()
        self.head1.plot_spectra(savefig=True)
        self.head1.export_series()
        self.assertAlmostEqual(self.head1.T, 0.004066965100198356, 5)
        self.assertAlmostEqual(self.head1.S, 0.009825296622481917, 5)


class TestBaseflow(unittest.TestCase):
    def setUp(self):
        """Will be run before each test"""
        time_series = np.loadtxt("data/discharge/dataseries.txt")
        recharge = np.loadtxt("data/discharge/recharge.txt")

        self.bf1 = BaseFlow(time_series, recharge=recharge, time_step_size=1)
        self.bf1.recharge = recharge

        self.filters = ["UKHI", "LyneHollick", "Chapman", "Eckhardt"]
        self.an_sol = ["LR", "Dupuit"]
        self.bf_filt = dict.fromkeys(self.filters)
        self.sqq = dict.fromkeys(self.filters)
        self.f_qq = dict.fromkeys(self.filters)

        for filt in self.filters:
            self.bf_filt[filt] = self.bf1.filter_baseflow(filt)


    def test_fit(self):
        """Test the calculation of the spectrum"""
        self.bf1.calculate_recharge_spectrum()
        for filt in self.filters:
            self.f_qq[filt], self.sqq[filt] = self.bf1.calculate_bf_spectrum(filt)

        print("\nFitting power spectrum of baseflow ...")
        tc_dict = {
            "UKHI": {"LR": 20.243792885871017, "Dupuit": 21.70773509386492},
            "LyneHollick": {"LR": 40.540509679618296, "Dupuit": 46.83198436875054},
            "Chapman": {"LR": 191.85630776531016, "Dupuit": 320.2459100816632},
            "Eckhardt": {"LR": 281.91250697473026, "Dupuit": 575.809026853248},
        }

        for filt in self.filters:
            for sol in self.an_sol:
                print(
                    str(self.bf1.t_c_fit(filt, sol))
                    + " should be almost equal to "
                    + str(tc_dict[filt][sol])
                )
                self.assertAlmostEqual(
                    float(self.bf1.t_c_fit(filt, sol)), float(tc_dict[filt][sol]), 4
                )


class TestFllSingleFaccProvided(unittest.TestCase):
    def setUp(self):
        """Will be run before each test"""
        project_dir = "data/spaital"
        self.head1 = Head(project_dir, id="TestFllSingleFaccProvided")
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
        """Will be run before each test"""
        project_dir = "data/spaital/is_boundary"
        self.head1 = Head(project_dir, id="TestFllSingleFaccCalculated100IsBoundary")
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


class TestFllSingleFaccCalculated100(unittest.TestCase):
    def setUp(self):
        """Will be run before each test"""
        project_dir = "data/spaital"
        self.head1 = Head(project_dir, id="TestFllSingleFaccCalculated100")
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
        """Will be run before each test"""
        project_dir = "data/spaital"
        self.head1 = Head(project_dir, id="TestFllSingleFaccCalculated500")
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
        """Will be run before each test"""
        project_dir = "data/spaital"
        self.head1 = Head(project_dir, id="TestFllSingleFaccCalculated")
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
