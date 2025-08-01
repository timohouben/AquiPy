# -*- coding: utf-8 -*-
import unittest
from aquipy.head import Head
from aquipy.baseflow import BaseFlow
import numpy as np


class TestHeadSynthWelchManual(unittest.TestCase):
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