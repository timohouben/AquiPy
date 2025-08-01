# -*- coding: utf-8 -*-
"""
Main class for baseflow time series and it's analysis.

.. currentmodule:: aquipy.baseflow

.. autosummary::
   BaseFlow
"""

# import aquipy.filters as filters
import aquipy.filters as filters
from aquipy.process import power_spectrum

# from aquipy.fit import sqq_analytical_fit
from aquipy.fit import sqq_analytical_fit, func_spectrum

import numpy as np
import matplotlib.pyplot as plt


class BaseFlow(object):
    "blabla"

    def __init__(self, time_series, recharge=None, time_step_size=None):

        filter_list = ["UKHI", "LyneHollick", "Chapman", "Eckhardt"]
        an_sol_list = ["LR", "Dupuit"]

        self.time_series = time_series
        self.recharge = recharge
        self.time_step_size = time_step_size
        self.bf = dict.fromkeys(filter_list)
        self.sqq = dict.fromkeys(
            filter_list
        )  # the power spectrum of the bf time series
        self.f_qq = dict.fromkeys(
            filter_list
        )  # the frequency of the power spectrum of the bf time series
        self.srr = None  # the power spectrum of the recharge time series
        self.f_rr = (
            None  # the frequency of the power spectrum of the recharge time series
        )
        self.t_c = dict.fromkeys(filter_list)  # the characteristic time
        for bf_filter in filter_list:
            self.t_c[bf_filter] = dict.fromkeys(an_sol_list)

    def alpha(self):
        """Method to calculate the recession index."""
        return filters.alpha_regr(self.time_series)

    def filter_baseflow(self, bf_filter):
        """Method to filter the dicharge and get the baseflow.

        Parameters
        ----------
        filter : string
            Either 'UKHI','LyneHollick', 'Chapman', 'Eckhardt' or 'all'.


        Returns
        -------
        Filteredbaseflow as attribute to the instance.

        """
        if bf_filter == "UKHI":
            self.bf[bf_filter] = filters.bf_ukhi(self.time_series)
        if bf_filter == "LyneHollick":
            self.bf[bf_filter] = filters.bf_lynehollick(self.time_series)
        if bf_filter == "Chapman":
            self.bf[bf_filter] = filters.bf_chapman(self.time_series)
        if bf_filter == "Eckhardt":
            self.bf[bf_filter] = filters.bf_eck(self.time_series)
        return self.bf[bf_filter]

    def bfi(self, bf_filter):
        time = np.arange(len(self.time_series))
        return filters.bfi(time, self.time_series, self.bf[bf_filter])

    def calculate_bf_spectrum(self, bf_filter):
        if self.time_step_size != None and self.recharge.any() != None:
            """Calculate the power spectrum for the bf time series."""
            self.f_qq[bf_filter], self.sqq[bf_filter] = power_spectrum(
                self.bf[bf_filter], self.time_step_size, method="scipywelch"
            )
        else:
            print("ERROR: You need to assign the time step before.")
        return self.f_qq[bf_filter], self.sqq[bf_filter]

    def calculate_recharge_spectrum(self):
        """Calculate the power spectrum for the recharge time series."""
        if self.recharge.any() != None:
            self.f_rr, self.srr = power_spectrum(
                self.recharge, self.time_step_size, method="scipywelch"
            )
        else:
            print("ERROR: You need to assign a recharge time series first.")
        return self.f_rr, self.srr

    def t_c_fit(self, bf_filter, an_sol):
        if self.sqq[bf_filter].any() != None and self.srr.any() != None:
            self.t_c[bf_filter][an_sol] = sqq_analytical_fit(
                self.sqq[bf_filter] / self.srr, self.f_qq[bf_filter], an_sol
            )
        else:
            print(
                "Calculate the power spectrum of the head and recharge time series first."
            )
        return self.t_c[bf_filter][an_sol]

    def fit_plot(self, bf_filter):
        an_sol_list = ["LR", "Dupuit"]
        tf = self.sqq[bf_filter] / self.srr
        plt.figure()
        plt.loglog(self.f_qq[bf_filter] * (2 * np.pi), tf, label="Measured")
        for an_sol in an_sol_list:
            an_func = func_spectrum(
                self.f_qq[bf_filter] * (2 * np.pi), self.t_c[bf_filter][an_sol], an_sol
            )
            plt.loglog(
                self.f_qq[bf_filter] * (2 * np.pi),
                an_func,
                label="{} an. sol. \n $t_c =$ {:.1f} d".format(
                    an_sol, self.t_c[bf_filter][an_sol]
                ),
            )
        plt.title("Fitting for {} filter".format(bf_filter))
        plt.xlabel("$\omega$ [1/d]")
        plt.ylabel("TF")
        plt.legend()
