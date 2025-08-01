# -*- coding: utf-8 -*-
"""
Functions to fit a certain function.

.. currentmodule:: aquipy.fit

Functions
^^^^^^^^^

.. autosummary::
   shh_analytical_fit
"""

import scipy.optimize as optimization
from functools import partial as prt
from aquipy.anasol import shh_analytical
import numpy as np
from scipy.interpolate import interp1d


def shh_analytical_fit(Sww, Shh, f, x, L, convergence):
    """
    Function to fit a power spectrum.

    Function which should be used to fit the power spectrum to a given
    experimental data set (Shh). Since the shh_anlytical takes additional parameters
    (location, m, n, norm) beside the ones to optimize (Sy, T) the optimization
    needs to use "partial" from functools.

    Parameters
    ----------
    Sww : 1D array
        power spectrum of recharge as function of frequency omega.
    Shh : 1D array
        power spectrum of head as function of frequency omega.
    f : 1D array
        frequencies [1/T], will be internally converted to angular
        frequency omega
    S = Sy + Ss * b
        with b = saturated thickness?
    x : float
        Location of observed head time series [L]
        x = 0 : dh/dx = 0, x = L : h = h0 (h0 = constant head)
    L : float
        aquifer length [L] from water divide to point of discharge (i.e. stream)
    convergence : float
        Convergence criterion. If new iteration of series adds less than this
        value the series is truncated.


    Yields
    ------
    popt[0] : float
        specific yield [-]
        The specific storage (Ss) in an unconfined aquifer is usually much
        smaller than the specific yield (Sy). Therefore, storativity (S[-]) can
        be approximated with Sy. For an unconfined aquifer:
        S = Sy + Ss * b
        with b = saturated thickness?
    popt[1] : float
        transmissivity [L^2/T]
        T = k * b
        with b = saturated thickness [L] and k = hydr. conductivity [L/T]
        Is used to calculate the discharge parameter a.
    pcov : array
        covariance matrix
    """

    partial = prt(shh_analytical, x=x, L=L, convergence=convergence)
    initial_guess = [1e-3, 1e-3]
    bounds = (1e-8, 1)
    try:
        popt, pcov = optimization.curve_fit(
            partial, (f, Sww), Shh, p0=initial_guess, method="lm"
        )  # , bounds=bounds)
    except RuntimeError:
        print("* - Optimal parameters could not be estimated. Returning np.nan")
        popt = np.array([np.nan, np.nan])
        pcov = np.array([[np.nan, np.nan], [np.nan, np.nan]])

    # TO DO
    # ------
    # - catch optimization error and mark it in the results file

    return popt, pcov


def sqq_analytical_fit(tf, f, an_sol):
    """
    Function which should be used to fit the power spectrum to a given
    experimental data set (Sqq).
    Parameters
    ----------
    tf : 1D array
        tranfer function
    f : 1D array
        frequencies [1/T], will be internally converted to angular
        frequency omega
    an_sol : string
        Analytical solution used 'LR' for linear reservoir 'Dupuit' for Dupuit
    an_sol


    Yields
    ------
    popt[0] : t_c - characteristic time
    pcov : array
        covariance matrix
    """

    w = f * 2 * np.pi
    (w_log, tf_log) = log_scale_spectrum(w, tf)
    index_min = list(np.where(w_log < -1)[0])
    w_log = w_log[index_min]
    tf_log = tf_log[index_min]

    def func(x, t_c):
        return func_log(x, t_c, an_sol)

    popt, pcov = optimization.curve_fit(
        func, w_log, tf_log, bounds=(0, np.inf), maxfev=1000
    )

    return popt[0]


# function with the analytical solution for LR and Dupuit model
def func_spectrum(w, t_c, an_sol):
    """
    Funtion that returns the analytical spectrum for the transfer function
    Input:
    - w             angular frequency
    - t_c           characteristic time
    - an_sol      analytical function of the spectum ('LR', 'Dupuit')
    Output
    - Spectrum value
    """
    if an_sol == "LR":
        return 1.0 / (1 + (t_c) ** 2 * w ** 2)
    if an_sol == "Dupuit":
        w_tr = w
        w_tr[0] = 1e-7
        p = np.sqrt(np.pi ** 2 / 4 * 1j * abs(w_tr) * (t_c))
        return 1.0 / (np.pi ** 2 / 4 * w_tr * (t_c)) * (abs(np.tanh(p)) ** 2)


def log_scale_spectrum(w, Sqq):
    """
    Function to obtain a regular array for the spectrum in the log-scale
    Input:
    - w             angular frequency
    - sqq           power spectrum of bf as function of frequency omega.
    Output
    - w and sqq in a regular array
    """
    Sqq_func = interp1d(np.log10(w[1:]), np.log10(Sqq[1:]))
    w_int = np.linspace(
        min(np.log10(w[1:])), max(np.log10(w[1:])), num=len(Sqq), endpoint=True
    )
    Sqq_int = Sqq_func(w_int)
    return (w_int, Sqq_int)


# function to transform the analytical function in log-log scale
def func_log(w, t_c, an_sol):
    """
    Funtion that returns the fit for the analytical spectrum
    Input:
    - w             angular frequency
    - t_c           characteristic time
    - an_sol      analytical function of the spectum ('LR', 'Dupuit D', 'Dupuit C')
    Output
    - Spectrum value
    """
    return np.log10(func_spectrum(10 ** w, t_c, an_sol))
