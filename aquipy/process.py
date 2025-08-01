# -*- coding: utf-8 -*-
"""
Functions to pre-and postprocess.

.. currentmodule:: aquipy.process

Processing Functions
^^^^^^^^^^^^^^^^^^^^

.. autosummary::
   power_spectrum
   interpolate_timeseries
"""
import os
import numpy as np
import scipy.fftpack as fftpack
from scipy import signal
import pandas as pd
from datetime import datetime, time, timedelta


def identify_numbers_from_string(string, index=None):
    """
    Pass a string or a list of strings and return a list of numbers in this string.

    Parameters
    ----------
    string : string or list
        Give the string which should be searched for numbers of any kind.
        Lists will be concatinated.
    index : integer
        Return only one value with index.
    """
    import re

    if not isinstance(string, str):
        string = np.ravel(string)
        string = ",".join([str(i) for i in string])

    if index is None:
        found = re.findall(
            "[-+]?[.]?[\d]+(?:,\d\d\d)*[\.]?\d*(?:[eE][-+]?\d+)?", string
        )
        if found == None:
            return np.nan
        else:
            return found
    elif index is not None:
        found = re.findall(
            "[-+]?[.]?[\d]+(?:,\d\d\d)*[\.]?\d*(?:[eE][-+]?\d+)?", string
        )[index]
        if found == None:
            return np.nan
        else:
            return found


def power_spectrum(time_series, time_step_size, method="scipyffthalf"):
    """This script computes the power spectral density estimate of a time series.

    You can choose between three methods. 'scipyffthalf' and 'scipyperio'
    reveals almost exactly the same results. 'scipywelch' computes a smoothed
    periodogram.


    Parameters
    ----------
    time_series : :class:`list` or 1D :class:`numpy.ndarray`
        List of time series values to be transformed into the spectral domain.
    time_step_size : :class:`int`
        The size of the time step between every data point in seconds.
    method : :class:`str`
        Method which will be used to derive the spectrum.

        'scipyffthalf'
        # ------------
        # method 1: Periodogram: Power Spectral Density: abs(X(w))^2
        #           http://staff.utia.cas.cz/barunik/files/QFII/04%20-%20Seminar/04-qf.html

        'scipywelch'
        # ------------
        # method 2: scipy.signal.welch
        #           https://docs.scipy.org/doc/scipy-0.14.0/reference/generated/scipy.signal.welch.html#r145
        # From scipy docs:
        # Estimate power spectral density using Welch’s method.
        # Welch’s method [1] computes an estimate of the power spectral density
        # by dividing the data into overlapping segments, computing a modified
        # periodogram for each segment and averaging the periodograms.

        # CAUTION: You are loosing information! This procedure is much faster
        # than the standard 'scipyffthalf' but leads to little deviations when
        # performed with synthetic datasets from numerical models and analysed
        # with analytical solutions. For real datasets this deviation might be
        # neglectable.

        'scipyperio'
        # ------------
        # method 3: Scipy.signal.periodogram
        #           https://docs.scipy.org/doc/scipy-0.18.1/reference/generated/scipy.signal.periodogram.html

        Default: 'scipyffthalf'

    Yields
    ------
    frequency_xx : 1D :class:`numpy.ndarray`
        Corresponding frequencies of the Fourier Transform.

    power_spectrum_xx : 1D :class:`numpy.ndarray`
        Power spectrum of time series.

    """
    len_input = len(time_series)
    # define the sampling frequency/time step
    # -------------------------------------------------------------------------
    sampling_frequency = 1.0 / time_step_size  # [Hz] second: 1, day: 1.1574074074074E-5
    # methodologies for power spectral density
    # -------------------------------------------------------------------------
    if method == "scipyffthalf":
        spectrum = fftpack.fft(time_series)
        spectrum = abs(spectrum[: int(round(len(spectrum) / 2))]) ** 2
        power_spectrum = spectrum[1:]
        frequency = (
            abs(fftpack.fftfreq(len_input, time_step_size))[: int(round(len_input / 2))]
        )[1:]

    elif method == "scipywelch":
        nperseg = int(round(len(time_series) / 10))
        frequency, power_spectrum = signal.welch(
            time_series, sampling_frequency, nperseg=nperseg, window="hamming"
        )

    elif method == "scipyperio":
        frequency, power_spectrum = signal.periodogram(
            time_series, fs=sampling_frequency
        )
        frequency = frequency[1:]
        power_spectrum = power_spectrum[1:]
    else:
        raise ValueError("'method' must be 'scipyffthalf'', 'scipywelch' or 'scipyperio'.")

    return np.asarray(frequency), np.asarray(power_spectrum)


def equalize_ts():
    """
    Select overlapping range of values from two time series.
    """


def interpolate_timeseries(
    timeseries_df,
    cname,
    cname_time="time",
    interval=86400,
    timeformat="%Y-%m-%d",
    start=None,
    end=None,
    method="quadratic",
):
    """
    Interpolate a time series.

    Interpolation of a time series with pandas dataframes.

    Parameters
    ----------
    timeseries_df : :class:`pandas.core.frame.DataFrame`
        A pandas dataframe containing two columns, one for the time and one for
        the data values.
    cname : :class:`str`
        Column name of the data values.
    cname_time : :class:`str`, default: 'time'
        Column name of the time column.
    interval : :class:`int`, default: 86400
        Sampling intervall of the time series in seconds.
    timeformat : :class:`str`, default: "%Y-%m-%d"
        Time format of the time columns.
    start : :class:`str`, default: None
    end : sting, default: None
    method : :class:`str`, default: 'quadratic'
        Method of interpolation. See pandas docs for further infos:
        https://pandas.pydata.org/pandas-docs/stable/reference/api/pandas.DataFrame.interpolate.html

    Returns
    -------
    timeseries_interp : :class:`pandas.core.frame.DataFrame`
        Pandas dataframe with two columns. One for the time and one for the
        values of the interpolated time series.
    """
    if isinstance(cname, str):
        cname = [cname]
    elif isinstance(cname, int):
        pass
    elif isinstance(cname, list):
        pass
    else:
        print(
            "Please provide a list of strings/ints as columns names or a single string/int."
        )

    print("! - Interpolating time series with column name {}".format(cname))
    # convert provided time steps from seconds to timedelta
    interval = timedelta(seconds=interval)
    # get array of dates with nans
    nans = timeseries_df[cname_time][
        np.ravel(timeseries_df[cname].isnull().values)
    ].values
    print("! - Timeseries has {} nans.".format(len(nans)))

    # set start and end of time series
    if start is None:
        start = timeseries_df[cname_time].min()
    else:
        start = pd.to_datetime(start, format=timeformat)
    if end is None:
        end = timeseries_df[cname_time].max()
    else:
        end = pd.to_datetime(end, format=timeformat)
    delta = end - start

    # timesteps is the number of values in the time series, not the number of steps in between
    timesteps = int(delta / interval) + 1

    missingdates = []

    for i in range(timesteps):
        missing = start + interval * i
        if missing in timeseries_df[cname_time].values:
            pass
        else:
            #        print(missing)
            missingdates.append(missing)
    print("! - Number of missing entries in time series: {}".format(len(missingdates)))
    print(
        "! - Total number of gaps to interpolate: {}".format(
            np.sum(len(missingdates) + len(nans))
        )
    )
    print("! - Interpolating time series with method '{}'.".format(method))
    print(
        "! - Missing values at the beginning or end of the time series won't be interpolated."
    )

    # defining time series from min and max wihtout gaps
    date_range = pd.date_range(start=start, end=end, periods=timesteps)

    # adding missing entries to time series
    timeseries_df_new = (
        timeseries_df.set_index(cname_time)
        .reindex(date_range)
        .fillna(np.nan)
        .rename_axis(cname_time)
        .reset_index()
    )

    # print data types of timeseries_df_new
    timeseries_df_new.set_index(cname_time, inplace=True)

    timeseries_interp = timeseries_df_new.interpolate(method=method, inplace=False)
    timeseries_interp.reset_index(inplace=True)

    return timeseries_interp


if __name__ == "__main__":
    pass
