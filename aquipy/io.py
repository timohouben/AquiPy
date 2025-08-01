# -*- coding: utf-8 -*-
"""
Functions to import and export data.

.. currentmodule:: aquipy.io

i/o Functions
^^^^^^^^^^^^^

.. autosummary::
   load_timeseries
"""
import pandas as pd
import numpy as np
import os


def load_timeseries(
    path, fname, cname, cname_time="time", timeformat="%Y-%m-%d", scaler=1
):
    """
    Load a time series from a CSV file and return a dataframe.

    Returned dataframe contains an index column, a column for the time
    with the name provided in 'cname_time' as datetime objects and a third
    column with the data and the name provided in 'cname'.

    Parameters
    ----------
    path : :class:`str`
        Path to the CSV file
    fname : :class:`str`
        Name of the CSV file
    cmame : :class:`str`
        Name of the column to be loaded.
    cname_time : :class:`str`, Default: 'time'
        Name of the column header containing the time.
    timeformat : :class:`str`, Default: '%Y-%m-%d'
        Format of the time in the CSV file.
    scaler : :class:`float`, default: 1
        Values to scale the values of the CSV file appropriately.
    """

    timeseries_df = pd.read_csv(os.path.join(path, fname), usecols=[cname_time, cname], encoding="utf-8")
    timeseries_df[cname_time] = pd.to_datetime(
        timeseries_df[cname_time], format=timeformat
    )

    timeseries_df[cname] = timeseries_df[cname] * scaler

    return timeseries_df


def save_1d_series(path, series):
    """
    Save the 1D series to a file.

    Parameters
    ----------

    path : :class:`str`
        Path including filename.
    series : 1D array
        1D series as arra
    """
    np.savetxt(path, series)


def save_csv_from_dict(path, results):
    """Creates a CSV file from a dictionary.

    Creates a new file if it does not exist already.
    Appends to existing file.

    Parameters
    ----------
    path : :class:`str`
        Path to the CSV file including filename
    dict : :class:`dict`
        Dictionary which should be written to the file.
    """

    def writevalue(value):
        f.write("{}".format(value))

    if os.path.exists(path):
        with open(path, "a") as f:
            for i, value in enumerate(results.values()):
                writevalue(value)
                if i == len(results.values()) - 1:
                    f.write("\n")
                else:
                    f.write(",")
    else:
        with open(path, "w") as f:
            for i, key in enumerate(results.keys()):
                f.write("{}".format(key))
                if i == len(results.keys()) - 1:
                    f.write("\n")
                else:
                    f.write(",")
            for i, value in enumerate(results.values()):
                writevalue(value)
                if i == len(results.values()) - 1:
                    f.write("\n")
                else:
                    f.write(",")


if __name__ == "__main__":
    pass
