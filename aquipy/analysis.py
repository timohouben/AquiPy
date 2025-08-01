# -*- coding: utf-8 -*-
"""
Functions to analyse the spectral analysis results for a single run and across 
multiple runs.

.. currentmodule:: aquipy.analysis

Analysis Functions
^^^^^^^^^^^^^^^^^^

.. autosummary::
    calculate_statistics
"""
from unittest import result
import pandas as pd
import numpy as np
from scipy import stats as ss
import os


def calculate_statistics(
    path_to_results,
    output_dir,
    comment="",
    variables=["T", "S", "tc", "aquifer_length", "x", "r2"],
    subset=None,
):
    """Calculates the statistics for the provided variables at every observation point.

    Load a single or multiple spa results files and calculate the statistics of
    variables across spa runs for each observation point.

    Parameters
    ----------
    path_to_results : :class:`str` or :class:`lst`
        Path to a single spa results file (CSV) or a list with paths to multiple
        files. Files will be concatinated.
    output_dir : :class:`str`
        Path to the output directory.
    comment : :class:`str`
        Comment to be included in the filename.
    variables : :class:`lst` of :class:`str`, default: ["T", "S", "tc", "aquifer_length", "x", "r2"]
        Variables from the results file to calculate statistics from.
    subset : :class:`tuple`
        A (key, value) pair to subset the results. 'Key' should hold the column name
        and 'value' the respective value of that column.

    Returns
    -------
    stats_df : :class:`pd.Dataframe``
        Dataframe with statistics for every variable at each observation point.

    Yields
    ------
    A CSV file in the output_directory with the statistics.
    """
    # concatinate multiple results dataframe if provided
    try:
        results_df = pd.read_csv(path_to_results)
    except ValueError:
        results_df = pd.DataFrame()
        for path in path_to_results:
            temp_df = pd.read_csv(path)
            results_df = results_df.append(temp_df)
    # subset the dataframe
    if subset is not None:
        if subset[1] not in results_df[subset[0]].unique():
            raise ValueError(
                "Value {} of subset not in column {}.".format(subset[1], subset[0])
            )
        # subset the dataframe
        results_df = results_df[results_df[subset[0]] == subset[1]]
    # deleted_columns = ['project_dir', 'comment', 'time_step_size', 'cov1', 'cov2', 'cov3', 'cov4', 'facc_thresh', 'which_fll'] + variables
    deleted_columns = ["cov1", "cov2", "cov3", "cov4"]
    # make new dataframe and remove the variables
    results_red = results_df.copy()
    for delete_column in deleted_columns:
        try:
            del results_red[delete_column]
        except:
            pass
    # remove all columns which don't have unique entries to remove redundant information
    for column in results_red.columns:
        if len(results_red[column].unique()) == 1:
            del results_red[column]

    def std_norm(x):
        mean = np.mean(x)
        if mean != 0:
            return np.std(x) / mean
        else:
            return np.nan

    def interval_norm_max(x):
        max = np.max(x)
        if max != 0:
            return (np.max(x) - np.min(x)) / max
        else:
            return np.nan

    def interval_norm_min(x):
        min = np.min(x)
        if min != 0:
            return (np.max(x) - np.min(x)) / min
        else:
            return np.nan

    def interval_norm_mean(x):
        mean = np.mean(x)
        if mean != 0:
            return (np.max(x) - np.min(x)) / mean
        else:
            return np.nan

    # which stats to calculate, ensure that results is float, otherwise shapefile
    # creation will fail
    stats = {
        "std": np.std,
        "var": np.var,
        "mean": np.mean,
        "max": np.max,
        "min": np.min,
        "median": np.median,
        #        "mode" : ss.mode,
        "std_norm": std_norm,
        "int_norm_min": interval_norm_min,
        "int_norm_max": interval_norm_max,
        "int_norm_mean": interval_norm_mean,
    }

    ids = sorted(results_df["id"].unique())

    # dict for a single row of new dataframe with stats for a single obs
    new_stats_id = {}
    # new data frame collecting all rows
    new_stats_df = pd.DataFrame()

    for id in ids:
        results_id = results_df[results_df["id"] == id]
        # make new row in dataframe with id
        new_stats_id.update({"id": id})

        for parameter in variables:
            if not parameter in results_df.columns:
                continue
            for key in stats:
                new_key = parameter + "_" + key
                new_value = stats[key](results_id[parameter])
                new_stats_id.update({new_key: [new_value]})
        # make dataframe from dict for single row
        new_stats_id_df = pd.DataFrame.from_dict(new_stats_id, orient="columns")
        # append single row to new_stats_df
        new_stats_df = new_stats_df.append(new_stats_id_df)

    # remove all columns which have different entries for a certain id
    # since the final row remains with averaged values
    for id in ids:
        for column in results_red.columns:
            if len(results_red[results_red["id"] == id][column].unique()) != 1:
                del results_red[column]
    # merge new_stats_df with reduced dataframe from results: results_red
    # reduce dataframe based on id and remove duplicates
    results_red = results_red.drop_duplicates(subset="id")
    stats_df = pd.merge(results_red, new_stats_df, on="id")

    # save statistics data frame
    stats_df.to_csv(os.path.join(output_dir, "spa_statistics" + str(comment) + ".csv"))

    return stats_df


def interpolate_parameter():
    """
    Interpolates from point information to obtain a map.

    Option: use geological boarders to stop interpolation
    """
    pass


def correlate_results():
    """
    Correlate the results of the spectral analysis with certain features.
    E.g. terrain, soil, geomorphology, geology, catchment size, etc."""
    pass
