# -*- coding: utf-8 -*-
"""
Miscellaneous functions.

.. currentmodule:: aquipy.misc

.. autosummary::
   calc_tc
   analyze_ts
"""
import numpy as np
import pandas as pd
import os
import matplotlib.pyplot as plt
from pygam import LinearGAM, s
import numpy as np

# bins for residuals based on visual inspection in Hz
BINS = [1e-9, 1e-8, 4e-8, 2e-7, 1e-6, 2.3e-6, 6e-6]
# bins for residuals based on decades, years, seasons, months, weeks
# BINS_days = [365*30, 365 * 10, 365 * 1.4, 365 * 0.8, 90, 30, 7, 2]
# BINS_2 = [1/(i*86400) for i in BINS_days]


def calc_tc(L, S, T, which="liang2013"):
    """
    Calculates tc characteristic time scale (Gelhar 1974) in days!

    Parameters
    ----------

    L : :class:`float`
        Aquifer length [m]
    S : :class:`float`
        Storativity [-]
    T : :class:`float`
        Transmissivity [m^2/s]
    which : :class:`str`
        "linear" : for linear aquifer (default)
        "dupuit" : for dupuit aquifer based on Liang and Zhang 2013
        "lian2015" : for dupuit aquifer based on Liang and Zhang 2015
        "gelhar" : fir linear aquifer based on Gelhar 1993 (TBC)
        "liang2013" : for dupuit aquifer based on Liang and Zhang 2013

    Returns
    -------

    tc : :class:`float`
        characteristic time scale [day]
    """
    if which == "linear_alt":
        return L ** 2 * S / T / 86400
    if which == "linear" or which == "gelhar":
        return L ** 2 * S / 3 / T / 86400
    if which == "liang2015":
        return L ** 2 * S / T / 86400
    if which == "dupuit" or which == "liang2013":
        from numpy import pi

        return 4 * L ** 2 * S / pi ** 2 / T / 86400
    else:
        print(
            "ERROR: Parameter 'which' can only be 'linear', 'gelhar', 'liang2013', 'dupuit' or 'liang2015'."
        )


def r2_score(obs, model):
    """
    Calculate R2 score.

    Parameters
    ----------
    osb : 1D array
        Array of observations
    model : 1D array
        Array of model

    Returns
    -------
    R2 score

    """
    obs_mean = np.mean(obs)

    obs = np.array(obs)
    model = np.array(model)
    ssres = np.sum((obs - model) ** 2)
    sstot = np.sum((obs - obs_mean) ** 2)
    r2 = 1 - (ssres / sstot)
    return r2


def clean_spa_results(df):
    """
    Clean the spa results file from rows with failed fitting optimization.

    Parameters
    ----------

    df : :class:`pd.Dataframe` or :class:`str`
        Dataframe containing the results or string to results file. If string
        is provided, a new files will be saved.

    Returns/Yields
    --------------

    returns a new cleaned dataframe and saves a new CSV from the dataframe if
    a path is given for df.
    """
    path = False

    if isinstance(df, str):
        path = df
        df = pd.read_csv(df)

    df = df[df["cov1"] != "None"]
    df.drop_duplicates(inplace=True)

    if path != False:
        savepath = os.path.join(
            os.path.dirname(path), os.path.basename(path)[:-4] + "_clean.csv"
        )
        df.to_csv(savepath, index=False)

    return df


def seperate_spa_results(df):
    """
    Function to seperate the spectral analysis results and save them in
    seperate csv files for each parameterization (facc_threshold, which_fll).

    Parameters
    ----------

    df : :class:`pd.Dataframe` or :class:`str`
        Dataframe containing the results or string to results file. If string
        is provided, a new files will be saved.

    Returns/Yields
    --------------

    returns new dafraframes for each combination of facc_threshold and which_fll
    Saves the dataframes in the folder if a path is provided.
    """

    path = False

    if isinstance(df, str):
        path = df
        df = pd.read_csv(df)

    faccs = df["facc_thresh"].unique()
    which_fll = df["which_fll"].unique()
    new_dfs = []

    for f in faccs:
        for wf in which_fll:
            temp_df = df[(df["facc_thresh"] == f) & (df["which_fll"] == wf)]
            new_dfs.append(temp_df)
            if path != False:
                savepath = os.path.join(
                    os.path.dirname(path),
                    os.path.basename(path)[:-4] + "_" + str(f) + "_" + str(wf) + ".csv",
                )
                temp_df.to_csv(savepath)

    return new_dfs


def gof_binned_res_gam(id, shh, shh_fit, freq, output_dir, bins=BINS):
    """
    Fit the raw and the fittet log10(spectrum) with a GAM implemented in pyGAM
    https://github.com/dswah/pyGAM

    The residuals will be computed by substracting both spectra from each other.
    In a next step, the residuals are grouped for 6 different bins (= for 6
    different frequency bands) and the mean is calculated.

    Parameters
    ----------
    id : string or int
        Unique identifier
    shh : 1D array like of floats
        Spectrum of gw heads
    shh_fit : 1D array like of floats
        Fitted spectrum with analytical solution
    freq : 1D array like of floats
        Frequencies

    Returns
    -------
    mean_res : list
        List with mean residual values for each bin.
    gam_raw : PyGAM object
        Fitted pygam object for the raw spectrum.
        Can be used on x-data to predict series:
            `pred_raw = gam_raw.predict(XX)`
            XX should be generated with:
            `XX = gam_raw.generate_X_grid(term=0)`
            for 1D series (single feature) fitting
    gam_fit : PyGAM object
        Fitted pygam object for the fitted spectrum.
    gam_res : PyGAM object
        Fitted pygam object for the residuals of the predictions of gam_raw and
        gam_fit.

    """
    if bins == None:
        bins = BINS

    # get log data
    y_raw = np.log10(shh)
    X = np.log10(freq)
    y_fit = np.log10(shh_fit)
    bins_log = np.log10(bins)

    if bins_log[-1] < np.max(X):
        raise ValueError(
            "Please set last bin larger than highest frequency. Max(freq_log10) =",
            np.max(X),
        )

    # fitting gam for raw head spectrum
    gam_raw = LinearGAM(
        s(
            0,
            n_splines=10,
            spline_order=3,
            # lam=,
            # penalties=,
            # constraints=,
            # basis=,
            # edge_knots=,
            verbose=True,
        )
    ).fit(X, y_raw)

    gam_fit = LinearGAM(
        s(
            0,
            n_splines=10,
            spline_order=3,
            # lam=,
            # penalties=,
            # constraints=,
            # basis=,
            # edge_knots=,
            verbose=True,
        )
    ).fit(X, y_fit)

    # grid is same for gam_raw and gam_fit
    XX = gam_raw.generate_X_grid(term=0)

    # predict
    pred_raw = gam_raw.predict(XX)
    pred_fit = gam_fit.predict(XX)

    # get residual
    y_res = pred_raw - pred_fit

    # fit a new gam for the residuals
    gam_res = LinearGAM(
        s(
            0,
            n_splines=9,
            spline_order=2,
            # lam=,
            # penalties=,
            # constraints=,
            # basis=,
            # edge_knots=,
            verbose=True,
        )
    ).fit(XX, y_res)

    # predict the res gam
    pred_res = gam_res.predict(XX)

    # make grid search for the gam with the residuals
    # lam = np.logspace(-3, 5, 15)
    # lams = [lam] * 3
    # gam_res.gridsearch(XX, y_res, lam=lam)
    # gam_res.summary()
    # gam_res.accuracy()

    # save spectra gam
    plt.figure()
    fig, ax = plt.subplots(1, 1)

    # plot the data to be fitted
    ax.plot(X, y_raw, marker=".", linestyle="", label="raw")
    ax.plot(X, y_fit, marker=".", linestyle="", label="fit")

    # plot the fitted models
    ax.plot(XX, pred_raw, "b--", label="GAM raw")
    ax.plot(XX, pred_fit, "r--", label="GAM fit")

    # plot the confidence interval models
    plt.plot(
        XX, gam_raw.prediction_intervals(XX, width=0.95), color="b", ls="--", alpha=0.3
    )
    plt.plot(
        XX, gam_fit.prediction_intervals(XX, width=0.95), color="r", ls="--", alpha=0.3
    )

    ylims = ax.set_ylim((np.log10(1e-3), np.log10(1e9)))
    xlims = ax.set_xlim((np.log10(3e-10), np.log10(9e-6)))

    # plot vertical lines for bins
    ax.vlines(
        [np.log10(i) for i in bins],
        ylims[0],
        ylims[1],
        linestyles="--",
        color="grey",
        alpha=0.7,
    )

    plt.legend()

    plt.savefig(os.path.join(output_dir, str(id) + "_gam.png"), dpi=200)

    # save residuals gam
    # --------------------
    plt.figure()
    fig, ax = plt.subplots(1, 1)

    # grid is same for gam_raw and gam_fit
    XX_res = gam_res.generate_X_grid(term=0)

    # plot vertical lines for bins
    ax.vlines(
        [np.log10(i) for i in bins],
        ylims[0],
        ylims[1],
        linestyles="--",
        color="grey",
        alpha=0.7,
    )
    # plot horizontal line for 0
    ax.hlines(0, xlims[0], xlims[1], linestyles="--", color="grey", alpha=0.7)

    # plot the data to be fitted
    ax.plot(XX_res, y_res, marker=".", linestyle="", label="residuals")

    # plot the fitted models
    ax.plot(XX_res, pred_res, "r--", label="GAM")

    # set same scale as other plots
    ax.set_ylim(ylims)
    ax.set_xlim(xlims)

    # calculate the mean values for bins from raw residuals
    # WITH A FUNCTION NOT WORKING!!!!!
    # def get_mean_of_bins(bins, x, y):

    #     collection = []
    #     temp = []
    #     bin = 1
    #     for j, (x, y) in enumerate(zip(x, y)):
    #         if x < bins[bin]:
    #             temp.append(y)
    #         else:
    #             bin += 1
    #             collection.append(temp)
    #             temp = []
    #             temp.append(y)
    #         if j == len(x)-1:
    #             collection.append(temp)

    #     # calculate the means for each bin
    #     means = [np.mean(i) for i in collection]

    #     return means
    # means = get_mean_of_bins(bins_log, XX_res, y_res)

    # calculate the mean values for bins from raw residuals
    # WITHOUT A FUNCTION
    collection = []
    temp = []
    bin = 1
    for j, (x, y) in enumerate(zip(XX_res, y_res)):
        if x < bins_log[bin]:
            temp.append(y)
        else:
            bin += 1
            collection.append(temp)
            temp = []
            temp.append(y)
        if j == len(XX_res) - 1:
            collection.append(temp)

    # calculate the means for each bin
    means = [np.mean(i) for i in collection]

    bins_log_center = [
        (bins_log[i + 1] - bins_log[i]) / 2 + bins_log[i]
        for i in range(len(bins_log) - 1)
    ]
    print(bins_log_center)
    # cut if the spectrum is shorter and bins are without values
    bins_log_center = bins_log_center[: len(means)]
    # plot the mean values for each bin
    plt.plot(
        bins_log_center,
        means,
        linestyle=" ",
        marker="^",
        markersize="10",
        label="mean of bin",
    )
    plt.legend()
    plt.savefig(os.path.join(output_dir, str(id) + "_gam_res.png"), dpi=200)
    plt.close("all")

    return means, gam_raw, gam_fit, gam_res


def gof_binned_res(id, shh, shh_fit, freq, output_dir, bins=BINS):
    """
    Residuals from the raw and the fitted spectra will be calculated and
    averaged for different frequency ranges (bins).


    Parameters
    ----------

    id : string or int
        Unique identifier
    shh : 1D array like of floats
        Spectrum of gw heads
    shh_fit : 1D array like of floats
        Fitted spectrum with analytical solution
    freq : 1D array like of floats
        Frequencies

    Returns
    -------
    mean_res : list
        List with mean residual values for each bin.

    """
    if bins == None:
        bins = BINS
        

    ylims = (np.log10(1e-3), np.log10(1e9))
    xlims = (np.log10(3e-10), np.log10(9e-6))

    # get log data
    freq_log = np.log10(freq)
    y_raw = np.log10(shh)
    X = np.log10(freq)
    y_fit = np.log10(shh_fit)
    bins_log = sorted(np.log10(bins))
    

    if bins_log[-1] < np.max(X):
        raise ValueError(
            "Please set last bin larger than highest frequency. Max(freq_log10) =",
            np.max(X),
        )

    res = y_raw - y_fit

    # save residuals
    # --------------
    plt.figure(figsize=(10, 5))
    fig, ax = plt.subplots(1, 1)

    # plot vertical lines for bins
    ax.vlines(
        [np.log10(i) for i in bins],
        ylims[0],
        ylims[1],
        linestyles="--",
        color="grey",
        alpha=0.7,
    )
    # plot horizontal line for 0
    ax.hlines(0, xlims[0], xlims[1], linestyles="--", color="grey", alpha=0.7)

    # plot the data to be fitted
    ax.plot(freq_log, res, marker=".", linestyle="", label="residuals")

    ax.set_ylim(ylims)
    ax.set_xlim(xlims)
    ax.set_xlabel("log(Frequency [Hz])")
    ax.set_ylabel("log(Shh - Shh_fit)")

    ax.set_xlabel("log10(Frequency [Hz])")
    ax.set_ylabel("log10(Shh - Shh_fit)")


    # 1) calculate the mean values for bins from raw residuals
    ############################################################################
    x = freq_log
    y = res
    means = []
    for i in range(len(bins_log)+1):
        if i == 0:
            a = np.where(x < bins_log[0], y, np.nan)
            means.append(np.nanmean(a))
        elif i == len(bins_log):
            a = np.where((x >= bins_log[i-1]), y, np.nan)
            means.append(np.nanmean(a))
        elif i > 0:
            a = np.where((x >= bins_log[i-1]) & (x < bins_log[i]), y, np.nan)
            means.append(np.nanmean(a))
    

    # remove everthing which is before first and after last bin    
    means = means[1:-1]
    # calculate the center of the bins to use it for the plot
    bins_log_center = [
        (bins_log[i + 1] - bins_log[i]) / 2 + bins_log[i]
        for i in range(len(bins_log) - 1)
    ]

    try:
        # plot the mean values for each bin
        plt.plot(
            bins_log_center,
            means,
            linestyle=" ",
            marker="^",
            markersize="10",
            label="mean of bin",
        )
    except ValueError:
        print("Well id is", id)
        print("Center of bins: ")
        print(bins_log_center)
        print("Means: ")
        print(means)
        raise ValueError(r"* - Length of mean values of residuals and length"
                         r"    of bins does not fit. Aborting.")

    plt.legend()
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, str(id) + "_res.png"), dpi=100)
    plt.close("all")

    return means


def progress(percent=0, width=30):
    """Display progress bar depending on value between 0 and 100

    Parameters
    ----------
    percent : :class:`integer`
        Value of progressbar as integer from 0 to 100.
    width : :class:`integer`
        Width of progressbar in number of characters.

    Yields
    ------
    Displays a progressbar to stdout which gets updated for each function call.
    """
    left = width * percent // 100
    right = width - left
    print(
        "\r[",
        "#" * left,
        " " * right,
        "]",
        f" {percent:.0f}%",
        sep="",
        end="",
        flush=True,
    )


if __name__ == "__main__":
    pass
