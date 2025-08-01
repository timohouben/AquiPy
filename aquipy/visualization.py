# -*- coding: utf-8 -*-
"""
Functions to visualize rresults, time series etc.

.. currentmodule:: aquipy.visualization

Visualization Functions
^^^^^^^^^^^^^^^^^^^^^^^

.. autosummary::
   plot_spectrum

"""
import numpy as np
import matplotlib.pyplot as plt
import os
import itertools
import pandas as pd
import fiona
import seaborn as sns

plt.style.use("ggplot")


# define shapefile schema
SCHEMA = {
    "geometry": "Point",
    "properties": [
        ("id", "float"),
        ("location_gwm_x", "float"),
        ("location_gwm_y", "float"),
        ("location_recharge_x", "float"),
        ("location_recharge_y", "float"),
        ("T", "float"),
        ("log10T", "float"),
        ("S", "float"),
        ("log10S", "float"),
        ("tc", "float"),
        ("log10tc", "float"),
        ("aquifer_length", "float"),
        ("x", "float"),
        ("cov1", "float"),
        ("cov2", "float"),
        ("cov3", "float"),
        ("cov4", "float"),
        ("facc_thresh", "float"),
        ("which_fll", "str"),
    ],
}


def plot_spectrum(
    data,
    frequency,
    name=None,
    labels=None,
    path=None,
    savefig=True,
    lims=None,
    linestyle="-",
    marker="",
    # markersize=None,
    grid="both",
    unit="[Hz]",
    heading="None",
    figtxt=None,
    comment=None,
    r2=None,
    ext=".png",
    showplot=False,
):
    """
    Function to plot one or multiple power spectra.

    Parameters
    ----------
    data : 2-D :class:`numpy.ndarray`
        Each row represents a seperate power spectrum.
    frequency : 1-D :class:`numpy.ndarray`
        Corresponding frequencies of data.
    name : :class:`str`
        Name of file. If None, time is used.
    labels : :class:`list` of :class:`str`
        Labels for different power spectra as list in same order as data.
    path : :class:`str`
        Path to store the image.
    savefig : :class:`bool`
        Whether to save the image or not.
    lims : :class:`list` with 2 :class:`tuple`
        lims[0] = x limit as tuple (xmin,xmax)
        lims[1] = y limit as tuple (ymin,ymax)
        e.g. lims = [(1e-8,1e-4),(1e0,1e5)]
    linestyle : :class:`list`, default: '-'
        List with linestyles for differenct spectra.
    marker : :class:`list`, default: ''
        List with marker for differenct spectra.
    grid : :class:`str`, default: both
        "major", "minor", "both", "none"
    unit : :class:`str`, default: '[Hz]‘
        Unit of frequency.
    heading : :class:`str`, default: None
        Provide a heading for the image. If None, no heading.
    figtxt : :class:`str`, default: None
        Provide an annotation for a box below the figure. If None, no annotaion.
    comment : :class:`str`, default: ""
        A comment.
    r2 : :class:`float`, default: None
        An r2 value from the fit analytical sol. to data.
    ext : :class:`str`, default: '.png'
        File extension of the saved image.
        '.png', '.eps', '.jpg'
    showplot : :class:`bool`, default: False
        If True, the plot will be shown.

    Yields
    ------
    One saved image in path.
    """

    plt.figure(figsize=[10, 5])
    plt.grid(which=grid, color="grey", linestyle="-", linewidth=0.2)
    if np.ndim(data) == 1:
        plt.loglog(
            frequency,
            data,
            label=str(labels[0]),
            linewidth=1,
            linestyle=linestyle,
            marker=marker,
            # markersize=markersize,
            alpha=0.5
        )
    elif (np.ndim(data) != 1) & (np.ndim(frequency) == 1):
        for i, spectrum in enumerate(data):
            plt.loglog(
                frequency,
                spectrum,
                label=labels[i],
                linewidth=1,
                linestyle=linestyle[i],
                marker=marker[i],
                alpha=0.5
                # markersize=markersize[i],
            )
    else:
        for i, spectrum in enumerate(data):
            plt.loglog(
                frequency[i],
                spectrum,
                label=labels[i],
                linewidth=1,
                linestyle=linestyle[i],
                marker=marker[i],
                alpha=0.5
                # markersize=markersize[i],
            )
    if lims is not None:
        plt.xlim(lims[0])
        plt.ylim(lims[1])
    if heading is not None:
        plt.title(heading)
    if labels is not None:
        plt.ylabel("Power Spectrum")
        plt.xlabel("Frequency %s" % unit)
    plt.legend(loc="best")
    if figtxt is not None:
        plt.figtext(
            0.135,
            -0.1,
            figtxt,
            horizontalalignment="left",
            bbox=dict(boxstyle="square", facecolor="#F2F3F4", ec="1", pad=0.4, alpha=1),
        )
    if r2 is not None:
        if lims is None:
            plt.text(
                np.min(frequency) * 10,
                np.min(data) * 10,
                r"$R^2\ =\ {:.4f}$".format(r2),
            )
        else:
            plt.text(
                np.min(lims[0][0]) * 10,
                np.min(lims[1][0]) * 10,
                r"$R^2\ =\ {:.4f}$".format(r2),
            )

    if path is not None:
        import datetime

        if name is None:
            name = datetime.datetime.now().strftime("%Y-%m-%d_%H:%M:%S")
    
    #plt.tight_layout()

    if savefig == True:
        if comment == None:
            plt.savefig(
                os.path.join(path, "_".join([str(name), "spectra" + ext])),
                pad_inches=0.5,
                dpi=100
            )
        else:

            plt.savefig(
                os.path.join(path, "_".join([str(name), comment, "spectra" + ext])),
                pad_inches=0.5,
                dpi=100
            )
        plt.close("all")

    if showplot == True:
        plt.show()

    # plt.close()


def plot_timeseries_vis(
    data, ts_for_plot, labels, comment, ext, name, showplot, grid="both", path=None
):
    fig, ax = plt.subplots(figsize=[10, 5])
    plt.grid(which=grid, color="grey", linestyle="-", linewidth=0.2)

    if ts_for_plot != len(data[0]):
        ts_for_plot = len(data[0])

    plot_ts = []
    for val in range(ts_for_plot):
        plot_ts.append(val + 1)

    if np.ndim(data) == 1:
        print("data list: " + data)
        ax.plot(plot_ts, data)
    else:
        for h, r in enumerate(data):
            if h == 0:
                (a,) = ax.plot(plot_ts, r, color="#1f77b4", linewidth=1, alpha=0.5)
                ax.set_ylim((min(r), max(r)))
            else:
                secy = ax.twinx()
                (b,) = secy.plot(plot_ts, r, color="red", linewidth=1, alpha=0.5)
                secy.set_ylabel(labels[1])
                secy.set(ylim=(min(r), max(r)))

    if labels is not None:
        ax.set_xlabel("Time")
        ax.set_ylabel("Head")
        secy.set_ylabel("Recharge")

    plt.legend(handles=[a, b], labels=labels)
    plt.tight_layout()

    if path is not None:
        import datetime

        if name is None:
            name = datetime.datetime.now().strftime("%Y-%m-%d_%H:%M:%S")

    if not os.path.exists(path):
        os.makedirs(path)

    if comment == None:
        plt.savefig(
            os.path.join(path, "_".join([str(name), "timeseries" + ext])),
            pad_inches=0.5,
            dpi=100,
        )
    else:
        plt.savefig(
            os.path.join(path, "_".join([str(name), comment, "timeseries" + ext])),
            dpi=100,
        )

    plt.close("all")

    if showplot == True:
        plt.show()


def plot_fll_single(
    path_up,
    path_down,
    obspnt_idx,
    id,
    dem,
    river,
    flowdir,
    comment,
    gwlevel=None,
    layers=["flowdir", "river"],
    output_path=None,
    savefig=False,
    zoom=20,
):
    """Plots the FLL from an observation well on a map with the provided rasters."""

    if path_up == [] or path_down == []:
        print("No path was created for the current observation well.")

    path = path_up + path_down
    min_lim = np.min(path, axis=0)
    max_lim = np.max(path, axis=0)
    ylims = (min_lim[0] - zoom, max_lim[0] + zoom)
    xlims = (min_lim[1] - zoom, max_lim[1] + zoom)

    try:
        demvmin = np.min(dem[min_lim[0] : max_lim[0], min_lim[1] : max_lim[1]])
        demvmax = np.max(dem[min_lim[0] : max_lim[0], min_lim[1] : max_lim[1]])
    except ValueError:
        pass

    plt.figure(figsize=(10, 10))
    plt.ylim(ylims)
    plt.xlim(xlims)
    plt.plot(
        [path_down[i][1] for i in range(len(path_down))],
        [path_down[i][0] for i in range(len(path_down))],
        marker="*",
        color="blue",
    )
    plt.plot(
        [path_up[i][1] for i in range(len(path_up))],
        [path_up[i][0] for i in range(len(path_up))],
        marker="*",
        color="red",
    )
    plt.plot(
        [path_down[i][1] for i in range(len(path_down))][-1],
        [path_down[i][0] for i in range(len(path_down))][-1],
        marker="o",
        markersize=5,
        color="blue",
    )
    plt.plot(
        [path_up[i][1] for i in range(len(path_up))][-1],
        [path_up[i][0] for i in range(len(path_up))][-1],
        marker="o",
        markersize=5,
        color="red",
    )
    plt.plot(obspnt_idx[1], obspnt_idx[0], marker="^", markersize=10, color="white")
    plt.plot(
        [path_up[0][1], path_up[-1][1]],
        [path_up[0][0], path_up[-1][0]],
        color="red",
        linestyle="--",
    )
    plt.plot(
        [path_down[0][1], path_down[-1][1]],
        [path_down[0][0], path_down[-1][0]],
        color="blue",
        linestyle="--",
    )

    river_y, river_x = np.where(river > 0)
    shapex = np.shape(river)[1]
    shapey = np.shape(river)[0]
    x = np.linspace(0, shapex - 1, shapex)
    y = np.linspace(0, shapey - 1, shapey)
    xx, yy = np.meshgrid(x, y)

    if "flowdir" in layers:
        plt.imshow(flowdir)
        plt.colorbar()
    if "dem" in layers:
        try:
            plt.imshow(dem, vmin=demvmin, vmax=demvmax, cmap="terrain")
        except UnboundLocalError:
            print("* - Image boundaries of FLL plot could not be determined.")
            plt.imshow(dem, cmap="terrain")
        plt.colorbar()
    if "contour" in layers:
        plt.contour(xx, yy, dem, colors="black", alpha=0.5)
    if "river" in layers:
        # plt.imshow(river)
        # displaying river as scatter plot because alpha in imshow leads to problems
        plt.scatter(river_x, river_y, s=20, c="orange")
    if savefig == True:
        plt.savefig(
            os.path.join(
                output_path,
                str(id) + "_" + "_".join(layers),
            )
            + "_"
            + comment
            + ".png",
            dpi=300,
        )
        plt.close("all")
    else:
        plt.show()


def make_boxplots(
    output_path,
    spa_results,
    parameters=["T", "S", "tc"],
    groups=["facc_thresh", "which_fll"],
    limits=[(1e-8, 1), (1e-5, 1), (1, 1e6)],
    scale="log",
):
    """
    Make boxplot from spa_results.csv file. Maximum combinations of groups = 6.

    Parameters
    ----------

    output_path : string
        Path to the directory to save the images.
    spa_results : string
        Path to the spa_results.csv file.
    """

    spa_results = pd.read_csv(spa_results)
    spa_results = spa_results.drop(spa_results[spa_results["cov1"] == "None"].index)

    a = np.unique(spa_results[groups[0]])
    b = np.unique(spa_results[groups[1]])
    combs = [i for i in itertools.product(a, b)]

    colors = [
        "#008B8B",
        "#556B2F",
        "#D2691E",
        "#6495ED",
        "#FFDAB9",
        "#FFA500",
    ]

    fig, axes = plt.subplots(nrows=1, ncols=len(parameters), figsize=(20, 10))

    # plt.rc('font', size=25)
    for parameter, ax, limit in zip(parameters, axes, limits):
        data = []
        for comb in combs:
            data.append(
                spa_results[parameter][
                    (spa_results[groups[0]] == comb[0])
                    & (spa_results[groups[1]] == comb[1])
                ]
            )
        bplot = ax.boxplot(data, notch=True, patch_artist=True)
        for i in range(len(bplot["boxes"])):
            bplot["boxes"][i].set_facecolor(colors[i])
        ax.set_xticklabels([str(i).strip("(,')''") for i in combs], rotation=90)
        ax.set_yscale(scale)
        ax.set_xlabel(parameter)
        ax.set_ylim(limit)
    fig.tight_layout()
    savepath = os.path.join(output_path, "boxplots_" + "_".join(parameters) + ".png")
    plt.savefig(savepath, dpi=300)
    plt.close()
    print("Saved boxplots in {}".format(output_path))


def make_shapes_from_results(output_dir, pspa_results, groups, schema=SCHEMA):
    """
    Create shapefiles from the results of the SpA GW study.


    Parameters
    ----------
    output_dir : :class:`str`
        Path to the directory where the files should be stored.
    pspa_results : :class:`str`
        Path to the SpA results file for multiple locations.
    groups : :class:`lst` of `str`
        Column names for which results will be grouped. Every combination
        of unique values form these columns will result in a single shape file.


    Yields
    ------
    A single shapefile for every unique combination of values from the columns
    provided from in list 'groups'. The SpA results are written to the attribute
    table of the shapefile.

    TO DO
    -----

    - include possibility to change CRS, provide the column name for the CRS

    """
    spa_results = pd.read_csv(pspa_results)
    # generate the combinations from groups
    a = np.unique(spa_results[groups[0]])
    b = np.unique(spa_results[groups[1]])
    combs = [i for i in itertools.product(a, b)]

    # drop na
    spa_results = spa_results.drop(spa_results[spa_results["cov1"] == "None"].index)

    for comb in combs:

        # subset results to match combinations of groups
        spa_results_f1 = spa_results[
            (spa_results["facc_thresh"] == comb[0])
            & (spa_results["which_fll"] == comb[1])
        ]
        # set path for shapefile
        shape = os.path.join(
            output_dir, "spa_results_" + str(comb[0]) + "_" + str(comb[1]) + ".shp"
        )

        row_dict = {}
        # fill dict based on schema
        for parameter in schema["properties"]:
            if "log10" in parameter[0]:
                param_log = parameter[0].replace("log10", "")
                row_dict.update({parameter[0]: np.log10(spa_results_f1[param_log])})
            else:
                row_dict.update({parameter[0]: spa_results_f1[parameter[0]]})

        pointShp = fiona.open(
            shape, mode="w", driver="ESRI Shapefile", schema=schema, crs="EPSG:4326"
        )

        # write dict to file (procedure can be improved)
        for i in range(len(spa_results_f1)):
            table = {}
            coords = {
                "type": "Point",
                "coordinates": (
                    row_dict["location_gwm_x"].values[i],
                    row_dict["location_gwm_y"].values[i],
                ),
            }
            for parameter in schema["properties"]:
                if isinstance(row_dict[parameter[0]].values[i], np.int64):
                    table.update({parameter[0]: int(row_dict[parameter[0]].values[i])})
                else:
                    table.update({parameter[0]: row_dict[parameter[0]].values[i]})

            rowDict = {"geometry": coords, "properties": table}
            pointShp.write(rowDict)
        # close fiona object
        pointShp.close()
        print("Saved shapefile in /vis for combination: ", str(comb[0]), str(comb[1]))


def make_corr_heatmap(csvpath, output_dir, variables=None, comment=""):
    """
    Make a correlation heat map from a csv file.

    Parameters
    ----------
    csvpath : :class:`str`
        Path to csv file.
    output_dir : :class:`str`
        Directory to save the plot.
    variables : :class:`list`, default: None
        Variables to use for the correlation analysis. If None all columns will
        be considered as variables.
    """
    # load data
    df = pd.read_csv(csvpath)
    # subset the dataframe
    if variables is not None:
        df = df[variables]
    correlations = df.corr()
    size = len(df.columns)
    # Set up the matplotlib plot configuration
    f, ax = plt.subplots(figsize=(size / 2 + 2, size / 2))
    # Generate a mask for upper traingle
    mask = np.triu(np.ones_like(correlations, dtype=bool))
    # Configure a custom diverging colormap
    cmap = sns.diverging_palette(230, 20, as_cmap=True)
    # Draw the heatmap
    sns.heatmap(
        correlations, vmin=-1, vmax=1, annot=True, mask=mask, cmap=cmap, fmt=".2f"
    )
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, "correlation_heat.png"), dpi=200)
    plt.close()


def make_scatter_map(
    csvpath,
    output_dir,
    x_name,
    y_name,
    variable,
    comment="",
    cbarlims=(None, None),
    xlims=None,
    ylims=None,
    cbarlabel="",
    log=False,
    **kwargs
):
    """
    Create a map as scatter plot from a csv file containing spatial information.

    Parameters
    ----------
    csvpath : :class:`str`
        Path to the csv file.
    output_dir : :class:`str`
        Directory to save the figure in.
    x_name : :class:`str`
        Columnname of the column containing the x coordinates
    y_name : :class:`str`
        Columnname of the column containing the y coordinates
    variable : :class:`str`
        Columnname of the column to plot the data
    cbarlim : :class:`tuple`, default: (None, None)
        Provide a limit (min, max) for the colorbar
    cbarlabel : :class:`str`, default: ""
        Text to be added at the end of the label of the colorbar.
    log : :class:`bool`
        Whether to log the data or not.
    """
    df = pd.read_csv(csvpath)
    cbarlabel = variable + " " + cbarlabel
    c = df[variable]

    if log == True:
        c = np.log10(df[variable])
        cbarlabel = "log" + cbarlabel
        ltext = "log"
    else:
        ltext = "lin"

    plt.figure(figsize=(11, 10))
    plt.scatter(
        df[x_name], df[y_name], c=c, vmin=cbarlims[0], vmax=cbarlims[1], **kwargs
    )
    plt.colorbar(label=cbarlabel, **kwargs)
    filename = "map_" + variable + "_" + ltext + comment + ".png"
    plt.tight_layout()
    if xlims is not None:
        plt.xlim(xlims)
    if ylims is not None:
        plt.ylim(ylims)
    plt.savefig(os.path.join(output_dir, filename), dpi=200)


def make_histograms(csvpath, output_dir, variables, comment="", logs=False, **kwargs):
    """
    Create histograms for selected variables (columns) in csv file.

    Parameters
    ----------
    csvpath : :class:`str`
        Path to the csv file.
    output_dir : :class:`str`
        Directory to save the figure in.
    variables : :class:`str`
        Columnname of the column to plot the data
    logs : list of bools
        A list of bools corresponding to each variable. If log == True, data
        will be log10 transformed before plotting.
    **kwargs :
        Keword arguments passed to plt.hist()
    """
    df = pd.read_csv(csvpath)

    ncols = int(np.round(np.sqrt(len(variables)), 0))
    if len(variables) % 2 == 0:
        nrows = len(variables) // ncols
    else:
        nrows = len(variables) // ncols + 1

    fig, axes = plt.subplots(
        nrows=nrows, ncols=ncols, figsize=(nrows * 2 + 1, ncols * 2 + 1)
    )
    for variable, ax, log in zip(variables, np.ravel(axes), logs):
        if log == True:
            c = np.log10(df[variable])
        else:
            c = df[variable]
        ax.hist(c, **kwargs)
        ax.set_title(variable)
    plt.tight_layout()
    plt.savefig(
        os.path.join(output_dir, "hist_" + "_".join(variables) + comment + ".png"),
        dpi=200,
    )


def corr_scatter(series1, series2):
    """Make a scatter plot for two series in order to evaluete their correlation.

    Parameters
    ----------
    series1 : :class:`1D np.array`

    series2 : :class:`1D np.array`

    Yields
    ------
    A scatter plot of series1 vs series2.

    """

    plt.plot()
