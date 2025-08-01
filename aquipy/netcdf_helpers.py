# -*- coding: utf-8 -*-
"""
Functions to handle netCDF4 data sets.

.. currentmodule:: aquipy.netcdf_helpers

.. autosummary::
   extract_timeseries
   extract_and_average
"""
from datetime import datetime
import matplotlib.pyplot as plt
import netCDF4
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import os
import fiona
from shapely.geometry import asShape, Point
import shutil
from aquipy.fll import index_generator


def extract_timeseries(
    path,
    fname,
    xvalue,
    yvalue,
    varstring,
    xstring,
    ystring,
    timestring="time",
    scaler=1,
    output_dir=None,
    wellid=None,
    no_data_value=-9999,
):
    """
    Extracts and returns a time series based on coordinates XY from a netCDF file.

    Parameters
    ----------
    path : string
        path to directory where netCDF file is stored
    fname : string
        filename of the netCDF file
    xvalue : float
        Value of the x-coordinate.
    yvalue : float
        Value of the y-coordinate.
    varstring : string
        Name of the variable to extract.
    xstring : string
        Name of the x-coordinate.
    ystring : string
        Name of the y-coordinate.
    timestring : string, default: 'time'
        Name of the time variable
    scaler : float, default: 1
        A value to be multiplied with the extracted series.
    output_dir : string, default: None
        Path to an output directory. If None a directory will be created called
        "netcdf_out"
    wellid : str, default: None
        Specify an id (string or number) to be added in front of the file name.
    no_data_value : int, default: -9999
        Value to be replaced with np.nan    

    Returns
    -------
    timeseries_df : dataframe
        Dataframe with two columns: [timestring, varstring]
        timestring: Date time objects
        varstring: time series of the variable
    location_out : tuple of 2 floats
        x and y value of closest cell to provided location
    """
    if output_dir is None:
        output_dir = os.path.join(path, "netcdf_out")
        os.makedirs(output_dir, exist_ok=True)
    else:
        output_dir = os.path.join(output_dir, os.path.dirname(output_dir), "netcdf_out", varstring, "kernel_0")
        os.makedirs(output_dir, exist_ok=True)

    netcdffile = netCDF4.Dataset(os.path.join(path, fname), "r")
    rechts_arr = netcdffile.variables[xstring][:]
    hoch_arr = netcdffile.variables[ystring][:]
    times = netcdffile.variables[timestring]

    # convert numerics to date
    jd = netCDF4.num2date(times[:], times.units)

    # function to find index to nearest point
    def near(array, value):
        diff_array = np.abs(array - value)
        id = np.argmin(diff_array)
        # id = np.unravel_index(np.argmin(diff_array), diff_array.shape)
        return id

    # find nearest point to desired location
    ix = near(rechts_arr, xvalue)
    iy = near(hoch_arr, yvalue)

    # find value of projected coordinate system of nearest location
    rechts_out = netcdffile.variables[xstring][ix]
    hoch_out = netcdffile.variables[ystring][iy]

    # create dataframe from data to save it as txt (can be improved)
    timeseries = netcdffile.variables[varstring][:, iy, ix]
    # replace all no_data_values with np.nan
    timeseries[timeseries == no_data_value] = np.nan

    time_df = pd.DataFrame(jd, columns=[timestring])
    timeseries_df = pd.DataFrame(timeseries, columns=[varstring])
    time_timeseries_df = pd.concat([time_df, timeseries_df], axis=1)
    time_timeseries_df[varstring] = time_timeseries_df[varstring] * scaler

    # ---- workaround begin
    # workaround since the conversion from cftime._cftime.DatetimeGregorian to
    # datetime does not work properly, maybe a bug. For ruther info see
    # https://github.com/pvlib/pvlib-python/issues/944
    if wellid == None:
        fname_new = (
            str(rechts_out) + "_" + str(hoch_out) + "_" + varstring + "_timeseries.txt"
        )
    else:
        fname_new = (
            str(wellid) + str(rechts_out) + "_" + str(hoch_out) + "_" + varstring + "_timeseries.txt"
        )
    time_timeseries_df.to_csv(os.path.join(output_dir, fname_new + ".csv"), sep=",", index=False)
    time_timeseries_df = pd.read_csv(os.path.join(output_dir, fname_new + ".csv"))
    time_timeseries_df[timestring] = pd.to_datetime(
        time_timeseries_df[timestring]
    ).dt.date  # keep only date
    time_timeseries_df.to_csv(os.path.join(output_dir, fname_new + ".csv"), sep=",", index=False)
    # ---- workaround end

    return time_timeseries_df, (float(rechts_out), float(hoch_out))


def extract_timeseries_kernel(
    path,
    fname,
    xvalue,
    yvalue,
    varstring,
    xstring,
    ystring,
    timestring="time",
    kernel=1,
    scaler=1,
    output_dir=None,
    wellid=None,
    save_data=False,
    no_data_value=-9999,
):
    """
    Returns an averaged time series from multiple cells of netCDF file.

    The function extracts time series from each cell in a kernel surrounding a
    center cell. The center cell is the closest cell to the provided coordinates
    (xvalue, yvalue). The time series are averaged and a single series is
    returned. The kernel size can be adjusted. Cheks if a file with corresponding
    wellid and recharge kernel already exists, then only loads this file and 
    returns the series. 
    
    WARNING: JUST CHANGING THE RECHARGE FILE WON'T BE NOTICED!

    Parameters
    ----------
    path : string
        path to directory where netCDF file is stored
    fname : string
        filename of the netCDF file
    xvalue : float
        Value of the x-coordinate.
    yvalue : float
        Value of the y-coordinate.
    varstring : string
        Name of the variable to extract.
    xstring : string
        Name of the x-coordinate.
    ystring : string
        Name of the y-coordinate.
    timestring : string, default: 'time'
        Name of the time variable
    kernel : int, default: 1
        Kernel size for which time series will be extracted and averaged.
        1 : Kernel comprises 1 center cell and 8 surrounding cells.
        2 : Kernel comprises 1 center cell, 8 surrounding cells and 16 outer cells.
        3 : 1 center cell, 8 surrounding cells, 16 cells + ...
        4 : etc.
    scaler : float, default: 1
        A value to be multiplied with the extracted series.
    output_dir : string, default: None
        Path to an output directory. If None a directory will be created called
        "netcdf_out"
    id : str, default: None
        Specify an id (string or number) to be added in front of the file name.
    save_data : bool, default: False
        If True, all extracted time series for the whole kernel will be saved to disc.
    no_data_value : int, default: -9999
        Value to be replaced with np.nan

    Returns
    -------
    timeseries_df : dataframe
        Dataframe with two columns: [timestring, varstring]
        timestring: Date time objects
        varstring: time series of the variable as averaged value for the kernel
    location_out : tuple of 2 floats
        x and y value of closest cell to provided location
    """
    if output_dir is None:
        output_dir = os.path.join(path, "netcdf_out")
        os.makedirs(output_dir, exist_ok=True)
    else:
        output_dir = os.path.join(output_dir, os.path.dirname(output_dir), "netcdf_out", varstring, "kernel_" + str(kernel))
        os.makedirs(output_dir, exist_ok=True)


    # check if a file already exitst, if yes load and return content
    files = [i for i in os.listdir(output_dir) if "recharge.csv" in i]
    for file in files:
        file_split = file.split("_")
        if str(wellid) in file and file_split[-2] == str(kernel):
            print("! - Recharge file already exists. Taking this one:")
            print("! - " + file)
            print("* - If you changed the recharge file, please select another\n"
                  "    output directory or delete the old recharge files.")
            time_timeseries_df = pd.read_csv(os.path.join(output_dir, file))
            time_timeseries_df[timestring] = pd.to_datetime(
                time_timeseries_df[timestring]
            ).dt.date  # keep only date 
            return time_timeseries_df, (float(file_split[3]), float(file_split[4]))

    # load netCDF data set
    netcdffile = netCDF4.Dataset(os.path.join(path, fname), "r")
    
    # accessing the data
    rechts_arr = netcdffile.variables[xstring][:]
    hoch_arr = netcdffile.variables[ystring][:]
    times = netcdffile.variables[timestring]

    # convert numerics to date
    jd = netCDF4.num2date(times[:], times.units)

    # function to find index to nearest point
    def near(array, value):
        diff_array = np.abs(array - value)
        id = np.argmin(diff_array)
        # id = np.unravel_index(np.argmin(diff_array), diff_array.shape)
        return id

    # find nearest point to desired location
    ix = near(rechts_arr, xvalue)
    iy = near(hoch_arr, yvalue)

    print("Closest cell to provided location:")
    print("X: " + str(rechts_arr[ix]))
    print("Y: " + str(hoch_arr[iy]))
    print("index x, index y: " + str(ix) + ", " + str(iy))

    # find value of projected coordinate system of nearest location
    rechts_out = netcdffile.variables[xstring][ix]
    hoch_out = netcdffile.variables[ystring][iy]

    # get indexes for kernel relative to center cell
    indexes = index_generator(kernel)
    # make array for all extracted time series based on len of indexes, fill with nan
    timeseries = np.full((len(jd), len(indexes) + 1), np.nan)

    # fill matrix with data if index exists
    for i, id in enumerate(indexes):
        try:
            timeseries[:, i] = netcdffile.variables[varstring][
                :, iy + id[1], ix + id[0]
            ]
        except IndexError:
            pass

    
    if save_data:
        # save data to disc
        if wellid == None:
            fname_new = "_".join(
                [
                    str(rechts_out),
                    str(hoch_out),
                    "kernel",
                    str(kernel),
                    varstring,
                ])
        else:
            fname_new = "_".join(
                [
                    str(wellid),
                    str(rechts_out),
                    str(hoch_out),
                    "kernel",
                    str(kernel),
                    varstring,
                ])
        np.savetxt(os.path.join(output_dir, fname_new + "_whole_kernel.csv"), timeseries, delimiter=",")
        print('Indexes:', indexes)


    # Calculate the mean column-wise
    column_means = np.mean(timeseries, axis=0)

    # Identify columns with negative mean
    negative_mean_columns = column_means < 0

    # Fill columns with negative mean with np.nan
    timeseries[:, negative_mean_columns] = np.nan

    # replace all no_data_values with np.nan
    timeseries[timeseries == no_data_value] = np.nan
    
    # find index of center cell in indexes
    idx_center = [i for i in range(len(indexes)) if indexes[i] == (0, 0)][0]

    # average time series
    mean_timeseries = np.nanmean(timeseries, axis=1)

    # create the file name
    if wellid == None:        
        fname_new = "_".join(
            [
                str(xvalue),
                str(yvalue),
                str(rechts_out),
                str(hoch_out),
                "kernel",
                str(kernel),
                varstring,
            ])
    else:
        fname_new = "_".join(
            [
                str(wellid),
                str(xvalue),
                str(yvalue),
                str(rechts_out),
                str(hoch_out),
                "kernel",
                str(kernel),
                varstring,
            ])

    # plot all recharge time series last 300 time steps
    plt.plot(timeseries[-300:], alpha=0.05, color="grey")
    plt.plot(mean_timeseries[-300:], linestyle="-", label="averaged")
    plt.plot(timeseries[-300:, idx_center], linestyle="--", label="center cell")
    plt.xlabel("last 300 time steps")
    plt.ylabel(varstring)
    plt.legend()
    plt.title(
        f"All time series and averaged time series for\n"
        f"center cell at X{rechts_out},Y{hoch_out}\n"
        f"as closest cell to location X{xvalue},Y{yvalue}\n"
        f"with kernel size {kernel}."
    )
    plt.tight_layout()

    # create dataframe from data to save it as txt (can be improved)
    time_df = pd.DataFrame(jd, columns=[timestring])
    timeseries_df = pd.DataFrame(mean_timeseries, columns=[varstring])
    time_timeseries_df = pd.concat([time_df, timeseries_df], axis=1)
    time_timeseries_df[varstring] = time_timeseries_df[varstring] * scaler

    # ---- workaround begin
    # workaround since the conversion from cftime._cftime.DatetimeGregorian to
    # datetime does not work properly, maybe a bug. For ruther info see
    # https://github.com/pvlib/pvlib-python/issues/944
    time_timeseries_df.to_csv(os.path.join(output_dir, fname_new + ".csv"), sep=",", index=False)
    time_timeseries_df = pd.read_csv(os.path.join(output_dir, fname_new + ".csv"))
    time_timeseries_df[timestring] = pd.to_datetime(
        time_timeseries_df[timestring]
    ).dt.date  # keep only date 
    plt.savefig(os.path.join(output_dir, fname_new + ".png"), dpi=150)
    plt.close("all")
    time_timeseries_df.to_csv(os.path.join(output_dir, fname_new + ".csv"), sep=",", index=False)
    # ---- workaround end

    return time_timeseries_df, (float(rechts_out), float(hoch_out))


def extract_and_average(
    path, xvalues, yvalues, varstring, xstring, ystring, timestring="time"
):
    """
    Extract time series for a list of xy values and average the resulting series.

    Parameters
    ----------
    path : string
        Path to netCDF file including file name.
    xvalues : list of floats
        Value of the x-coordinate.
    yvalues : list of floats
        Value of the y-coordinate.
    varstring : string
        Name of the variable to extract.
    xstring : string
        Name of the x-coordinate.
    ystring : string
        Name of the y-coordinate.
    timestring : string, default: 'time'
        Name of the time variable

    Returns
    -------
    date : list
        List of datetime objects.
    timeseries : list
        List of extracted time series.

    """

    timeseries_df_list = []
    i = 0
    for i, (xvalue, yvalue) in enumerate(zip(xvalues, yvalues)):
        timeseries_df = extract_timeseries(
            path, xvalue, yvalue, varstring, xstring, ystring, timestring="time"
        )
        timeseries_df.rename(
            columns={"timeseries": (str(xvalue) + "_" + str(yvalue))}, inplace=True
        )
        timeseries_df_list.append(timeseries_df)
        # if i == 3:
        #     break
        # i += 1
        print(str(i) + "/" + str(len(xvalues)))
    average_df = pd.concat(timeseries_df_list, axis=1)

    print("Ready")


def extract_timeseries_polygone(
    path,
    fname_nc,
    fname_shp,
    varstring,
    xstring,
    ystring,
    timestring="time",
    scaler=1,
    feature=0,
):
    """
    Provide a shapefile and a netCDF dataset and all time series from cells which
    are located inside the polygone will be extracted and saved to disc.

    Parameters
    ----------
    path : string
        path to directory where netCDF file is stored
    fname : string
        filename of the netCDF file
    varstring : string
        Name of the variable to extract.
    xstring : string
        Name of the x-coordinate.
    ystring : string
        Name of the y-coordinate.
    timestring : string, default: 'time'
        Name of the time variable
    feature : integer, default: 0
        Number of the feature to be taken as the boundary starting with 0

    NOT YET IMPLEMENTED
    get_mean : bool, default: True
        If True, it will iterate over the exported files and calculates the mean value for each basin.
    """
    # list for points which will be extracted
    extracted_points = []
    # load netCDF dataset
    netcdffile = netCDF4.Dataset(os.path.join(path, fname_nc), "r")

    # get times from the nerCDF dataset
    times = netcdffile.variables[timestring]

    # get the coordinates for x and y from the netCDF dataset
    ys = netcdffile.variables[ystring][:]
    xs = netcdffile.variables[xstring][:]

    # open the shapefile
    shapefile = fiona.open(fname_shp)

    # select the right features and extract the coordinates
    coordinates = shapefile[feature]["geometry"]

    # Use Shapely to create the polygon form the coords
    shape = asShape(coordinates)

    # make dir for output
    export_path = os.path.join(path, varstring + "_export")
    if not os.path.exists(export_path):
        os.mkdir(export_path)

    # iterate over the points of the netCDF dataset
    for xy in zip(xs, ys):
        # convert the coordinates to a shapely.Point object
        point = Point(xy[0], xy[1])  # longitude, latitude
        # set new file name
        fname_new = str(xy[0]) + "_" + str(xy[1]) + "_" + varstring + "_timeseries.txt"
        # check if shapely.shape contains the shapely.point
        if shape.contains(point):
            extracted_points.append(xy)
            extract_timeseries(
                path,
                fname_nc,
                xy[0],
                xy[1],
                varstring,
                xstring,
                ystring,
                timestring="time",
                scaler=1,
            )
            # move extracted file
            src = os.path.join(path, fname_new)
            dst = os.path.join(export_path, fname_new)
            shutil.move(src, dst)

    # print the coordinates of the extracted time series
    print("The following time series have been extracted:")
    print(extracted_points)
    shapefile.close()

    # if get_mean == True:
    #     files = [os.path.join(export_path, i) for i in os.listdir(export_path)]
    #     print(files)
    #     df = pd.concat([pd.read_csv(fp) for fp in files], ignore_index=True)
    #     print(df)


def get_mean_polygone(
    fname_nc,
    fname_shp,
    varstring,
    xstring,
    ystring,
    timestring="time",
    scaler=1,
    feature=0,
    make_plot=False,
):
    """
    Provide a shapefile and a netCDF dataset and all time series from cells which
    are located inside the polygone will be extracted and saved to disc.

    Parameters
    ----------
    fname_nc : string
        filename of the netCDF file
    fname_shp : string
        filename of the shapefile
    varstring : string
        Name of the variable to extract.
    xstring : string
        Name of the x-coordinate.
    ystring : string
        Name of the y-coordinate.
    timestring : string, default: 'time'
        Name of the time variable
    feature : integer, default: 0
        Number of the feature to be taken as the boundary starting with 0
    make_plot : boolean, default: False
        Turn to True if you want a plot of the recharge series and its mean
    """

    netcdffile = netCDF4.Dataset(fname_nc, "r")

    # get the coordinates for x and y from the netCDF dataset
    ys = netcdffile.variables[ystring][:]
    xs = netcdffile.variables[xstring][:]

    # open the shapefile
    shapefile = fiona.open(fname_shp)

    # select the right features and extract the coordinates
    coordinates = shapefile[feature]["geometry"]

    # Use Shapely to create the polygon form the coords
    shape = asShape(coordinates)

    # initialize vectors with the shapefile coordinates
    x_shp = []
    y_shp = []

    # function to find index to nearest point
    def near(array, value):
        diff_array = np.abs(array - value)
        id = np.argmin(diff_array)
        # id = np.unravel_index(np.argmin(diff_array), diff_array.shape)
        return id

    # append the shapefile coordinates
    for i in range(len(coordinates["coordinates"])):
        if type(coordinates["coordinates"][i]) is tuple:
            x_shp.append(coordinates["coordinates"][i][0])
            y_shp.append(coordinates["coordinates"][i][1])
        else:
            for j in range(len(coordinates["coordinates"][i])):
                if type(coordinates["coordinates"][i][j]) is tuple:
                    x_shp.append(coordinates["coordinates"][i][j][0])
                    y_shp.append(coordinates["coordinates"][i][j][1])
                else:
                    for k in range(len(coordinates["coordinates"][i][j])):
                        if type(coordinates["coordinates"][i][j][k]) is tuple:
                            x_shp.append(coordinates["coordinates"][i][j][k][0])
                            y_shp.append(coordinates["coordinates"][i][j][k][1])
                        for m in range(len(coordinates["coordinates"][i][j][k])):
                            if type(coordinates["coordinates"][i][j][k][m]) is tuple:
                                x_shp.append(coordinates["coordinates"][i][j][k][m][0])
                                y_shp.append(coordinates["coordinates"][i][j][k][m][1])

    # define the x- and y- coordinates of the shapefile
    x_subcatch = np.array(
        [coord for coord in xs if coord >= min(x_shp) and coord <= max(x_shp)]
    )
    y_subcatch = np.array(
        [coord for coord in ys if coord >= min(y_shp) and coord <= max(y_shp)]
    )

    # calculate the extreme coordinates of the shapefile
    ix_l = near(xs, x_subcatch[0])
    ix_r = near(xs, x_subcatch[-1])
    iy_l = near(ys, y_subcatch[0])
    iy_r = near(ys, y_subcatch[-1])

    # calculate the subset of netCDF dataset
    subgrid = netcdffile.variables[varstring][:, iy_l : iy_r + 1, ix_l : ix_r + 1]

    # Use Shapely to create the polygon form the coords
    shape = asShape(coordinates)

    # initialize the matrix collecting the recharge data
    rech_matrix = []

    # if make_plot is true, then open a figure
    if make_plot:
        plt.figure()

    # # iterate over the points of the netCDF dataset
    for x in x_subcatch:
        for y in y_subcatch:

            # convert the coordinates to a shapely.Point object
            point = Point(x, y)  # longitude, latitude

            if shape.contains(point):

                # find nearest point to desired location
                ix = near(x_subcatch, x)
                iy = near(y_subcatch, y)

                # extract the recharge series for that point
                rech_array = subgrid[:, iy, ix]

                if rech_array.mask.all():
                    continue

                else:
                    # append it
                    rech_matrix.append(rech_array[:])

                    # plot it it if make_plot is true
                    if make_plot:
                        plt.plot(rech_array[500:1500], linewidth=0.5)

    # calculate the mean
    mean_recharge = np.mean(np.array(rech_matrix), axis=0)

    if make_plot:
        plt.plot(mean_recharge[500:1500], "--", color="k", linewidth=1.5)
        plt.xlabel("Time")
        plt.ylabel("Recharge")
        plt.title("Recharge series and its mean")
    return mean_recharge