# -*- coding: utf-8 -*-
"""
Functions for spaital data processing

.. currentmodule:: aquipy.spaital

Spaital Functions
^^^^^^^^^^^^^^^^^

.. autosummary::
   

"""
import numpy as np
import matplotlib.pyplot as plt
import rasterio
import os
import itertools
import pandas as pd
import fiona
from aquipy.misc import progress
import geopandas as gpd


def raster_replace_value(filepath, value, replace, band=1):
    """Replace a value with another value in the raster.

    Parameters
    ----------
    filepath : :class:`string`
        Path to the file including filename.
    value : :class:`float`
        The value in the raster which should be replaced.
    replace : :class:`float`
        The value which should replace the original value.
    band : :class:`int`, default: 1
        The band of the raster.

    Yields
    ------
    A new raster file in the same directory with the value replaced.

    Returns
    -------
    dem_replaced : :class:`rasterio Object``
        Returns the new raster as rasterio object.
    """
    raster_file = rasterio.open(filepath)
    raster = raster_file.read(1)
    raster[raster == value] = replace
    # open new file to save changed raster
    filepath_new = os.path.join(
        os.path.dirname(filepath),
        os.path.basename(filepath).split(".")[0]
        + "_"
        + str(replace)
        + "."
        + os.path.basename(filepath).split(".")[1],
    )
    with rasterio.open(
        filepath_new,
        "w",
        driver="GTiff",
        height=raster.shape[0],
        width=raster.shape[1],
        count=1,
        dtype=raster.dtype,
        crs=raster_file.crs,
        transform=raster_file.transform,
    ) as new_dataset:
        new_dataset.write(raster, 1)
        print("! - New raster saved under", filepath_new)


def csv_to_shape(schema):
    """Create a shapefile from a csv file.

    Parameters
    ----------

    schema : :class:`dict`
        Defines the conversion from the csv to the shapefile and its type.

        Example:

        SCHEMA = {
            'geometry':'Point',
            'properties':[
                ('id', 'float'),
                ('location_gwm_x', 'float'),
                ('location_gwm_y', 'float'),
                ('location_recharge_x', 'float'),
                ('location_recharge_y', 'float'),
                ('which_fll', 'str')
                ]
            }

    Yields
    ------
    Esri shapefile in output_dir.
    """
    pass

    ### FUNCTION NOT YET READY

    # df_path = "/Users/houben/phd/python/aquipy/repo/AquiPy/data/spa_results/spa_statistics_test_multi_compare.csv"
    # df = pd.read_csv(df_path)
    # output_dir = "/Users/houben/phd/studies/SpA-Bayern/spa/PROHRAMMING"
    # shapename = os.path.basename(df_path)[:-4]

    # # set path for shapefile
    # shape = os.path.join(output_dir, shapename + ".shp")

    # schema = {
    #     'geometry':'Point',
    #     'properties':[
    #         ('id', 'float'),
    #         ('location_gwm_x', 'float'),
    #         ('location_gwm_y', 'float'),
    #         ('location_recharge_x', 'float'),
    #         ('location_recharge_y', 'float'),
    #         ('T_std', 'float'),
    #         ('T_var', 'float'),
    #         ('T_mean', 'float'),
    #         ('T_max', 'float'),
    #         ('T_min', 'float'),
    #         ('T_median', 'float'),
    #         ('S_std', 'float'),
    #         ('S_var', 'float'),
    #         ('S_mean', 'float'),
    #         ('S_max', 'float'),
    #         ('S_min', 'float'),
    #         ('S_median', 'float'),
    #         ('tc_std', 'float'),
    #         ('tc_var', 'float'),
    #         ('tc_mean', 'float'),
    #         ('tc_max', 'float'),
    #         ('tc_min', 'float'),
    #         ('tc_median', 'float'),
    #         ('aquifer_length_std', 'float'),
    #         ('aquifer_length_var', 'float'),
    #         ('aquifer_length_mean', 'float'),
    #         ('aquifer_length_max', 'float'),
    #         ('aquifer_length_min', 'float'),
    #         ('aquifer_length_median', 'float'),
    #         ('x_std', 'float'),
    #         ('x_var', 'float'),
    #         ('x_mean', 'float'),
    #         ('x_max', 'float'),
    #         ('x_min', 'float'),
    #         ('x_median', 'float')
    #         ]
    #     }

    # c_name_x = "location_gwm_x"
    # c_name_y = "location_gwm_y"

    # row_dict = {}
    # # fill dict based on schema
    # for parameter in schema["properties"]:
    #     print(parameter)
    #     row_dict.update({parameter[0]:df[parameter[0]]})
    # # open shapefile
    # pointShp = fiona.open(shape, mode='w', driver='ESRI Shapefile', schema = schema, crs = "EPSG:4326")

    # # write dict to file (procedure can be improved)
    # for i in range(len(df)):
    #     table = {}
    #     coords = {'type':'Point', 'coordinates': (row_dict[c_name_x].values[i],row_dict[c_name_y].values[i])}
    #     for parameter in schema["properties"]:
    #         if isinstance(row_dict[parameter[0]].values[i], np.int64):
    #             table.update({parameter[0]:int(row_dict[parameter[0]].values[i])})
    #         else:
    #             table.update({parameter[0]:row_dict[parameter[0]].values[i]})

    #     rowDict = {
    #         'geometry' : coords,
    #         'properties': table
    #     }
    #     pointShp.write(rowDict)
    # #ose fiona object
    # pointShp.close()
    # print("Saved shapefile in", output_dir)


def length(p1, p2):
    """Return the euclidean distance based on two points in XY-plane.

    Parameters
    ----------
    p1, p2 : :class:`tuple`
        Point 1 and point 2, each a tuple of (X,Y) coordinates.

    Returns
    -------
    The euclidean distance as scalar float.

    """
    return np.sqrt((p2[0] - p1[0]) ** 2 + (p2[1] - p1[1]) ** 2)


def azimuth(p1, p2):
    """Calculate the azimuth of a line based on two points in the XY-Plane.

    The resulting value represents the direction of the vector starting at point
    1 towards point 2 in degrees with the following encoding:

    North   = 0°
    East    = 90°
    South   = 180°
    West    = 270°

    Parameters
    ----------
    p1, p2 : :class:`tuple`
        Point 1 and point 2, each a tuple of (X,Y) coordinates.

    Returns
    -------
    A scalar value representing the direction of the vetor in degrees.
    """

    if p2[1] != p1[1]:
        azi = np.degrees(np.arctan((p2[0] - p1[0]) / (p2[1] - p1[1])))
        if azi < 0:
            azi = 360 + azi
            return azi
        else:
            return azi
    else:
        return 90


def main_fault_direction(p_faults):
    """Calculate the main fault direction and sum of lengths of all faults.

    Based on a shapefile with exploded LINESTRING elements representing faults
    (their length orientation), this function calculates the main fault
    direction and sum of fault length and returns those two scalar values.

    The main fault direction is extracted from the bin with the most faults.
    A bin width of 5° is chosen. Fault direction can range from 0° till 180°.

    ATTENTION:
        Preprocess the shapefile in such a way that it only contains LINESTRINGS
        with two points for each feature! QGIS' internal function "explode"
        serves this purpose well!

    Parameters
    ----------
    p_faults : :class:`string`
        Path to the shapefile with the faults.

    Returns
    -------
    main_fault_dir : :class:`int`
        The main Fault direction (converted integer from float value) as center
        of class.
    sum_of_length : :class:`float`
        The sum of all legnths of segments (=feature) in shapefile
    """
    faults = fiona.open(p_faults)
    lengths = []
    azimuths = []

    print("! - Processing Features...")
    for i in range(len(faults)):
        percent = int(i / len(faults) * 100)
        progress(percent)
        try:
            p1 = faults[i]["geometry"]["coordinates"][0]
            p2 = faults[i]["geometry"]["coordinates"][1]
        except TypeError:
            print("\n* - Detected feature without coordinates. Skipping...")
            continue
        lengths.append(length(p1, p2))
        azimuths.append(azimuth(p1, p2))

    # limit direction to 0-180 instead of 0-365 since e.g. 90=270 etc.
    azimuths_capped = []
    for azi in azimuths:
        if azi >= 180:
            azi = azi - 180
        azimuths_capped.append(azi)

    hist = np.histogram(a=azimuths_capped, weights=lengths, bins=int(180 / 5))
    loc = np.argmax(hist[0])

    print(
        "\n! - Dominant fault direction:",
        np.round(hist[1][loc], 2),
        "till",
        np.round(hist[1][loc + 1], 2),
        f"\n! - Returning center of class.",
    )

    main_fault_dir = int(np.mean((hist[1][loc], hist[1][loc + 1])))
    sum_of_length = np.sum(lengths)

    return main_fault_dir, sum_of_length


def get_faults_per_catchments(p_faults, p_catchments, output_dir, savefeatures=False):
    """Calculate the main fault direction and sum of length for each catchment.

    Takes a shapefile with polygones (=catchments, features) and a shapefile
    with exploded 2-point LINESTRING elements (see docstring from function
    main_fault_direction for more info) and calculates the main fault direction
    and the sum of all faults for each catchment, finally saves a
    new shapefile with new columns in data table holding these values for each
    feature (=catchment).

    ATTENTION:
        Ensure that each feature holds a single polygone and use the same CRS
        for both shapefiles!

    Parameters
    ----------
    p_faults : :class:`string`
        Path to the shapefile with faults.
    p_catchments : :class:`string`
        Path to the shapefile with catchments.
    output_dir : :class:`string`
        Path to the output directory.
    savefeatures : :class:`bool`
        Whether or not to store the individual shapefiles of the fauls clipped
        to each catchment.

    Returns
    -------
    main_fault_dir : :class:`list of integers`
        Values of main fault directions for each feature in catchments shapefile.
    fault_lengths : :class:`list of floats`
        Values of sum of fault lengths for each feature in catchments shapefile.

    """
    # load datasets
    print("! - Loading Datasets...")
    catchments = gpd.read_file(p_catchments)
    faults = gpd.read_file(p_faults)
    # pandas explode is different to the standard QGIS function.
    # Preprocessing in QGIS required!
    # faults = faults.explode(index_parts=True)

    f_faults = os.path.basename(p_faults)

    main_fault_dirs = []
    fault_lengths = []

    for i in range(0, len(catchments)):
        print("! - Processing catchment", i, "/", str(len(catchments)))
        f_faults_clipped = os.path.join(
            output_dir, f_faults.split(".")[0] + "_" + str(i) + ".shp"
        )
        if os.path.exists(f_faults_clipped):
            faults_clipped = gpd.read_file(f_faults_clipped)
        else:
            print("! - Clipping faults with catchment...")
            # clip shapefile
            faults_clipped = faults.clip(catchments.geometry[i])
            faults_clipped = faults_clipped.explode(index_parts=True)
        try:
            faults_clipped.to_file(f_faults_clipped)
            main_fault_dir, fault_length = main_fault_direction(f_faults_clipped)
        except ValueError:
            print("* - No faults in catchment.")
            main_fault_dir, fault_length = np.nan, np.nan
        main_fault_dirs.append(main_fault_dir)
        fault_lengths.append(fault_length)

        if savefeatures is False:
            for ext in [".cpg", ".dbf", ".prj", ".shx", ".shp"]:
                try:
                    os.remove(f_faults_clipped.split(".")[0] + ext)
                except:
                    pass

    catchments["f_dir"] = main_fault_dirs
    catchments["f_length"] = fault_lengths

    catchments.to_file(
        os.path.join(
            output_dir,
            os.path.basename(p_catchments).split(".")[0] + "_faults" + ".shp",
        )
    )

    return main_fault_dirs, fault_lengths
