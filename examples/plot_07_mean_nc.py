# -*- coding: utf-8 -*-
"""
Calculate the spatial mean of a netCFD dataset over a shapefile
-----------------------------

"""

###############################################################################
# Import the required modules
# ---------------------------

import sys
from aquipy.netcdf_helpers import get_mean_polygone
import netCDF4
import matplotlib.pyplot as plt
import numpy as np
import fiona
from shapely.geometry import asShape, Point, Polygon


###############################################################################
# Configure the input
# -------------------
# Give the address of the data
fname_nc = "../data/netcdf/recharge_GDM_DE1_1951-2019_subset.nc"
# Give the address of the shapefile
fname_shp = "../data/shapefiles/shapefile.shp"
# Give the other variables
varstring = "recharge"
xstring = "lon"
ystring = "lat"
timestring = "time"
feature = 0
# set make_plot to false if don't want a plot
make_plot = True

###############################################################################
# Calculate the mean for the shapefile
# --------------------------

mean_recharge = get_mean_polygone(
    fname_nc,
    fname_shp,
    varstring,
    xstring,
    ystring,
    timestring="time",
    scaler=1,
    feature=0,
    make_plot=make_plot,
)
