# -*- coding: utf-8 -*-
"""
Head: Load recharge from netCDF
-------------------------------

The :any:`Head` class can be used to load a head time series and a corresponding
recharge time series. In this example we are going to load the head time series
from a CSV file and the recharge time series from a netCDF file.
You need to proved some additional information about the time step size, the 
length of the aquifer and the position of the measurement. The head and recharge
spectrum will be calculated and fitted with the analytical solution from Liang 
and Zhang et al. (2013) to finally obtain the aquifer parameters T, S and tc.
"""

###############################################################################
# Import the required modules
import numpy as np
import matplotlib.pyplot as plt
from aquipy.head import Head

###############################################################################
# Initialize the Head class with the project directory and an ID
project_dir = "../data/netcdf"
head1 = Head(project_dir, id="ex4")

###############################################################################
# Provide a time step size in seconds.
time_step_size = 86400
head1.time_step_size = time_step_size

###############################################################################
# Load a head time series from a CSV file.
# Specify the filename and the column of the time series you want to load.
# By default, the column name of the time information is set to "time" and the
# timeformat is set to "%Y-%m-%d". You can scale the values of the time series
# with the argument "scaler" which is set to 1 by default.
head1.load_head_ts(
    fname="gw_heads.csv",
    cname="gw_head_A",
    time_step_size=time_step_size,
    cname_time="time",
    timeformat="%Y-%m-%d",
    scaler=1,
)

###############################################################################
# Load the recharge time series from a netCDF file.
# Provide the netCDF file name, the name of the variable, the name of the
# x-and y-coordinates and the name of the time variable.
fname_recharge = "mHM_recharge_Main_basin_1955-2019_daily_box_12_12.1_73_73.1.nc"
varstring = "recharge"
xstring = "easting"
ystring = "northing"
timestring = "time"
# In order to pick the recharge time series from the closest cell to the position
# of the groundwater observation well, provide it's x-and y-values:
head1.location = (4388000.0, 5538000.0)
# Extract the time series
# If you set an additional argument "kernel" to an integer value, time series
# from multiple cells will be extracted and averaged for that kernel. The kernel
# is defined from a center cell which is closest to the given coordinates. Then
# surrounding cells will be taken based on the kernel size. Read the docstring
# of function EXTRACT_TIMESERIES_KERNEL for further info.
head1.load_recharge_ts_nc(
    fname_recharge, varstring, xstring, ystring, timestring, scaler=(0.001 / 86400)
)

###############################################################################
# It might happen that your time series have gaps and/or different begin, end
# and intervals. In order to equalize the time series, i.e. bring them on the
# same period and interval you should call the following:
head1.prepare_time_series()

###############################################################################
# Provide the aquifer length and the position of the observation.
# 0 = water divide
# aquifer_length = river
head1.aquifer_length = 1000
head1.x = 500

###############################################################################
# Calculate the power spectrum of the head time series.
f_shh, shh = head1.calculate_head_spectrum()

###############################################################################
# Calculate the recharge spectrum.
f_sww, sww = head1.calculate_recharge_spectrum()

###############################################################################
# Fit the power spectrum of the head and recharge with the analytical solution
# from Liang et al. (2013)
f_shh_fit, shh_fit = head1.fit()

###############################################################################
# Print the results of the fit to the screen.
print("The Transmissivity is: {:.2e} m/s^-2".format(head1.T))
print("The Storativity is: {:.2e} [-]".format(head1.S))
print("The characteristic time is: {:.2f} days".format(head1.tc))

###############################################################################
# Plot the resulting spectra in a log-log plot.
# You can give a specific comment which will be included in the file name.
# Use savefig=True to save the figure in the project directory
head1.plot_spectra(comment="my_first_fit_4")
