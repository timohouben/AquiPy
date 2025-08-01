# -*- coding: utf-8 -*-
"""
Head: Load from CSV
-------------------

The :any:`Head` class can be used to load a head time series and a corresponding
recharge time series from a CSV file. You need to proved some additional 
information about the time step size, the length of the aquifer and the position
of the measurement. The head and recharge spectrum will be calculated and fitted
with the analytical solution from Liang and Zhang et al. (2013) to finally 
obtain the aquifer parameters T, S and tc.
"""

###############################################################################
# Import the required modules
import numpy as np
import matplotlib.pyplot as plt
from aquipy.head import Head

###############################################################################
# Initialize the Head class with the project directory and an ID
project_dir = "../data/realistic"
head1 = Head(project_dir, id="ex3")

###############################################################################
# Provide a time step size in seconds.
time_step_size = 86400
head1.time_step_size = time_step_size

###############################################################################
# Load a head and a recharge time series from a CSV file.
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
# Load the recharge time series with a similar function. You don't need to
# provide a time step size. This will be taken from the head time series.
head1.load_recharge_ts("recharge.csv", "recharge", scaler=(0.001 / 86400))

###############################################################################
# It might happen that your time series have gaps and/or different begin, end
# and intervals. In order to equalize the time series, i.e. bring them on the
# same period and interval you can call the following:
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
# Save the harmonized series and resulting spectra of the current instance as
# txt files.
head1.export_series()

###############################################################################
# Print the results of the fit to the screen.
print("The Transmissivity is: {:.2e} m/s^-2".format(head1.T))
print("The Storativity is: {:.2e} [-]".format(head1.S))
print("The characteristic time is: {:.2f} days".format(head1.tc))

###############################################################################
# Plot the resulting spectra in a log-log plot.
# You can give a specific comment which will be included in the file name.
# Use savefig=True to save the figure in the project directory
head1.plot_spectra(comment="my_first_fit_3")
