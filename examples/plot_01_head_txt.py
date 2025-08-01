# -*- coding: utf-8 -*-
"""
Head: Load from TXT
-------------------

The :any:`Head` class can be used to load a head time series and a corresponding
recharge time series. You need to proved some additional information about the
time step size, the length of the aquifer and the position of the measurement.
The head and recharge spectrum will be calculated and fitted with the analytical
solution from Liang and Zhang et al. (2013) to finally obtain the aquifer
parameters T, S and tc.
"""

###############################################################################
# Import the required modules
import numpy as np
import matplotlib.pyplot as plt
from aquipy.head import Head

###############################################################################
# Initialize the Head class with the project directory and an ID
project_dir = "../data/example_output"
head1 = Head(project_dir, id="ex1")
head1.comment = "first_try"
head1.id = 123
head1.name = "billenbach"

###############################################################################
# Provide a time step size in seconds.
time_step_size = 86400
head1.time_step_size = time_step_size

###############################################################################
# Configure the input
# Load the head and recharge time series as 1D array of same size without time
# information and assign it to the head object.
head = np.loadtxt(
    "../data/ogs_models/1000_38.5802_1.00e-05_1.00e-06/head_ogs_obs_00500_mean.txt"
)
recharge = np.loadtxt(
    "../data/ogs_models/1000_38.5802_1.00e-05_1.00e-06/rfd_curve#1_y_values.txt"
)

head1.head = head
head1.recharge = recharge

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
head1.plot_spectra(comment="my_first_fit_1")
