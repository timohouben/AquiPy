# -*- coding: utf-8 -*-
"""
How to use the BaseFlow class
-----------------------------

The :any:`Baseflow` class can be used to load a discharge time series and a corresponding
recharge time series. You need to proved some additional information about the
time step size.
The baseflow is calculated with four filters:
    1. UKHI from Piggott, A. R., Moin, S., & Southam, C. (2005) (doi:10.1623/hysj.2005.50.5.911)
    2. LyneHollick from Nathan, R. J., & McMahon, T. A. (1990) (doi:10.1016/0022-1694(90)90233-N)
    3. Chapman form Chapman (1991) (doi:10.1029/91WR01007)
    4. Eckhardt from Eckhardt (2008) (doi: 10.1016/j.jhydrol.2008.01.005)
The head and recharge spectrum will be calculated and fitted with the analytical
solution from Gelhar, L. W. (1974) (doi:10.1029/WR010i003p00539) to finally obtain the aquifer
characteristic time tc.
"""

###############################################################################
# Import the required modules
# ---------------------------
from aquipy.baseflow import BaseFlow
import matplotlib.pyplot as plt
import numpy as np


###############################################################################
# Configure the input
# -------------------
# Load the head and recharge time series as 1D array of same size.
time_series = np.loadtxt("../data/discharge/dataseries.txt")
recharge = np.loadtxt("../data/discharge/recharge.txt")

###############################################################################
# Provide a time step size in days
time_step_size = 1

###############################################################################
# Initialize the Head class with the head time series and the time step size
bf = BaseFlow(time_series, recharge=recharge, time_step_size=time_step_size)

###############################################################################
# Plot the discharge series with the 4 filters
plt.figure()
plt.plot(time_series, label="Discharge series")
for filt in ["UKHI", "LyneHollick", "Chapman", "Eckhardt"]:
    plt.plot(bf.filter_baseflow(filt), label=filt)
plt.xlim(1500, 2365)
plt.xlabel("Time [d]")
plt.ylabel("Q [m$^3$/s]")
plt.legend()

###############################################################################
# Plot the spectra of recharge and the 4 filters
plt.figure()
f_rr, srr = bf.calculate_recharge_spectrum()
plt.loglog(f_rr, srr, "k", label="Recharge")
for filt in ["UKHI", "LyneHollick", "Chapman", "Eckhardt"]:
    f_qq, sqq = bf.calculate_bf_spectrum(filt)
    plt.loglog(f_qq, sqq, label=filt)
plt.xlabel("$\omega$ [1/d]")
plt.ylabel("PSD")
plt.legend()

###############################################################################
# Calculate the characteristic time by fitting the spectrum and print the results
tc_dict = {}
for filt in ["UKHI", "LyneHollick", "Chapman", "Eckhardt"]:
    tc_dict[filt] = {}
    for sol in ["LR", "Dupuit"]:
        tc_dict[filt][sol] = bf.t_c_fit(filt, sol)
        # Print the results to the screen.
        print(
            "For the {} filter and the {} an. sol., the fitted t_c is {:.1f} d.".format(
                filt, sol, tc_dict[filt][sol]
            )
        )

###############################################################################
# Plot of fitted spectrum
for filt in ["UKHI", "LyneHollick", "Chapman", "Eckhardt"]:
    bf.fit_plot(filt)
