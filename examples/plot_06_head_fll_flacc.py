# -*- coding: utf-8 -*-
"""
Head: Calculate the Flow Line Length (FLL) based on calculated flow accumulation
--------------------------------------------------------------------------------

The :any:`Head` class can be used to load a head time series and a corresponding
recharge time series. The aquifer length L and the position x of the groundwater
observation well along the transect can be determined automatically based on 
a DEM and a raster data set with the river. First, the DEM will be processed
(sinks will be filled and flats will be resolved, http://mattbartos.com/pysheds/)
and the flow direction is calculated. The flow direction will be the basis for
further tracing the path of the water. If no river raster is provided, the 
flowdir will be used to calculate the flow accumulation. The provided threshold
for the flow accumulation will be used to exract the river network which is then
used to stop the path tracking.

Requirements:
-------------
- A DEM raster as GEOTIFF.
"""

###############################################################################
# Import the required modules
from aquipy.head import Head

###############################################################################
# Initialize the Head class with the project directory and an ID
project_dir = "../data/spaital"
head1 = Head(project_dir, id="ex6")

###############################################################################
# Provide the path to the input rasters.
head1.dem_tiff = "../data/spaital/srtm_final_test.tiff"

###############################################################################
# Provide the location of the observation point (x, y)
head1.location = (640747, 5513395)

###############################################################################
# Set the flow accumulation threshold
head1.facc_thresh = 500

###############################################################################
# Run the FLL algorithm with the 'direct' or 'arc' keyword to assign the length
# of the direct connection from starting to enpoint to the aquifer parameters L and
# x or take the arc length instead.
# Set savefig = True to save a figure and don't show it right now.
head1.get_fll(which="direct", savefig=False, layers=["dem", "river"])

###############################################################################
# Set another threshold and display the flow direction instead of the dem.
head1.facc_thresh = 100
head1.get_fll(which="direct", savefig=False, layers=["flowdir", "river"])

###############################################################################
# Use the smooth_fldir keyword to smooth the
# flow direction. Specify an integer number greater than 0 as the filter level.
# 1 will consider all 8 cells surrounding a center cell, 2 will consider the
# first 8 cells and the following 12 cells surrounding the first 8, and so on...
# Use a smoothed flow direction of level 1
head1.get_fll(
    which="direct", smooth_fldir=2, savefig=False, layers=["flowdir", "river"]
)
