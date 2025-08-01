# -*- coding: utf-8 -*-
"""
Head: Calculate the Flow Line Length (FLL)
------------------------------------------

The :any:`Head` class can be used to load a head time series and a corresponding
recharge time series. The aquifer length L and the position x of the groundwater
observation well along the transect can be determined automatically based on 
a DEM and a raster data set containing the river. First, the DEM will be processed
(sinks will be filled and flats will be resolved, http://mattbartos.com/pysheds/)
and the flow direction is calculated. The flow direction will be the basis for
further tracing the path of the water. 

Requirements:
-------------
- The rasters from the DEM and the river have to be aligned and have same extend.
- Both rasters should be provided as GEOTIFF.
- The river raster should contain any number greater than 0 in river cells. All other cells should contain values < 0.
"""

###############################################################################
# Import the required modules
from aquipy.head import Head

###############################################################################
# Initialize the Head class with the project directory and an ID
project_dir = "../data/spaital"
head1 = Head(project_dir, id="ex5")

###############################################################################
# Provide the path to the input rasters.
head1.dem_tiff = "../data/spaital/srtm_final_test.tiff"
head1.river_tiff = "../data/spaital/river_final_test.tiff"

###############################################################################
# Provide the location of the observation point (x, y)
head1.location = (640747, 5513395)

###############################################################################
# Run the FLL algorithm with the 'direct' or 'arc' keyword to assign the length
# of the direct connection from starting to enpoint to the aquifer parameters L and
# x or take the arc length instead.
# Set savefig = True to save a figure and don't show it right now.
head1.get_fll(which="direct", smooth_fldir=None, savefig=False)

###############################################################################
# Use the smooth_fldir keyword to smooth the
# flow direction. Specify an integer number greater than 0 as the filter level.
# 1 will consider all 8 cells surrounding a center cell, 2 will consider the
# first 8 cells and the following 12 cells surrounding the first 8, and so on...
# Use a smoothed flow direction of level 1
head1.get_fll(which="direct", smooth_fldir=1, savefig=False, layers=["flowdir"])

###############################################################################
# Use a smoothed flow direction of level 2
# Include 'river' in the layers to display the river and show the 'dem'.
head1.get_fll(which="direct", smooth_fldir=2, savefig=False, layers=["dem", "river"])

###############################################################################
# Use a smoothed flow direction of level 3
# Instead of 'dem' take 'flowdir' to display the flow direction.
head1.get_fll(
    which="direct", smooth_fldir=3, savefig=False, layers=["flowdir", "river"]
)

###############################################################################
# Use a smoothed flow direction of level 4
# Visualize the 'flowdir', rhe 'river' and the 'contour' of the dem.
head1.get_fll(
    which="direct",
    smooth_fldir=4,
    savefig=False,
    layers=["flowdir", "river", "contour"],
)
