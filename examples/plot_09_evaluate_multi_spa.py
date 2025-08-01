# -*- coding: utf-8 -*-
"""
Evaluate the results from a single or from multiple SpA Studies
---------------------------------------------------------------

"""

###############################################################################
# Import the required modules
# ---------------------------
from aquipy.analysis import calculate_statistics
from aquipy.visualization import make_scatter_map

###############################################################################
# Configuration
# -------------

# The path to the output directory:
output_dir = "../data/example_output/plot_09/"

# The path to a single CSV results file from SpA or a list with multiple paths
# to evaluate all runs together.
path_to_results = [
    "../data/spa_results/spa_results1.csv",
    "../data/spa_results/spa_results2.csv",
]

# provide a list with varibles which shall be investigated
variables = ["T", "S", "tc", "aquifer_length", "x", "r2"]  # Default set

# Optionally subset the data based on a certain column and its value.
# Default: None
# subset = ("facc_thresh", 1000)

###############################################################################
# Calculate statistics for each variables at every location
# ---------------------------------------------------------
calculate_statistics(path_to_results, output_dir, comment="eval", subset=None)

###############################################################################
# Make a scatter map to visualize the results of the statistical analysis
# -----------------------------------------------------------------------
# Configuration
csvpath = "../data/example_output/plot_09/spa_statisticseval.csv"
var = "T_min"
x_name = "location_gwm_x"
y_name = "location_gwm_y"
xlims = (9, 13.5)
ylims = (47, 51)
# log data or not
log = False
cbarlabel = "T min"
cbarlims = (1e-9, 1e-1)
# Make scatter map
make_scatter_map(
    csvpath,
    output_dir,
    x_name=x_name,
    y_name=y_name,
    variable=var,
    cbarlims=cbarlims,
    cbarlabel="",
    log=False,
    cmap="Reds",
)
