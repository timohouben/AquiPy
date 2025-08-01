# -*- coding: utf-8 -*-
"""
Visualize the Results of a SpA Study for GW Heads
-------------------------------------------------

"""

###############################################################################
# Import the required modules
# ---------------------------
from aquipy.visualization import make_boxplots, make_shapes_from_results

###############################################################################
# Configuration
# -------------

# The path to the output directory:
output_path = "../data/example_output/plot_08/"

# The path to the results csv file summarizing the SpA results for multiple
# observation wells
path_to_results_csv = "../data/example_output/plot_08/spa_results1.csv"

# On which columns you want to investigate the results seperately.
# You will obtain a single plot for every unique value in the columns.
groups = ["facc_thresh", "which_fll"]

###############################################################################
# Create shapefiles from the results
# ----------------------------------
make_shapes_from_results(output_path, path_to_results_csv, groups)

###############################################################################
# Make Boxplots of T, S and tc
# ----------------------------
make_boxplots(output_path, path_to_results_csv)
