# -*- coding: utf-8 -*-
import unittest
from aquipy.analysis import calculate_statistics
import pandas as pd
import os


class TestCalculateStatistics(unittest.TestCase):
    # Test multiple results files
    def test_calculate_statistics_multi(self):
        output_dir = os.path.abspath("data/spa_results")
        print(output_dir)
        path_to_results = [
            os.path.join(output_dir, "spa_results1.csv"),
            os.path.join(output_dir, "spa_results2.csv"),
        ]
        comment = "_test_multi"
        calculate_statistics(path_to_results, output_dir, comment)
        stats_df_test = pd.read_csv(
            os.path.join(output_dir, "spa_statistics" + str(comment) + ".csv")
        )
        stats_df_test_comp = pd.read_csv(
            os.path.join(output_dir, "spa_statistics_test_multi_compare.csv")
        )
        self.assertTrue(stats_df_test.equals(stats_df_test_comp))

    # Test single results files
    def test_calculate_statistics_single(self):
        output_dir = os.path.abspath("data/spa_results")
        print(output_dir)
        path_to_results = os.path.join(output_dir, "spa_results1.csv")
        comment = "_test_single"
        calculate_statistics(path_to_results, output_dir, comment)
        stats_df_test = pd.read_csv(
            os.path.join(output_dir, "spa_statistics" + str(comment) + ".csv")
        )
        stats_df_test_comp = pd.read_csv(
            os.path.join(output_dir, "spa_statistics_test_single_compare.csv")
        )
        self.assertTrue(stats_df_test.equals(stats_df_test_comp))


if __name__ == "__main__":
    unittest.main()
