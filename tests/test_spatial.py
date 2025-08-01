# -*- coding: utf-8 -*-
import unittest
import os
from aquipy.spatial import get_faults_per_catchments


class TestGetFaultsPerCatchments(unittest.TestCase):
    # Test multiple results files
    def test_get_faults_per_catchments(self):
        output_dir = os.path.abspath("data/faults4catchments")
        p_catchments = os.path.join(output_dir, "All_catchments_25832_subset.shp")
        p_faults = os.path.join(output_dir, "hk100_st_25832_clip.shp")
        main_fault_dirs, fault_lengths = get_faults_per_catchments(
            p_faults, p_catchments, output_dir, savefeatures=False
        )
        fault_lengths = [int(i) for i in fault_lengths]
        main_fault_dirs_compare = [133, 76, 142, 141, 138]
        fault_lengths_compare = [5967, 360, 13400, 4484, 9912]
        self.assertListEqual(main_fault_dirs, main_fault_dirs_compare)
        self.assertListEqual(fault_lengths, fault_lengths_compare)


if __name__ == "__main__":
    unittest.main()
