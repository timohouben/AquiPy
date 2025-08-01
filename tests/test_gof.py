# -*- coding: utf-8 -*-
# script to test the gof with and without gam
from aquipy.head import Head
from aquipy.baseflow import BaseFlow
import numpy as np

head1 = Head("../data/realistic", id="test2")
head1.aquifer_length = 3000
head1.x = 2500
time_step_size = 86400

head1.load_head_ts("gw_heads.csv", "gw_head_A", time_step_size)
head1.load_recharge_ts("recharge.csv", "recharge", scaler=(0.001 / 86400))
head1.prepare_time_series()
head1.calculate_head_spectrum()
head1.calculate_recharge_spectrum()

head1.fit(usegam=True, bins=[1e-9, 1e-8, 4e-8, 2e-7, 5e-7, 1e-6, 6e-6])
head1.res_means
# first bin empty
head1.fit(usegam=True, bins=[1e-10, 1e-9, 4e-8, 2e-7, 5e-7, 1e-6, 6e-6])
head1.res_means
# last bin empty
head1.fit(usegam=False, bins=[1e-9, 1e-8, 4e-8, 2e-7, 5e-7, 9e-6, 6e-5])
head1.res_means

head1.fit(usegam=False, bins=[1e-9, 1e-8, 4e-8, 2e-7, 5e-7, 9e-6])
head1.res_means


head1.fit(usegam=True, bins=[1e-9, 1e-8, 1e-6, 6e-6])


head1.fit(usegam=True, bins=[1e-8, 4e-8, 2e-7, 5e-7, 9e-6])
head1.res_means
head1.save_attributes()
head1.fit(usegam=True, bins=[1e-8, 4e-8, 2e-7, 5e-7])
head1.res_means
head1.save_attributes()


head1.fit(usegam=False, bins=[1e-8, 2e-7, 5e-6])
head1.res_means
head1.save_attributes()


head1.export_series()
head1.save_attributes()
