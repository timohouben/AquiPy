# -*- coding: utf-8 -*-
"""
Main class for gw head time series and it's analysis.

.. currentmodule:: aquipy.baseflow

.. autosummary::
   Head
"""
from multiprocessing.dummy import Value
import numpy as np
import pandas as pd
import os
from scipy import signal
from datetime import datetime, timezone
from aquipy import fll
from aquipy.fll import calculate_fll, calculate_fll_dist
from aquipy.process import (
    power_spectrum,
    interpolate_timeseries,
    identify_numbers_from_string,
)
from aquipy.fit import shh_analytical_fit
from aquipy.anasol import shh_analytical
from aquipy.visualization import (
    plot_spectrum,
    make_boxplots,
    make_shapes_from_results,
    plot_timeseries_vis,
)
from aquipy.netcdf_helpers import extract_timeseries, extract_timeseries_kernel
from aquipy.misc import calc_tc
from aquipy.io import load_timeseries, save_csv_from_dict, save_1d_series
from aquipy.misc import r2_score, gof_binned_res_gam, gof_binned_res, BINS

class Head(object):
    """Main class for gw head time series and it's analysis.

    Longer class information....
    Longer class information....

    Attributes
    ----------
    head : :class:`list`
        The time series
    times : :class:`list`
        The time values corresponding to the gw head time series. Format TBD
    location : :class:`tuple`
        Location of the groundwater head measurement or well.
    crs_epsg : :class:`integer`
        EPSG code of coordinate reference system.
    """

    def __init__(self, project_dir, id=None):
        self.project_dir = os.path.abspath(project_dir)
        self.comment = datetime.now().strftime("%Y%m%d_%H%M%S")
        # self.output_dir = os.path.join(project_dir, "out_" + self.comment)
        self.output_dir = os.path.join(project_dir, "out")
        self.name = ""
        if id == None:
            self.id = datetime.now().strftime("%Y%m%d%H%M%S")
        else:
            self.id = str(id)
        self.head_ts = None
        self.head = None
        self.times = None
        self.time_step_size = None
        self.location = None
        self.location_out = None
        self.crs_epsg = None
        self.aquifer_length = None
        self.x = None
        self.recharge = None
        self.T = None
        self.S = None
        self.tc = None
        self.cov = None
        self.shh = None  # the power spectrum of the head time series
        self.f_shh = None  # the frequency of the power spectrum of the head time series
        self.shh_fit = None  # the power spectrum of the analytical solution
        self.f_shh_fit = None  # the frequency of the analytical spectrum
        self.sww = None  # the power spectrum of the recharge
        self.f_sww = None  # the frequency of the recharge spectrum
        self.r2 = None
        self.head_cname = None
        self.head_timeformat = None
        self.head_cname_time = None
        self.recharge_cname = None
        self.recharge_timeformat = None
        self.recharge_cname_time = None
        # geospatial datasets
        self.river_tiff = None
        self.dem_tiff = None
        self.flowacc_tiff = None
        self.flowdir_tiff = None
        self.flowdir_smoothed_tiff = None
        self.facc_thresh = None
        self.whichfll = "direct"
        # convergence criterion for spectral analysis
        self.convergence = 0.01
        # output files
        self.pspa_results = None
        self.recharge_kernel = None
        self.res_means = []
        self.error = None
        self.bins = None
        self.smooth_fldir = None

    def set_comment(self, string):
        self.comment = str(string.replace(" ", "_"))
        print("! - Comment was set to '" + self.comment + "'")

    def calculate_head_spectrum(self, method="scipyffthalf"):
        """Calculate the power spectrum for the head time series."""
        self.f_shh, self.shh = power_spectrum(
            self.head, self.time_step_size, method=method
        )
        return self.f_shh, self.shh

    def calculate_recharge_spectrum(self, method="scipyffthalf"):
        """Calculate the power spectrum for the recharge time series."""
        if self.recharge.any() != None:
            self.f_sww, self.sww = power_spectrum(
                self.recharge, self.time_step_size, method=method
            )
        else:
            print("You need to assign a recharge time series first.")
        return self.f_sww, self.sww

    def fit(self, usegam=False, bins=None, frange=None):
        """Fit the head spectrum with an analytical solution."""
       
        if bins == None:
            self.bins = BINS
        else:
            self.bins = bins

        # fit spectrum only for certain frequency range
        if frange is not None:
            print('! - Fitting spectrum for frequency range {} - {}'.format(frange[0], frange[1]))
            self.frange = frange
            shh_temp = self.shh.copy()
            sww_temp = self.sww.copy()
            f_shh_temp = self.f_shh.copy()

            mask = np.where((self.f_shh >= frange[0]) & (self.f_shh <= frange[1]))
            self.f_shh = self.f_shh[mask]
            self.shh = self.shh[mask]
            self.sww = self.sww[mask]


        if not os.path.exists(self.output_dir):
            os.makedirs(self.output_dir)

        print(f"! - Fitting {self.id}")

        if self.x == self.aquifer_length:
            print("* - Aquifer length is equal to the position of the GW well.\n"
                  "    Which would mean that the well is exactly on the river.\n"
                  "    This is not reasonable. Aborting."
                  )
            self.error = "x must not be equal to L"
            self.T == np.nan
            self.S == np.nan
            self.cov == np.nan
        else:
            # check if power spectra have been calculated and fit
            if self.shh.any() != None or self.sww.any() != None:
                popt, pcov = shh_analytical_fit(
                    self.sww,
                    self.shh,
                    self.f_shh,
                    self.x,
                    self.aquifer_length,
                    convergence=self.convergence,
                )
                self.T = abs(popt[1])
                self.S = abs(popt[0])
                self.cov = identify_numbers_from_string(pcov)

                # get full range of spectrum back
                if frange is not None:
                    self.shh = shh_temp.copy()
                    self.sww = sww_temp.copy()
                    self.f_shh = f_shh_temp.copy()


                self.shh_fit = shh_analytical(
                    (self.f_shh, self.sww),
                    self.S,
                    self.T,
                    self.x,
                    self.aquifer_length,
                    convergence=self.convergence,
                )
                self.f_shh_fit = self.f_shh
            else:
                print(
                    "Calculate the power spectrum of the head and recharge time series first."
                )

            # calculate tc form T and S
            self.set_tc()

            # calculate r2 values for fit of shh and shh_fit
            self.r2 = r2_score(self.shh, self.shh_fit)

            gof_plots_dir = os.path.join(self.output_dir, "gof_plots")
            os.makedirs(gof_plots_dir, exist_ok=True)

            if usegam == True:
                # calculate the means of residuals as measure of goodness of fit
                (
                    self.res_means,
                    self.gam_raw,
                    self.gam_fit,
                    self.gam_res,
                ) = gof_binned_res_gam(
                    self.id, self.shh, self.shh_fit, self.f_shh, gof_plots_dir, bins=bins
                )
            elif usegam == False:
                self.res_means = gof_binned_res(
                    self.id, self.shh, self.shh_fit, self.f_shh, gof_plots_dir, bins=bins
                )

        print(f"! - Obtained the following values: T={self.T}, S={self.S}, tc={self.tc}")
        # save the attributes of the current instance in a csv
        self.save_attributes()

        return self.f_shh_fit, self.shh_fit

    def save_attributes(self):
        """
        Saves the attribute values of the current instance in a csv file.
        """
        os.makedirs(self.output_dir, exist_ok=True)


        if isinstance(self.location, (tuple, list)):
            locx = self.location[0]
            locy = self.location[1]
        else:
            locx = None
            locy = None

        if isinstance(self.location_out, (tuple, list)):
            locx_o = self.location_out[0]
            locy_o = self.location_out[1]
        else:
            locx_o = None
            locy_o = None

        try:
            cov1 = self.cov[0]
            cov2 = self.cov[1]
            cov3 = self.cov[2]
            cov4 = self.cov[3]
        except:
            cov1 = cov2 = cov3 = cov4 = None

        attributes = {
            "project_dir": self.project_dir,
            "id": self.id,
            "name": self.name,
            "comment": self.comment,
            "time_step_size": self.time_step_size,
            "location_gwm_x": locx,
            "location_gwm_y": locy,
            "location_recharge_x": locx_o,
            "location_recharge_y": locy_o,
            "crs": self.crs_epsg,
            "aquifer_length": self.aquifer_length,
            "x": self.x,
            "T": self.T,
            "S": self.S,
            "tc": self.tc,
            "cov1": cov1,
            "cov2": cov2,
            "cov3": cov3,
            "cov4": cov4,
            "facc_thresh": self.facc_thresh,
            "which_fll": self.whichfll,
            "r2": self.r2,
            "error": self.error,
            "recharge_kernel": self.recharge_kernel,
            "smooth_fldir": self.smooth_fldir,
        }

        # create residual means starting with 1 for frequency ranges between
        # provided bins in self.bin or BINS from misc
        for i in range(len(self.bins) - 1):
            try:
                attributes.update({"res_mean" + str(i + 1): self.res_means[i]})
            except (TypeError, IndexError): 
                attributes.update({"res_mean" + str(i + 1): np.nan})

        # save the fitting results, spectra and time series in a file
        self.spa_results = os.path.join(self.output_dir, "spa_results.csv")
        save_csv_from_dict(self.spa_results, attributes)

    def export_series(self, directory=None, generate_times=False):
        """
        Export all series and spectra form the current instance to files in the
        output folder of the current project directory if no directory is set.
        The self.comment will be integreated in the file name.

        Paremeters
        ----------

        directory : :class:`str`, default: self.output_dir
            Directory to store the files in.
        generate_times : :class:`bool``, default: False
            If True then times from time_step_size and number of entries from
            head will be generated and exported to a file. Will overwrite the
            self.times.

        Yields
        ------
        a file with a 1D series for the following attributes:

        self.shh
        self.f_shh
        self.shh_fi
        self.f_shh_fit
        self.sww
        self.f_sww
        self.head
        self.recharge
        self.times

        """

        if generate_times == True:
            self.times = np.linspace(
                0,
                (len(self.head) - 1) * self.time_step_size,
                len(self.head),
                endpoint=True,
            )

        series = {
            "shh": self.shh,
            "f_shh": self.f_shh,
            "shh_fit": self.shh_fit,
            "f_shh_fit": self.f_shh_fit,
            "sww": self.sww,
            "f_sww": self.f_sww,
            "head": self.head,
            "recharge": self.recharge,
            "times": self.times,
        }

        if series["head"] is None or series["recharge"] is None:
            raise ValueError(
                "* - No head or recharge series have been assigned. Abortion."
            )

        series_dir = os.path.join(self.output_dir, "series_spectra")
        os.makedirs(series_dir, exist_ok=True)

        if directory is None:
            directory = series_dir

        for key in series.keys():
            try:
                print("! - Exporting " + str(key) + " series to", directory)
                if self.facc_thresh is not None:
                    save_1d_series(
                        os.path.join(
                            directory,
                            "_".join(
                                [
                                    str(self.id),
                                    key,
                                    str(self.comment),
                                    str(self.facc_thresh),
                                    self.whichfll,
                                    "series.txt",
                                ]
                            ),
                        ),
                        series[key],
                    )
                else:
                    save_1d_series(
                        os.path.join(
                            directory,
                            "_".join(
                                [str(self.id), key, str(self.comment), "series.txt"]
                            ),
                        ),
                        series[key],
                    )
            except Exception as e:
                print("* - Exporting of", key, "failed")
                print("* -", e)
                pass

    def set_tc(self, which="liang2013"):
        self.tc = calc_tc(self.aquifer_length, self.S, self.T, which=which)

    def plot_spectra(
        self, comment=None, ext=".png", name=None, showplot=False, savefig=False
    ):
        """plot the spectra"""

        if comment == None:
            comment = self.comment

        if name == None:
            name = self.id
        
        try: 
           if self.shh_fit is None:
               self.shh_fit = np.full(np.shape(self.shh), np.nan)
        except ValueError:
            pass

        data = np.vstack((self.shh, self.shh_fit))
        # convert to days
        frequency = self.f_shh * 86400
        labels = ["Shh", "Shh fit"]
        # lims = [(1e-8,1e-4),(1e0,1e5)]
        linestyle = ["-", " "]
        marker = [" ", "*"]
        grid = "both"
        unit = "[1/days]"
        heading = None
        if self.T is not None and self.S is not None: 
            figtxt = "S = {:.2e}, T = {:.2e}, tc = {:.2f}".format(self.S, self.T, self.tc)
        else:
            figtxt = "S = None, T = None, tc = None"
        ext = ext

        if self.project_dir == None:
            print(
                "Please specify a project directory first.\n Use `Head.project_dir = /some/path/to/project/dir` "
            )

        if any(ele == None for ele in [self.T, self.S, self.tc]):
            print("You need to run the fit first.\n Use `Head.fit()`.")

        spectra_plots_dir = os.path.join(self.output_dir, "spectra_plots")
        os.makedirs(spectra_plots_dir, exist_ok=True)

        plot_spectrum(
            data,
            frequency,
            name=name,
            labels=labels,
            path=spectra_plots_dir,
            savefig=savefig,
            lims=None,
            linestyle=linestyle,
            marker=marker,
            # markersize=None,
            grid=grid,
            unit=unit,
            heading=heading,
            figtxt=figtxt,
            comment=comment,
            r2=self.r2,
            ext=ext,
            showplot=showplot,
        )

    def plot_timeseries(
        self,
        which_ts=["head", "recharge"],
        processed=False,
        x_lim=None,
        comment=None,
        ext=".png",
        name=None,
        showplot=False,
    ):

        if comment == None:
            comment = self.comment

        if name == None:
            name = self.id

        ts_for_plot = None

        if processed is True:
            start = datetime.strptime(x_lim[0], format=self.head_timeformat)
            end = datetime.strptime(x_lim[1], format=self.head_timeformat)
            delta = end - start
            ts_for_plot = int(delta / self.time_step_size) + 1
        else:
            ts_for_plot = self.time_step_size

        if which_ts == "head":
            data = self.head

        elif which_ts == "recharge":
            data = self.recharge
        else:
            data = np.vstack((self.head, self.recharge))

        series_plots_dir = os.path.join(self.output_dir, "series_plots")
        os.makedirs(series_plots_dir, exist_ok=True)

        plot_timeseries_vis(
            data,
            ts_for_plot,
            labels=which_ts,
            comment=comment,
            ext=ext,
            name=name,
            showplot=showplot,
            grid="both",
            path=series_plots_dir,
        )

    def load_head_ts(
        self,
        fname,
        cname,
        time_step_size,
        cname_time="time",
        timeformat="%Y-%m-%d",
        scaler=1,
    ):
        """Load gw head time series"""
        self.head_cname = cname
        self.head_timeformat = timeformat
        self.head_cname_time = cname_time
        self.time_step_size = time_step_size
        self.head_ts = load_timeseries(
            self.project_dir, fname, cname, cname_time, timeformat, scaler
        )

        self.head = self.head_ts[self.head_cname].values

    def load_recharge_ts_nc(
        self,
        fname,
        varstring="recharge",
        xstring="easting",
        ystring="northing",
        timestring="time",
        scaler=1,
        kernel=None,
        no_data_value=-9999,
    ):
        """Load a recharge time series from a netCDF file."""
        os.makedirs(self.output_dir, exist_ok=True)

        if self.location == None:
            raise ValueError(
                "Please specify the location of the GW measurement first with self.location=('VALUEOFXSTRING', 'VALUEOFYSTRING')"
            )
        else:
            if kernel == None or kernel == 0:
                self.recharge_ts, (self.location_out) = extract_timeseries(
                    self.project_dir,
                    fname,
                    self.location[0],
                    self.location[1],
                    varstring,
                    xstring,
                    ystring,
                    timestring,
                    scaler,
                    output_dir=self.output_dir,
                    wellid=self.id,
                    no_data_value=no_data_value,
                )
                self.recharge_kernel = kernel
            elif kernel > 1:
                self.recharge_ts, (self.location_out) = extract_timeseries_kernel(
                    self.project_dir,
                    fname,
                    self.location[0],
                    self.location[1],
                    varstring,
                    xstring,
                    ystring,
                    timestring,
                    kernel,
                    scaler,
                    output_dir=self.output_dir,
                    wellid=self.id,
                    save_data=False,
                    no_data_value=no_data_value,
                )
                self.recharge_kernel = kernel

            else:
                raise ValueError("* - Specified kernel for recharge invalid:", kernel)
        self.recharge_cname = varstring
        self.recharge = self.recharge_ts[self.recharge_cname].values
        self.recharge_cname_time = timestring

    def load_recharge_ts(
        self, fname, cname, cname_time="time", timeformat="%Y-%m-%d", scaler=1
    ):
        """Load recharge time series from a CSV file."""
        self.recharge_cname = cname
        self.recharge_cname_time = cname_time
        self.recharge_timeformat = timeformat
        self.recharge_ts = load_timeseries(
            self.project_dir, fname, cname, cname_time, timeformat, scaler
        )

        self.recharge = self.recharge_ts[self.recharge_cname].values
        pass

    def prepare_time_series(
        self, detrend=False, start=None, end=None, method="quadratic"
    ):
        """
        Interpolate and harmonize the time series as preparation for SpA.

        Parameters
        ----------

        detrend : :class:`bool`, default: False
            If 'head' only head time series is detrended,
            if 'recharge' only recharge time series is detrended,
            if 'both' both time series are detrended.
            else: time series are taken as is.

        """

        self.head_ts = interpolate_timeseries(
            timeseries_df=self.head_ts,
            cname=self.head_cname,
            cname_time="time",
            interval=self.time_step_size,
            timeformat=self.head_timeformat,
            start=start,
            end=end,
            method=method,
        )
        self.head = self.head_ts[self.head_cname].values
        self.recharge_ts = interpolate_timeseries(
            timeseries_df=self.recharge_ts,
            cname=self.recharge_cname,
            cname_time="time",
            interval=self.time_step_size,
            timeformat=self.recharge_timeformat,
            start=start,
            end=end,
            method=method,
        )
        self.recharge = self.recharge_ts[self.recharge_cname].values

        self.head_ts.dropna(inplace=True)
        self.recharge_ts.dropna(inplace=True)

        # normalizes the dates if the time step is equal to 1 day
        if self.time_step_size == 86400:
            self.recharge_ts[self.recharge_cname_time] = pd.DatetimeIndex(
                self.recharge_ts[self.recharge_cname_time]
            ).normalize()
            self.head_ts[self.head_cname_time] = pd.DatetimeIndex(
                self.head_ts[self.head_cname_time]
            ).normalize()

        # combine recharge and head
        if self.head_cname_time == self.recharge_cname_time:
            ts_joined = pd.merge(
                self.head_ts, self.recharge_ts, how="inner", on=self.head_cname_time
            )
            self.head = ts_joined[self.head_cname].values
            self.recharge = ts_joined[self.recharge_cname].values
        else:
            print("recharge_cname_time != head_cname_time")
            print(self.recharge_cname_time, " != ", self.head_cname_time)

        # convert times to unix times
        self.times = [
            i.replace(tzinfo=timezone.utc).timestamp()
            for i in ts_joined[self.head_cname_time]
        ]

        # detrend head and or recharge time series
        if detrend == "both":
            self.recharge = signal.detrend(self.recharge)
            self.head = signal.detrend(self.head)
        elif detrend == "recharge":
            self.recharge = signal.detrend(self.recharge)
        elif detrend == "head":
            self.head = signal.detrend(self.head)

        print("! - Preparation of time series finished.")

    def calculate_recharge():
        """Calculate the recharge based on the flow path of the water particle"""
        pass

    def calculate_aquifer_properties():
        """Calculates hydraulic conductivity and specific storage from T and S
        with the aquifer thickness b."""
        pass

    ### just an example for setter and getter, will be improved
    def set_aquifer_length(self, aquifer_length):
        self.aquifer_length = aquifer_length

    def get_aquifer_length(self, aquifer_length):
        return self.aquifer_length

    def get_fll(
        self,
        which="direct",
        smooth_fldir=None,
        savefig=True,
        layers=["dem", "river"],
        no_data_value=None,
        zoom=20,
        return_path=False,
    ):
        """Calculates the Flow Line Length (FLL) of the curent observation
        point.

        Sets the self.aquifer_length and the self.x of this object."""

        print("! - Calculating flow line length...")

        if not all([self.dem_tiff, self.river_tiff]):
            print("* - Please provide the path to a DGM and a river raster file.")
        if not all([self.river_tiff]):
            print(
                "! - No river raster file has been provided. Calculating river via flow accumulation of DEM."
            )
            if self.facc_thresh is None:
                raise ValueError(
                    "* - Use Head.facc_threshold to set a value for the flow accumulation threshold."
                )
            else:
                print(
                    "! - Flow accumulation threshold has been set to", self.facc_thresh
                )

        fll_dir = os.path.join(self.output_dir, "fll")

        self.smooth_fldir = smooth_fldir
        # if not os.path.exists(fll_dir):
        os.makedirs(fll_dir, exist_ok=True)

        dist_up, dist_down, arc_length_up, arc_length_down = calculate_fll(
            self.location,
            self.dem_tiff,
            fll_dir,
            smooth_fldir=smooth_fldir,
            savefig=savefig,
            layers=layers,
            id=self.id,
            river_tiff=self.river_tiff,
            facc_thresh=self.facc_thresh,
            no_data_value=no_data_value,
            zoom=zoom,
            return_path=False,
        )


        if which == "direct":
            self.aquifer_length = dist_up + dist_down
            self.x = dist_up
        elif which == "arc":
            self.aquifer_length = arc_length_up + arc_length_down
            self.x = arc_length_up
        else:

            print("Argument 'which' can only take 'direct' or 'arc'.")

        print("! - FLL were calculated successfully.")
        print("! - Aquifer length L was set to", str(self.aquifer_length))
        print("! - Position x length was set to", str(self.x))

        self.whichfll = which

    def visualize_spa_results(self, pspa_results=None):
        """
        Visualize the spectral analysis results in diverse plots.
        """
        if pspa_results == None:
            pspa_results == self.pspa_results

        vis_dir = os.path.join(self.output_dir, "vis")

        if not os.path.exists(vis_dir):
            os.mkdir(vis_dir)

        make_boxplots(vis_dir, pspa_results)

        groups = ["facc_thresh", "which_fll"]
        make_shapes_from_results(vis_dir, pspa_results, groups)

    def get_fll_dist():
        """
        Get a distribution of flow line lengths for the upstream catchment.
        """

        calculate_fll_dist()
        pass
