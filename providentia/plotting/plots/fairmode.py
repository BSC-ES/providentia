""" Data shared by the FAIRMODE plots (statsummary and target) """
import sys

import numpy as np
import pandas as pd

from ...auxiliar import get_conversion_factor
from ...calculate import Stats
from ...statistics import calculate_statistic
from ..plotting import fairmode_settings


class FairmodePlot:
    """Data shared by the FAIRMODE plots; FairmodeStatsummaryPlot and FairmodeTargetPlot inherit it"""

    def __init__(self, plotting):
        """
        Initialise the FairmodePlot instance.

        Parameters
        ----------
        plotting : object
            The plotting instance (PlottingMatplotlib) that holds this object,
            with the read and canvas instances and the plot element tracking.
        """

        self.plotting = plotting

    def get_settings(self, speci):
        """
        Gets the FAIRMODE settings of a species (settings/fairmode.yaml), with the
        reference value and the exceedance threshold converted to the units of the data.

        Parameters
        ----------
        speci : str
            Species (e.g. sconco3).

        Returns
        -------
        dict
            Settings by name: u_95r_RV, RV, alpha, beta, coverage, exc_threshold,
            percentile and units (those of the settings file); None for a setting
            the species does not have.
        """

        settings = {
            key: fairmode_settings[speci].get(key)
            for key in [
                "u_95r_RV",
                "RV",
                "alpha",
                "beta",
                "coverage",
                "exc_threshold",
                "percentile",
                "units",
            ]
        }

        # get RV and exceedance threshold per units
        settings["RV"], settings["exc_threshold"] = self.get_RV_exceedance(
            speci, settings["RV"], settings["exc_threshold"], settings["units"]
        )

        return settings

    def get_RV_exceedance(self, speci, RV, exc_threshold, units):
        """
        Convert standard GHOST units of RV and exceedances to actual ones

        Parameters
        ----------
        speci : str
            Speci to plot.
        RV : float
            Reference value.
        exc_threshold : float
            Exceedance threshold.
        units : str
            Units of the input RV and exceedance threshold.

        Returns
        -------
        RV : float
            Reference value in GHOST units.
        exc_threshold : float
            Exceedance threshold in GHOST units.
        """

        # get input and output units
        standard_parameter_speci = self.plotting.read_instance.parameter_dictionary[speci]
        initial_units = units
        final_units = self.plotting.read_instance.measurement_units[speci]

        # convert units using conversion factor
        conversion_factor = get_conversion_factor(
            initial_units, final_units, standard_parameter_speci
        )
        if isinstance(conversion_factor, str):
            self.plotting.read_instance.logger.error(conversion_factor)
            sys.exit(1)
        RV *= conversion_factor

        # threshold can be None, as in the case of pm2p5
        if exc_threshold is not None:
            exc_threshold *= conversion_factor

        return RV, exc_threshold

    def filter_data(self, networkspeci, data_labels):
        """
        Prepares and filters dataset for FAIRMODE benchmarking by applying specific data quality criteria.

        Parameters
        ----------
        networkspeci : str
            The combined network and species identifier.
        data_labels : list
            The list of labels for the data being processed.

        Returns
        -------
        data_array : numpy.ndarray
            The processed data array filtered by FAIRMODE coverage criteria.
        valid_station_idxs : numpy.ndarray
            A boolean mask indicating which stations met the FAIRMODE coverage threshold.
        """

        # get coverage
        speci = networkspeci.split("|")[1]
        coverage = self.get_settings(speci)["coverage"]

        # get data per station, cut immediately for relevant stations
        # (slicing to the selected stations first avoids allocating a full-size
        # copy of the whole networkspeci array: fancy indexing on the station axis
        # already returns an independent array, so no separate .copy() is needed,
        # and the temporal colocation NaN mask below only needs to be computed
        # over the selected stations, not the whole array)
        data_array = self.plotting.read_instance.data_in_memory_filtered[networkspeci][
            :, self.plotting.canvas_instance.station_inds[networkspeci], :
        ]

        # temporally colocate data (if active)
        if self.plotting.read_instance.temporal_colocation:
            data_array[
                :,
                self.plotting.read_instance.temporal_colocation_nans[networkspeci][
                    self.plotting.canvas_instance.station_inds[networkspeci]
                ],
            ] = np.nan

        # if hourly data then make sure days with less than 75% coverage are nan
        if self.plotting.read_instance.active_resolution == "hourly":
            # get number of days
            num_days = data_array.shape[-1] // 24

            # reshape data array to have days as time dimension
            daily_data = data_array.reshape(
                data_array.shape[0], data_array.shape[1], num_days, 24
            )

            # get number of non-nan hours per day
            non_nan_count = np.count_nonzero(~np.isnan(daily_data), axis=-1)

            # get days that need to be nan because there are at least 25% of the hours per day that are nan
            threshold = (coverage / 100) * 24  # 18 hours out of 24 for 75% coverage
            days_to_nan = non_nan_count < threshold

            # convert days with less than 75% coverage to nan
            days_to_nan_expanded = np.repeat(days_to_nan, 24, axis=-1)
            data_array[days_to_nan_expanded] = np.nan

        # get indices of valid stations
        obs_coverage = Stats.calculate_data_avail_fraction(data_array[0, :, :])
        valid_station_idxs = obs_coverage >= coverage

        # do some extra processing for hourly resolution data
        if self.plotting.read_instance.active_resolution == "hourly":
            # resample PM10/PM2.5 data to daily
            if speci in ["pm2p5", "pm10"]:
                # flatten networkspecies dimension for creation of pandas dataframe
                data_array_reduced = data_array.reshape(
                    data_array.shape[0] * data_array.shape[1], data_array.shape[2]
                )

                # create pandas dataframe of data array
                data_array_df = pd.DataFrame(
                    data_array_reduced.transpose(),
                    index=self.plotting.read_instance.time_index,
                    columns=np.arange(data_array_reduced.shape[0]),
                    dtype=np.float32,
                )
                # resample data array
                data_array_df_resampled = data_array_df.resample("D", axis=0).mean()

                # save back out as numpy array (reshaping to get back networkspecies dimension)
                data_array_resampled = data_array_df_resampled.to_numpy().transpose()
                data_array = data_array_resampled.reshape(
                    data_array.shape[0], data_array.shape[1], data_array_resampled.shape[1]
                )
            # calculate MDA8 for ozone
            elif speci in ["sconco3"]:
                # get valid data labels for networkspeci
                valid_data_labels = self.plotting.canvas_instance.selected_station_data_labels[
                    networkspeci
                ]

                # calculate MDA8 (applying mask for days with less than 75% coverage)
                stats_calc = calculate_statistic(
                    self.plotting.read_instance,
                    self.plotting.canvas_instance,
                    networkspeci,
                    "MDA8",
                    valid_data_labels,
                    [],
                    per_station=True,
                    chunk_resolution="daily",
                    mask=days_to_nan_expanded,
                )

                # reshape data array
                data_array = np.transpose(stats_calc, (1, 2, 0))

        # filter by valid stations
        data_array = data_array[:, valid_station_idxs, :]

        return data_array, valid_station_idxs
