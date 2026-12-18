""" Data of the timeseries plot, shared by both engines """
import sys

import numpy as np
import pandas as pd

from ...dashboard.components.legend import Legend
from ...statistics import calculate_statistic, get_z_statistic_sign, get_z_statistic_type
from ..plot_aux import get_hex_code


class TimeseriesPlot:
    """Timeseries data; each engine's timeseries class inherits it and draws"""

    def __init__(self, plotting):
        """
        Initialise the TimeseriesPlot instance.

        Parameters
        ----------
        plotting : object
            The plotting instance (PlottingMatplotlib or PlottingPlotly) that holds this object,
            with the read and canvas instances, the plot element tracking and the marker sizes.
        """

        self.plotting = plotting

    def get_data(
        self,
        networkspeci,
        data_labels,
        plot_characteristics,
        plot_options,
        chunk_stat=None,
        chunk_resolution=None,
    ):
        """
        Gets the data of the timeseries plot, optionally applying statistical chunking or bias calculations.
        The drawing is done by make_timeseries in each engine's timeseries class (TimeseriesMatplotlib, TimeseriesPlotly).

        Parameters
        ----------
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        data_labels : list
            Data arrays to plot.
        plot_characteristics : dict
            Plot characteristics.
        plot_options : list
            Options to configure plot.
        chunk_stat : str, optional
            Chunk statistic.
        chunk_resolution : str, optional
            Chunk resolution.

        Returns
        -------
        timeseries : dict
            Timeseries to plot (pandas Series) per data label, empty if there is nothing to plot.
        bias_line_y : float, list or None
            Position of the bias line in the y axis, None if there is no bias line.
        bias : bool
            Indicates if the timeseries are biases.
        """

        # skip making timeseries (points) for report and library mode
        # we do not apply this in the dashboard to avoid being unable to see the points on certain changes
        if (self.plotting.read_instance.mode in ["report", "library"]) and (
            "hidedata" in plot_options
        ):
            return {}, None, False

        # if 'obs' in plot_options, set data labels to just observations data label
        if "obs" in plot_options:
            data_labels = [self.plotting.read_instance.observations_data_label]

        # get bias and set if bias line will be added
        if "bias" in plot_options:
            bias = True
            add_bias_line = True
        else:
            bias = False
            add_bias_line = False

        # get valid data labels for networkspeci
        valid_data_labels = self.plotting.canvas_instance.selected_station_data_labels[
            networkspeci
        ]

        # cut data_labels for those in valid data labels
        cut_data_labels = [
            data_label for data_label in data_labels if data_label in valid_data_labels
        ]

        # get chunking stat and resolution in dashboard
        if self.plotting.read_instance.mode not in ["report", "library"]:
            chunk_stat = self.plotting.canvas_instance.timeseries_chunk_stat.currentText()
            chunk_resolution = (
                self.plotting.canvas_instance.timeseries_chunk_resolution.currentText()
            )
            chunk_stat = None if chunk_stat == "None" else chunk_stat
            chunk_resolution = None if chunk_resolution == "None" else chunk_resolution

        # chunk timeseries
        if (chunk_stat is not None) and (chunk_resolution is not None):
            timeseries_data = self.get_chunked_data(
                chunk_stat,
                chunk_resolution,
                networkspeci,
                cut_data_labels,
                bias,
            )

            # if it is a bias chunk statistic, add bias line
            z_statistic_type = get_z_statistic_type(chunk_stat)
            if z_statistic_type == "modbias":
                add_bias_line = True
        # normal timeseries
        else:
            timeseries_data = self.plotting.canvas_instance.selected_station_data[networkspeci][
                "timeseries"
            ]

        # get position of horizontal line across x axis if bias plot
        bias_line_y = None
        if add_bias_line:
            if "bias" not in plot_options:
                bias_line_y = self.plotting.read_instance.modbias_stats[chunk_stat]["minimum_bias"]
            else:
                bias_line_y = plot_characteristics["bias_line"]["y"]

        # iterate through data labels
        timeseries = {}
        for data_label in cut_data_labels:
            # bias plot?
            if bias:
                # skip if data label is for observations
                if data_label == self.plotting.read_instance.observations_data_label:
                    continue

                # chunk bias timeseries
                if (chunk_stat is not None) and (chunk_resolution is not None):
                    ts = timeseries_data[data_label]
                # normal bias timeseries
                else:
                    ts_obs = timeseries_data[self.plotting.read_instance.observations_data_label]
                    ts_model = timeseries_data[data_label]
                    ts = ts_model - ts_obs

            else:
                ts = timeseries_data[data_label]

            timeseries[data_label] = ts

        return timeseries, bias_line_y, bias

    def get_chunked_data(
        self,
        chunk_stat,
        chunk_resolution,
        networkspeci,
        cut_data_labels,
        bias,
    ):
        """
        Create statistical timeseries data by chunk resolution.

        Parameters
        ----------
        chunk_stat : str
            Statistic to calculate for each chunk.
        chunk_resolution : str
            Temporal resolution of the chunks.
        networkspeci : str
            Current network-species combination.
        cut_data_labels : list
            List of valid data labels to include in the calculation.
        bias : bool
            Indicates if bias statistics should be calculated.

        Returns
        -------
        timeseries_data : pandas.DataFrame
            DataFrame containing the calculated statistics for each chunk and data label.
        """

        z_statistic_sign = get_z_statistic_sign(chunk_stat)

        # if have forecast data in memory, set the forecast type
        forecast_type = None
        if self.plotting.read_instance.daily_forecast:
            forecast_type = "daily"
        elif self.plotting.read_instance.combined_forecast:
            forecast_type = "combined"

        if (z_statistic_sign == "bias") or (bias):
            if self.plotting.read_instance.observations_data_label in cut_data_labels:
                cut_data_labels.remove(self.plotting.read_instance.observations_data_label)
            stats_calc = calculate_statistic(
                self.plotting.read_instance,
                self.plotting.canvas_instance,
                networkspeci,
                chunk_stat,
                [self.plotting.read_instance.observations_data_label] * len(cut_data_labels),
                cut_data_labels,
                chunk_resolution=chunk_resolution,
                statistic_aggregation=self.plotting.read_instance.timeseries_statistic_aggregation,
                forecast_type=forecast_type,
            )
        else:
            stats_calc = calculate_statistic(
                self.plotting.read_instance,
                self.plotting.canvas_instance,
                networkspeci,
                chunk_stat,
                cut_data_labels,
                [],
                chunk_resolution=chunk_resolution,
                statistic_aggregation=self.plotting.read_instance.timeseries_statistic_aggregation,
                forecast_type=forecast_type,
            )

        if (chunk_resolution == self.plotting.read_instance.active_resolution) & (
            forecast_type == "combined"
        ):
            chunk_dates = self.plotting.read_instance.time_index_ts
        elif (chunk_resolution == self.plotting.read_instance.active_resolution) & (
            forecast_type != "daily"
        ):
            chunk_dates = self.plotting.read_instance.time_index
        else:
            chunk_dates = self.plotting.canvas_instance.grouped_ts_index

        timeseries_data = pd.DataFrame(
            index=chunk_dates, columns=cut_data_labels, dtype=np.float32
        )

        # if shape of stats_calc is not correct return error
        if (stats_calc.shape[0] != len(chunk_dates)) or (
            stats_calc.shape[1] != len(cut_data_labels)
        ):
            error = "Error: The shape of the calculated statistical timseseries does not match the expected shape."
            self.plotting.read_instance.logger.error(error)
            sys.exit(1)

        for chunk_date_idx, chunk_date in enumerate(chunk_dates):
            for label_idx, data_label in enumerate(cut_data_labels):
                timeseries_data.loc[chunk_date, data_label] = np.float32(
                    stats_calc[chunk_date_idx, label_idx]
                )

        return timeseries_data

    def get_hover_content(self, data_labels, plot_characteristics):
        """
        What the hover box of the timeseries says, the same for every engine: the time as its
        title, then one line per data label, with its display label in its colour. Each engine
        puts the values in and shows it.

        Parameters
        ----------
        data_labels : list
            Data labels shown in the box, in its order.
        plot_characteristics : dict
            Plot characteristics, with the decimals of the values (marker_annotate_rounding),
            which only the dashboard has, so 2 when they are not given.

        Returns
        -------
        dict
            "title" (str), "title_format" (str, the format of the time), "lines" (list of dict
            with "label" and "colour", a hex code) and "rounding" (int).
        """

        read_instance = self.plotting.read_instance
        return {
            "title": "Time",
            # format of the time in the title, the same codes for Python's strftime and plotly
            "title_format": "%d/%m/%Y %H:%M:%S",
            "lines": [
                {
                    "label": Legend.get_display_label(read_instance, data_label),
                    "colour": get_hex_code(read_instance.plotting_params[data_label]["colour"]),
                }
                for data_label in data_labels
            ],
            "rounding": plot_characteristics.get("marker_annotate_rounding", 2),
        }
