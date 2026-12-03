""" Data of the timeseries plot, shared by both engines """
from ...statistics import get_z_statistic_type
from ..plot_aux import create_statistical_timeseries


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

    def get_timeseries_data(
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
            timeseries_data = create_statistical_timeseries(
                self.plotting.read_instance,
                self.plotting.canvas_instance,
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
