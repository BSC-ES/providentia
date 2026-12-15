""" Timeseries plot drawn with matplotlib """
import datetime

from ..plot_options import add_bias_line
from ....plots.timeseries import TimeseriesPlot


class TimeseriesMatplotlib(TimeseriesPlot):
    """Timeseries drawn with matplotlib, held by PlottingMatplotlib as self.timeseries"""

    def __init__(self, plotting):
        """
        Initialise the TimeseriesMatplotlib instance.

        Parameters
        ----------
        plotting : object
            The plotting instance (PlottingMatplotlib) that holds this object.
        """

        super().__init__(plotting)

        # axis the plot was last drawn on and its characteristics, set by the drawing method, so that the methods
        # called on that plot afterwards do not need it passed
        self.ax = None
        self.plot_characteristics = None

    def make_timeseries(
        self,
        relevant_axis,
        networkspeci,
        data_labels,
        plot_characteristics,
        plot_options,
        chunk_stat=None,
        chunk_resolution=None,
    ):
        """
        Renders temporal data as a line plot, optionally applying statistical chunking or bias calculations.

        Parameters
        ----------
        relevant_axis : object
            Axis to plot on.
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
        """

        # keep the axis drawn on and its characteristics for the methods called on this plot afterwards
        self.ax = relevant_axis
        self.plot_characteristics = plot_characteristics

        # create list for timeseries plot
        self.plotting.timeseries_plot = []

        # get timeseries per data label, and position of bias line (None if there is none)
        timeseries, bias_line_y, bias = self.get_data(
            networkspeci,
            data_labels,
            self.plot_characteristics,
            plot_options,
            chunk_stat=chunk_stat,
            chunk_resolution=chunk_resolution,
        )

        # plot horizontal line across x axis if bias plot
        if bias_line_y is not None:
            bias_line = add_bias_line(self.ax, self.plot_characteristics["bias_line"], bias_line_y)
            # track plot elements
            if self.plotting.read_instance.mode not in ["report"]:
                self.plotting.track_plot_elements(
                    "ALL", "timeseries", "bias_line", [bias_line], bias=bias
                )

        # iterate through data labels
        for data_label, ts in timeseries.items():
            # get marker size (for report and library)
            if self.plotting.read_instance.mode in ["report", "library"]:
                self.plotting.get_markersize(
                    self.ax,
                    "timeseries",
                    networkspeci,
                    self.plot_characteristics,
                    data=ts,
                )

            # make timeseries plot
            self.plotting.timeseries_plot.append(
                self.ax.plot(
                    ts,
                    color=self.plotting.read_instance.plotting_params[data_label]["colour"],
                    **self.plot_characteristics["plot"],
                )
            )

            # update maximum smooth value
            if self.plotting.read_instance.mode not in ["report", "library"]:
                self.plotting.canvas_instance.timeseries_smooth_window_sl.setMaximum(len(ts))
                # the window is shown as the time it spans, which changes with
                # the resolution drawn at whether or not its step count does
                self.plotting.canvas_instance.timeseries_smooth_window_sl.refresh_readout()
                # To get straight line
                # if self.plotting.canvas_instance.timeseries_smooth_window_sl.value() != (len(ts)*2 - 1):
                #     self.plotting.canvas_instance.timeseries_smooth_window_sl.setMaximum(int(len(ts)*2 - 1))

            # track plot elements
            if self.plotting.read_instance.mode not in ["report"]:
                self.plotting.track_plot_elements(
                    data_label,
                    "timeseries",
                    "plot",
                    self.plotting.timeseries_plot[-1],
                    bias=bias,
                )

    def get_annotation_values(self, annotation_index):
        """
        Values of the hover box of the dashboard's timeseries at the hovered point, read from
        the lines drawn: the data labels shown, the time and the value of each data label.

        Parameters
        ----------
        annotation_index : dict
            Dictionary containing the index of the hovered point

        Returns
        -------
        tuple or None
            Data labels (list), time (str) and values (list, one per data label), or None when
            no line is shown
        """

        canvas_instance = self.plotting.canvas_instance
        active = canvas_instance.plot_elements["timeseries"]["active"]

        data_labels = []
        values = []
        for data_label in canvas_instance.plot_elements["data_labels_active"]:
            # skip observations for bias plot
            if (
                active == "bias"
                and data_label == self.plotting.read_instance.observations_data_label
            ):
                continue

            # do not annotate if plot is cleared
            if data_label not in canvas_instance.plot_elements["timeseries"][active].keys():
                continue

            # retrieve time and concentration, the time of the first line being the title
            line = canvas_instance.plot_elements["timeseries"][active][data_label]["plot"][0]
            if not data_labels:
                time = line.get_xdata()[annotation_index["ind"][0]]
            data_labels.append(data_label)
            values.append(line.get_ydata()[annotation_index["ind"][0]])

        if not data_labels:
            return None

        title_value = (
            time.astype("datetime64[us]").astype(datetime.datetime).strftime("%d/%m/%Y %H:%M:%S")
        )

        return data_labels, title_value, values
