""" Timeseries plot drawn with matplotlib """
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
        timeseries, bias_line_y, bias = self.get_timeseries_data(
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
