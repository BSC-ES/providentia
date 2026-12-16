""" Periodic statistic plot drawn with matplotlib """
from ....plots.periodic_stat import PeriodicStatisticPlot


class PeriodicStatisticMatplotlib(PeriodicStatisticPlot):
    """Periodic statistic drawn with matplotlib, held by PlottingMatplotlib as self.periodic"""

    def __init__(self, plotting):
        """
        Initialise the PeriodicStatisticMatplotlib instance.

        Parameters
        ----------
        plotting : object
            The plotting instance (PlottingMatplotlib) that holds this object.
        """

        super().__init__(plotting)

        # axes the plot was last drawn on (one per temporal resolution) and its characteristics,
        # set by the drawing method, so that the methods called on that plot afterwards do not
        # need them passed
        self.ax = None
        self.plot_characteristics = None

    def make_periodic(
        self,
        relevant_axis,
        networkspeci,
        data_labels,
        plot_characteristics,
        plot_options,
        zstat,
    ):
        """
        Renders the statistic of each period as a line per data label, on every relevant temporal
        resolution.

        Parameters
        ----------
        relevant_axis : dict
            Axis to plot on per temporal resolution.
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        data_labels : list
            Data arrays to plot.
        plot_characteristics : dict
            Plot characteristics.
        plot_options : list
            Options to configure plot.
        zstat : str
            Statistic to plot.
        """

        # keep the axes drawn on and its characteristics for the methods called on this plot afterwards
        self.ax = relevant_axis
        self.plot_characteristics = plot_characteristics

        # get the data labels to draw, the minimum bias and the statistic of every relevant
        # temporal resolution
        cut_data_labels, minimum_bias, resolutions_data = self.get_data(
            networkspeci, data_labels, self.plot_characteristics, plot_options, zstat
        )

        # hide non-relevant resolution axes
        for (
            nonrelevant_temporal_resolution
        ) in self.plotting.read_instance.periodic_nonrelevant_temporal_resolutions:
            # get subplot axis
            relevant_sub_ax = self.ax[nonrelevant_temporal_resolution]
            relevant_sub_ax.axis("off")
            relevant_sub_ax.set_visible(False)

        # iterate through all relevant temporal aggregation
        for (
            relevant_temporal_resolution
        ) in self.plotting.read_instance.periodic_relevant_temporal_resolutions:
            # get subplot axis
            relevant_sub_ax = self.ax[relevant_temporal_resolution]

            # un-hide relevant resolution axis
            relevant_sub_ax.axis("on")
            relevant_sub_ax.set_visible(True)

            self.draw_statistic(
                relevant_sub_ax,
                relevant_temporal_resolution,
                cut_data_labels,
                resolutions_data[relevant_temporal_resolution],
                minimum_bias,
                "bias" in plot_options,
            )

    def draw_statistic(
        self,
        relevant_sub_ax,
        relevant_temporal_resolution,
        cut_data_labels,
        resolution_data,
        minimum_bias,
        bias,
    ):
        """
        Draws the periodic statistic of one temporal resolution: a line per data label,
        and for a bias statistic, the line/s of minimum bias across the x axis.

        Parameters
        ----------
        relevant_sub_ax : object
            Axis of the temporal resolution.
        relevant_temporal_resolution : str
            Temporal resolution (hour, dayofweek, month).
        cut_data_labels : list
            Data labels to draw, in order.
        resolution_data : dict
            The periods of the resolution and the statistic of each, from get_data.
        minimum_bias : list or None
            Value/s of minimum bias of a bias statistic; None for any other statistic.
        bias : bool
            Whether "bias" is in the plot options.
        """

        # plot horizontal line/s across x axis at value/s of minimum model bias (if bias statistic)
        if minimum_bias is not None:
            bias_lines = []
            for mb in minimum_bias:
                bias_lines += [
                    relevant_sub_ax.axhline(
                        y=mb, **self.plot_characteristics["bias_line"]
                    )
                ]
            # track plot elements
            if self.plotting.read_instance.mode not in ["report"]:
                self.plotting.track_plot_elements(
                    "ALL",
                    "periodic",
                    "bias_line_{}".format(relevant_temporal_resolution),
                    bias_lines,
                    bias=bias,
                )

        # iterate through data labels and plot the statistic
        for data_label_ii, data_label in enumerate(cut_data_labels):
            # make plot; kept on the plotting object, where the hover looks for it
            self.plotting.periodic_plots = relevant_sub_ax.plot(
                resolution_data["periods"],
                resolution_data["stats"][:, data_label_ii],
                color=self.plotting.read_instance.plotting_params[data_label]["colour"],
                zorder=self.plotting.read_instance.plotting_params[data_label]["zorder"],
                **self.plot_characteristics["plot"],
            )

            # track plot elements
            if self.plotting.read_instance.mode not in ["report"]:
                self.plotting.track_plot_elements(
                    data_label,
                    "periodic",
                    "plot_{}".format(relevant_temporal_resolution),
                    self.plotting.periodic_plots,
                    bias=bias,
                )
