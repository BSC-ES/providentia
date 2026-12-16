""" Distribution plot drawn with matplotlib """
from ..plot_options import add_bias_line
from ....plots.distribution import DistributionPlot


class DistributionMatplotlib(DistributionPlot):
    """Distribution drawn with matplotlib, held by PlottingMatplotlib as self.distribution"""

    def __init__(self, plotting):
        """
        Initialise the DistributionMatplotlib instance.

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

    def make_distribution(
        self,
        relevant_axis,
        networkspeci,
        data_labels,
        plot_characteristics,
        plot_options,
        data_range_min=None,
        data_range_max=None,
        zstat=None,
        station_statistic_range=None,
    ):
        """
        Renders the probability density functions of get_data as lines.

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
        data_range_min : float, optional
            Minimum data range of distribution plot grid.
        data_range_max : float, optional
            Maximum data range of distribution plot grid.
        zstat : str, optional
            Statistic parsed from a "distribution-<stat>" plot type (report/library modes),
            see get_data.
        station_statistic_range : tuple of float, optional
            Minimum and maximum of the statistic's own per-station values, see get_data.
        """

        # keep the axis drawn on and its characteristics for the methods called on this plot afterwards
        self.ax = relevant_axis
        self.plot_characteristics = plot_characteristics

        # get PDF per data label (None if the plot is not made)
        distribution_data = self.get_data(
            networkspeci,
            data_labels,
            self.plot_characteristics,
            plot_options,
            data_range_min=data_range_min,
            data_range_max=data_range_max,
            zstat=zstat,
            station_statistic_range=station_statistic_range,
        )
        if distribution_data is None:
            return
        x_grid, PDFs_sampled, bias = distribution_data

        # plot horizontal line across x axis at 0 if bias plot
        if bias:
            bias_line = add_bias_line(
                self.ax, self.plot_characteristics["bias_line"], self.plot_characteristics["bias_line"]["y"]
            )
            # track plot elements
            if self.plotting.read_instance.mode not in ["report"]:
                self.plotting.track_plot_elements(
                    "ALL", "distribution", "bias_line", [bias_line], bias=bias
                )

        # iterate through data labels
        for data_label, PDF_sampled in PDFs_sampled.items():
            # make plot
            self.plotting.distribution_plot = self.ax.plot(
                x_grid,
                PDF_sampled,
                color=self.plotting.read_instance.plotting_params[data_label]["colour"],
                **self.plot_characteristics["plot"],
            )

            # track plot elements
            if self.plotting.read_instance.mode not in ["report"]:
                self.plotting.track_plot_elements(
                    data_label,
                    "distribution",
                    "plot",
                    self.plotting.distribution_plot,
                    bias=bias,
                )

    def get_annotation_values(self, annotation_index):
        """
        Values of the hover box of the dashboard's distribution at the hovered point, read
        from the lines drawn: the data labels shown, the value on the x axis and the density
        of each data label.

        Parameters
        ----------
        annotation_index : dict
            Dictionary containing the index of the hovered point

        Returns
        -------
        tuple or None
            Data labels (list), value on the x axis (float) and densities (list, one per data
            label), or None when no line is shown
        """

        annotation_values = self.plotting.get_line_annotation_values(
            "distribution", "plot", annotation_index
        )
        if annotation_values is None:
            return None
        data_labels, first_line, values = annotation_values

        # the concentration of the first line is the title
        concentration = first_line.get_xdata()[annotation_index["ind"][0]]

        return data_labels, concentration, values
