""" Scatter plot drawn with matplotlib """
from ....plots.scatter import ScatterPlot


class ScatterMatplotlib(ScatterPlot):
    """Scatter plot drawn with matplotlib, held by PlottingMatplotlib as self.scatter"""

    def __init__(self, plotting):
        """
        Initialise the ScatterMatplotlib instance.

        Parameters
        ----------
        plotting : object
            The plotting instance (PlottingMatplotlib) that holds this object.
        """

        super().__init__(plotting)

        # axis the plot was last drawn on and its characteristics, set by the drawing method,
        # so that the methods called on that plot afterwards do not need them passed
        self.ax = None
        self.plot_characteristics = None

    def make_scatter(
        self,
        relevant_axis,
        networkspeci,
        data_labels,
        plot_characteristics,
        plot_options,
    ):
        """
        Renders a scatter plot comparing model predictions against observations, including reference ratio lines.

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
        """

        # keep the axis drawn on and its characteristics for the methods called on this plot afterwards
        self.ax = relevant_axis
        self.plot_characteristics = plot_characteristics

        # add 1:1 line (if in plot_characteristics)
        if "1:1_line" in self.plot_characteristics:
            self.ax.plot(
                [0, 1],
                [0, 1],
                transform=self.ax.transAxes,
                **self.plot_characteristics["1:1_line"],
            )
        # add 1:2 line (if in plot_characteristics)
        if "1:2_line" in self.plot_characteristics:
            self.ax.plot(
                [0, 1],
                [0, 0.5],
                transform=self.ax.transAxes,
                **self.plot_characteristics["1:2_line"],
            )
        # add 2:1 line (if in plot_characteristics)
        if "2:1_line" in self.plot_characteristics:
            self.ax.plot(
                [0, 0.5],
                [0, 1],
                transform=self.ax.transAxes,
                **self.plot_characteristics["2:1_line"],
            )

        # skip making scatter for report and library mode
        # we do not apply this in the dashboard to avoid being unable to see the points on certain changes
        if (self.plotting.read_instance.mode in ["report", "library"]) and (
            "hidedata" in plot_options
        ):
            return

        # get the (observations, model) pairs of each model
        pairs = self.get_data(networkspeci, data_labels, self.plot_characteristics, plot_options)

        for data_label, (observations_data, model_data) in pairs.items():
            # get marker size (for report and library)
            if self.plotting.read_instance.mode in ["report", "library"]:
                self.plotting.get_markersize(
                    self.ax,
                    "scatter",
                    networkspeci,
                    self.plot_characteristics,
                    data=observations_data,
                )

            # create scatter plot; the hover finds the scatter's points on the plotting
            # object, by this name
            self.plotting.scatter_plot = self.ax.plot(
                observations_data,
                model_data,
                color=self.plotting.read_instance.plotting_params[data_label]["colour"],
                **self.plot_characteristics["plot"],
            )

            # track plot elements
            if self.plotting.read_instance.mode not in ["report"]:
                self.plotting.track_plot_elements(
                    data_label, "scatter", "plot", self.plotting.scatter_plot, bias=False
                )

    def get_annotation_values(self, annotation_index, data_label):
        """
        Values of the hover box of the dashboard's scatter at the hovered point of a data
        label, read from its line drawn: the observations (x) and the model (y).

        Parameters
        ----------
        annotation_index : dict
            Dictionary containing the index of the hovered point
        data_label : str
            Data label of the point hovered

        Returns
        -------
        list or None
            Observations (float) and model (float) of the point, in the order of the lines of
            get_annotation, or None when the data label is cleared from the plot
        """

        plot_elements = self.plotting.canvas_instance.plot_elements["scatter"]
        active_elements = plot_elements[plot_elements["active"]]

        # do not annotate if plot is cleared
        if data_label not in active_elements:
            return None

        line = active_elements[data_label]["plot"][0]
        index = annotation_index["ind"][0]

        return [line.get_xdata()[index], line.get_ydata()[index]]
