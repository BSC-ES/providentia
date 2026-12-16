""" Histogram drawn with matplotlib """
import numpy as np

from ....plots.histogram import HistogramPlot


class HistogramMatplotlib(HistogramPlot):
    """Histogram drawn with matplotlib, held by PlottingMatplotlib as self.histogram"""

    def __init__(self, plotting):
        """
        Initialise the HistogramMatplotlib instance.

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

    def make_histogram(
        self,
        relevant_axis,
        networkspeci,
        data_labels,
        plot_characteristics,
        plot_options,
        data_range_min=None,
        data_range_max=None,
        n_bins=None,
        zstat=None,
        station_statistic_range=None,
    ):
        """
        Renders the distribution of the data as a histogram, one stepped
        outline per data label.

        Drawn as outlines rather than filled bars so that the observations and
        every model stay visible where they overlap. The bars are normalised to
        a density, i.e. their area sums to one, so that data labels holding
        different numbers of valid measurements can still be compared, and so
        that the y-axis reads the same as the distribution plot's.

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
            Lower edge of the first bin.
        data_range_max : float, optional
            Upper edge of the last bin.
        n_bins : int, optional
            Number of bins, shared by every subsection of a report (see HistogramPlot.get_data).
        zstat : str, optional
            Statistic parsed from a "histogram-<stat>" plot type (see HistogramPlot.get_data).
        station_statistic_range : tuple of float, optional
            Range of the statistic's own per-station values, shared by every subsection of a
            report (see HistogramPlot.get_data).
        """

        # keep the axis drawn on and its characteristics for the methods called on this plot afterwards
        self.ax = relevant_axis
        self.plot_characteristics = plot_characteristics

        # get the bin edges and the density of each data label
        histogram_data = self.get_data(
            networkspeci,
            data_labels,
            self.plot_characteristics,
            plot_options,
            data_range_min=data_range_min,
            data_range_max=data_range_max,
            n_bins=n_bins,
            zstat=zstat,
            station_statistic_range=station_statistic_range,
        )
        if histogram_data is None:
            return None
        bin_edges, densities, bias = histogram_data

        # tell the dashboard's bin count slider what was worked out, so that it
        # opens showing the automatic count rather than a number of its own
        if hasattr(self.plotting.canvas_instance, "sync_histogram_bins_slider"):
            self.plotting.canvas_instance.sync_histogram_bins_slider(len(bin_edges) - 1)

        # plot horizontal line across x axis at 0 if bias plot
        if bias:
            bias_line = [self.ax.axhline(**self.plot_characteristics["bias_line"])]
            # track plot elements
            if self.plotting.read_instance.mode not in ["report"]:
                self.plotting.track_plot_elements(
                    "ALL", "histogram", "bias_line", bias_line, bias=bias
                )

        # no valid observations to take the bias against
        if densities is None:
            return None

        # iterate through data labels
        for data_label, density in densities.items():
            # drawn as a step through the bin edges, the last height repeated
            # so that the final bin is closed off rather than left open; kept on
            # the plotting object, where the hover looks for it
            self.plotting.histogram_plot = self.ax.step(
                bin_edges,
                np.append(density, density[-1]),
                where="post",
                color=self.plotting.read_instance.plotting_params[data_label]["colour"],
                **self.plot_characteristics["plot"],
            )

            # track plot elements
            if self.plotting.read_instance.mode not in ["report"]:
                self.plotting.track_plot_elements(
                    data_label,
                    "histogram",
                    "plot",
                    self.plotting.histogram_plot,
                    bias=bias,
                )

        return None

    def get_annotation_values(self, annotation_index):
        """
        Values of the hover box of the dashboard's histogram at the hovered point, read from
        the steps drawn: the data labels shown, the centre of the hovered bin and the density
        of each data label.

        Parameters
        ----------
        annotation_index : dict
            Dictionary containing the index of the hovered point

        Returns
        -------
        tuple or None
            Data labels (list), centre of the hovered bin (float) and densities (list, one per
            data label), or None when no step is shown
        """

        canvas_instance = self.plotting.canvas_instance
        active = canvas_instance.plot_elements["histogram"]["active"]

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
            if data_label not in canvas_instance.plot_elements["histogram"][active].keys():
                continue

            # the picked vertex is a bin edge, not its centre - convert; the last vertex just
            # repeats the final edge, fold it back. Every data label shares the bin edges, so
            # the centre of the first is the title
            line = canvas_instance.plot_elements["histogram"][active][data_label]["plot"][0]
            if not data_labels:
                edges = line.get_xdata()
                bin_ind = min(annotation_index["ind"][0], len(edges) - 2)
                concentration = (edges[bin_ind] + edges[bin_ind + 1]) / 2.0
            data_labels.append(data_label)
            values.append(line.get_ydata()[annotation_index["ind"][0]])

        if not data_labels:
            return None

        return data_labels, concentration, values
