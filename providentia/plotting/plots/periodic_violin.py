""" Data of the periodic violin plot """
from ...statistics import calculate_statistic
from .periodic import PeriodicPlot


class PeriodicViolinPlot(PeriodicPlot):
    """Periodic violin data; the matplotlib periodic violin class inherits it and draws"""

    def get_data(
        self,
        networkspeci,
        data_labels,
        plot_characteristics,
        plot_options,
    ):
        """
        Gets the medians and the PDFs of each period for every relevant temporal resolution.
        The drawing is done by make_periodic in PeriodicViolinMatplotlib.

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

        Returns
        -------
        cut_data_labels : list
            Data labels to draw, in order.
        resolutions_data : dict
            Per relevant temporal resolution, its periods ("periods"), the medians
            ("medians"), the x grid ("x_grid") and the PDFs ("pdfs") of each period, indexed
            by the position of the data label in cut_data_labels.
        """

        cut_data_labels = self.get_data_labels(networkspeci, data_labels, plot_options)

        # iterate through all relevant temporal aggregation; the periods of each are kept
        # with its data, as calculate_statistic (group_periodic in statistics.py) sets
        # canvas_instance.unique_periods to the periods of the last resolution calculated
        resolutions_data = {}
        for (
            relevant_temporal_resolution
        ) in self.plotting.read_instance.periodic_relevant_temporal_resolutions:
            # calculate medians
            medians = calculate_statistic(
                self.plotting.read_instance,
                self.plotting.canvas_instance,
                networkspeci,
                "Median",
                cut_data_labels,
                [],
                period=relevant_temporal_resolution,
            )

            # calculate PDF for data label (the distribution applies the "obs" option and
            # cuts the data labels itself)
            period_x_grid, PDFs_sampled = self.plotting.distribution.get_data(
                networkspeci,
                data_labels,
                plot_characteristics,
                plot_options,
                violin_resolution=relevant_temporal_resolution,
            )

            resolutions_data[relevant_temporal_resolution] = {
                "periods": self.plotting.canvas_instance.unique_periods,
                "medians": medians,
                "x_grid": period_x_grid,
                "pdfs": PDFs_sampled,
            }

        return cut_data_labels, resolutions_data
