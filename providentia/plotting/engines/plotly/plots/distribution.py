""" Distribution plot drawn with plotly """
from matplotlib.colors import to_hex
import plotly.graph_objects as go

from ..plot_options import add_bias_line
from ....plots.distribution import DistributionPlot


class DistributionPlotly(DistributionPlot):
    """Distribution drawn with plotly, held by PlottingPlotly as self.distribution"""

    def make_distribution(
        self,
        fig,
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
        Renders the probability density functions of get_distribution_data as plotly lines.

        Parameters
        ----------
        fig : plotly.graph_objects.Figure
            Figure to plot on.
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
            Statistic parsed from a "distribution-<stat>" plot type, see get_distribution_data.
        station_statistic_range : tuple of float, optional
            Minimum and maximum of the statistic's own per-station values, see get_distribution_data.
        """

        # get PDF per data label (None if the plot is not made)
        distribution_data = self.get_distribution_data(
            networkspeci,
            data_labels,
            plot_characteristics,
            plot_options,
            data_range_min=data_range_min,
            data_range_max=data_range_max,
            zstat=zstat,
            station_statistic_range=station_statistic_range,
        )
        if distribution_data is None:
            return
        x_grid, PDFs_sampled, bias = distribution_data

        # keep only the room that the tick labels and the titles need (see make_timeseries)
        fig.update_layout(margin=plot_characteristics["margin"])

        # plot horizontal line across x axis at 0 if bias plot
        if bias:
            add_bias_line(
                fig, plot_characteristics["bias_line"], plot_characteristics["bias_line"]["y"]
            )

        # iterate through data labels, with every point of the PDF as in matplotlib
        for data_label, PDF_sampled in PDFs_sampled.items():
            fig.add_trace(
                go.Scatter(
                    x=x_grid,
                    y=PDF_sampled,
                    mode="lines",
                    name=data_label,
                    # model colours are RGB tuples (0-1), which plotly does not accept
                    line_color=to_hex(self.plotting.read_instance.plotting_params[data_label]["colour"]),
                    line_width=plot_characteristics["plot"]["linewidth"],
                )
            )
