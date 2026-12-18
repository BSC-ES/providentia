""" Distribution plot drawn with plotly """
from matplotlib.colors import to_hex
import plotly.graph_objects as go

from ..plot_options import add_bias_line
from ....plots.distribution import DistributionPlot


class DistributionPlotly(DistributionPlot):
    """Distribution drawn with plotly, held by PlottingPlotly as self.distribution"""

    def __init__(self, plotting):
        """
        Initialise the DistributionPlotly instance.

        Parameters
        ----------
        plotting : object
            The plotting instance (PlottingPlotly) that holds this object.
        """

        super().__init__(plotting)

        # figure the plot was last drawn on and its characteristics, set by the drawing method,
        # so that the methods called on that plot afterwards do not need them passed
        self.fig = None
        self.plot_characteristics = None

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
        Renders the probability density functions of get_data as plotly lines.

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
            Statistic parsed from a "distribution-<stat>" plot type, see get_data.
        station_statistic_range : tuple of float, optional
            Minimum and maximum of the statistic's own per-station values, see get_data.
        """

        # keep the figure drawn on and its characteristics for the methods called on this plot afterwards
        self.fig = fig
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

        # keep only the room that the tick labels and the titles need (see make_timeseries)
        self.fig.update_layout(margin=self.plot_characteristics["margin"])

        # plot horizontal line across x axis at 0 if bias plot
        if bias:
            add_bias_line(
                self.fig, self.plot_characteristics["bias_line"], self.plot_characteristics["bias_line"]["y"]
            )

        # what the hover box says, the same as on the dashboard: one line per data label drawn
        content = self.get_hover_content(
            list(PDFs_sampled), self.plot_characteristics, zstat=zstat
        )

        # iterate through data labels, with every point of the PDF as in matplotlib
        for line, (data_label, PDF_sampled) in zip(content["lines"], PDFs_sampled.items()):
            self.fig.add_trace(
                go.Scatter(
                    x=x_grid,
                    y=PDF_sampled,
                    mode="lines",
                    name=data_label,
                    # model colours are RGB tuples (0-1), which plotly does not accept
                    line_color=to_hex(self.plotting.read_instance.plotting_params[data_label]["colour"]),
                    line_width=self.plot_characteristics["plot"]["linewidth"],
                    # display label and density in the colour of the data label; <extra></extra>
                    # hides the trace name that plotly adds by default
                    hovertemplate='<span style="color:{0}">{1}: %{{y:.{2}f}}</span><extra></extra>'.format(
                        line["colour"], line["label"], content["rounding"]
                    ),
                )
            )

        # title of the unified hover box: the value on the x axis of the hovered point
        self.fig.update_xaxes(
            unifiedhovertitle={
                "text": "<i>{0}: %{{x:.{1}f}}</i>".format(content["title"], content["rounding"])
            }
        )
