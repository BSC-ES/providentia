""" Timeseries plot drawn with plotly """
from matplotlib.colors import to_hex
import plotly.graph_objects as go

from ..plot_options import add_bias_line
from ....plots.timeseries import TimeseriesPlot


class TimeseriesPlotly(TimeseriesPlot):
    """Timeseries drawn with plotly, held by PlottingPlotly as self.timeseries"""

    def __init__(self, plotting):
        """
        Initialise the TimeseriesPlotly instance.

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

    def make_timeseries(
        self,
        fig,
        networkspeci,
        data_labels,
        plot_characteristics,
        plot_options,
        chunk_stat=None,
        chunk_resolution=None,
    ):
        """
        Renders temporal data as a plotly scatter, optionally applying statistical chunking or bias calculations.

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
        chunk_stat : str, optional
            Chunk statistic.
        chunk_resolution : str, optional
            Chunk resolution.
        """

        # keep the figure drawn on and its characteristics for the methods called on this plot afterwards
        self.fig = fig
        self.plot_characteristics = plot_characteristics

        # get timeseries per data label, and position of bias line (None if there is none)
        timeseries, bias_line_y, bias = self.get_data(
            networkspeci,
            data_labels,
            self.plot_characteristics,
            plot_options,
            chunk_stat=chunk_stat,
            chunk_resolution=chunk_resolution,
        )

        # plotly leaves 80px on the left, right and bottom and 100px on top by default: only the
        # room that the tick labels and the title need is kept, so that the plot takes more of
        # the figure
        self.fig.update_layout(margin=self.plot_characteristics["margin"])

        # plot horizontal line across x axis if bias plot
        if bias_line_y is not None:
            add_bias_line(self.fig, self.plot_characteristics["bias_line"], bias_line_y)

        # what the hover box says, the same as on the dashboard: one line per data label drawn
        annotation = self.get_annotation(list(timeseries), self.plot_characteristics)

        # iterate through data labels
        for line, (data_label, ts) in zip(annotation["lines"], timeseries.items()):
            # drop missing values, otherwise plotly fits the time axis to the whole period
            # (matplotlib skips them when autoscaling)
            ts_valid = ts.dropna()
            self.fig.add_trace(
                go.Scatter(
                    x=ts_valid.index,
                    y=ts_valid.values,
                    mode="markers",
                    name=data_label,
                    marker_size=self.plot_characteristics["marker_size"],
                    # model colours are RGB tuples (0-1), which plotly does not accept
                    marker_color=to_hex(self.plotting.read_instance.plotting_params[data_label]["colour"]),
                    # display label and value in the colour of the data label; <extra></extra>
                    # hides the trace name that plotly adds by default
                    hovertemplate='<span style="color:{0}">{1}: %{{y:.{2}f}}</span><extra></extra>'.format(
                        line["colour"], line["label"], annotation["rounding"]
                    ),
                )
            )

        # title of the unified hover box: the time of the hovered point
        self.fig.update_xaxes(
            unifiedhovertitle={
                "text": "<i>{0}: %{{x|{1}}}</i>".format(annotation["title"], annotation["title_format"])
            }
        )
