import plotly.graph_objects as go

from .plot_options import format_plot_options
from ...plotting import Plotting
from .plots.timeseries import TimeseriesPlotly
from .plots.map import MapPlotly
from .plots.distribution import DistributionPlotly
from .plots.table_statsummary import TableStatsummaryPlotly
from .plots.table_table import TableTablePlotly



class PlottingPlotly(Plotting):
    """Class for plotting with plotly: Plotly Dash (web-based) and library"""

    def __init__(self, read_instance=None, canvas_instance=None):
        """
        Initialise the PlottingPlotly instance.

        Parameters
        ----------
        read_instance : object, optional
            The data management instance containing configuration and raw data.
        canvas_instance : object, optional
            The instance that holds the plot characteristics and the selected data.
        """

        super(PlottingPlotly, self).__init__(
            read_instance=read_instance, canvas_instance=canvas_instance
        )

        # each plot moved to plots/ is drawn by its own object, reached through make_<plot> below
        self.timeseries = TimeseriesPlotly(self)
        self.map = MapPlotly(self)
        self.distribution = DistributionPlotly(self)
        self.table = TableTablePlotly(self)
        self.statsummary = TableStatsummaryPlotly(self)

    def create_figure(
        self, plot_type, base_plot_type, networkspeci, width=None, height=None, legend=True
    ):
        """
        Creates the plotly figure of a library plot, which has no axes to pass around.

        Parameters
        ----------
        plot_type : str
            Plot type, with its options, whose figsize is the size of a figure not given one
            (plotly figures are otherwise all created the same).
        base_plot_type : str
            Plot type without options (not used).
        networkspeci : str
            Current networkspeci (not used).
        width : float, optional
            Width in pixels of where the figure is shown, which only sizes the stations of the
            map, by default the first value of the plot's figsize in the plotly block of
            plot_characteristics.yaml (the figure takes the size of where it is shown).
        height : float, optional
            Height in pixels of where the figure is shown, which only sizes the stations of the
            map, by default the second value of the plot's figsize in the plotly block of
            plot_characteristics.yaml.
        legend : bool, optional
            Indicates if the legend is shown, by default True.

        Returns
        -------
        fig : plotly.graph_objects.Figure
            Figure.
        relevant_ax : None
            Plotly figures have no axes.
        main_gs : None
            Plotly figures have no grid for the legend, which plotly draws itself.
        """

        # plotly draws its own legend from the trace names, unless told not to
        fig = go.Figure(layout={"showlegend": legend})

        # size in pixels of where the figure is shown, which sizes the stations of the map; a
        # size not given is the plot's figsize in plot_characteristics.yaml
        default_width, default_height = self.canvas_instance.plot_characteristics[plot_type]["figsize"]
        self.figure_size = (
            width if width is not None else default_width,
            height if height is not None else default_height,
        )

        return fig, None, None

    def format_figure(
        self,
        fig,
        relevant_ax,
        main_gs,
        plot_type,
        base_plot_type,
        networkspeci,
        plot_options,
        title=None,
        xlabel=None,
        ylabel=None,
        relevant_data_labels=None,
        legend_data_labels=None,
        legend=True,
        set_obs_legend=True,
        cb=True,
        zstat=None,
        speci=None,
        labela="",
        map_extent=None,
        chunk_stat=None,
        chunk_resolution=None,
    ):
        """
        Sets the title and the axis titles of a library plot, and applies its plot options
        (see engines/plotly/plot_options.py). The other arguments are those that the matplotlib class
        needs to format its axes and add its legend and colourbar, which plotly figures do not
        have or draw themselves.

        Parameters
        ----------
        fig : plotly.graph_objects.Figure
            Figure of the plot.
        relevant_ax : object
            Axis of the plot (not used, None for plotly).
        main_gs : matplotlib.gridspec.GridSpec
            Grid of the figure, whose second row is for the legend (not used, None for plotly).
        plot_type : str
            Plot type, with its options (e.g. timeseries_bias).
        base_plot_type : str
            Plot type without options (e.g. timeseries).
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        plot_options : list
            Options to configure plot.
        title : str, optional
            Title of the plot.
        xlabel : str, optional
            Label of the x axis.
        ylabel : str, optional
            Label of the y axis.
        relevant_data_labels : list, optional
            Data labels plotted.
        legend_data_labels : list, optional
            Data labels to show in the legend.
        legend : bool, optional
            Indicates if legend appears on plot.
        set_obs_legend : bool, optional
            Indicates if observations appear on legend.
        cb : bool, optional
            Indicates if colourbar appears on plot.
        zstat : str, optional
            Statistic of the plot.
        speci : str, optional
            Current species.
        labela : str, optional
            Label of first dataset.
        map_extent : list, optional
            Extent of the map.
        chunk_stat : str, optional
            Chunk statistic.
        chunk_resolution : str, optional
            Chunk resolution.
        """

        plot_characteristics = self.canvas_instance.plot_characteristics[plot_type]

        # plotly figures have no matplotlib axes, so the title is set on the figure layout
        if title:
            fig.update_layout(
                title_text=title.replace("\n", "<br>"),
                title_font_size=plot_characteristics["axis_title"]["fontsize"],
                title_x=0.5,
                title_xanchor="center",
                title_xref="paper",
            )

        # axis titles
        if xlabel:
            fig.update_xaxes(
                title_text=xlabel,
                title_font_size=plot_characteristics["xlabel"]["fontsize"],
            )
        if ylabel:
            fig.update_yaxes(
                title_text=ylabel,
                title_font_size=plot_characteristics["ylabel"]["fontsize"],
            )

        # apply the plot options (log axes, ...)
        format_plot_options(fig, plot_options)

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
        Draws the timeseries, see TimeseriesPlotly.make_timeseries.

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

        return self.timeseries.make_timeseries(
            fig,
            networkspeci,
            data_labels,
            plot_characteristics,
            plot_options,
            chunk_stat=chunk_stat,
            chunk_resolution=chunk_resolution,
        )

    def make_map(
        self,
        fig,
        networkspeci,
        plot_characteristics,
        plot_options,
        zstat=None,
        labela="",
        labelb="",
        var=None,
        lat=None,
        lon=None,
        date_range=None,
        map_extent=None,
    ):
        """
        Draws the map, see MapPlotly.make_map.

        Parameters
        ----------
        fig : plotly.graph_objects.Figure
            Figure to plot on.
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        plot_characteristics : dict
            Plot characteristics.
        plot_options : list
            Options to configure plot (not used yet in plotly).
        zstat : str, optional
            Statistic to plot.
        labela : str, optional
            Label of first dataset.
        labelb : str, optional
            Label of second dataset (if defined then a bias plot is made).
        var : np.ndarray, optional
            Gridded model data, by default None (no grid).
        lat : np.ndarray, optional
            Latitudes of the gridded model data, by default None (no grid).
        lon : np.ndarray, optional
            Longitudes of the gridded model data, by default None (no grid).
        date_range : tuple, optional
            Start and end (inclusive) datetimes of period used for station statistics,
            by default None (all loaded period).
        map_extent : array-like, shape (4,), optional
            Extent of the map (not used yet in plotly, which shows all the data).
        """

        return self.map.make_map(
            fig,
            networkspeci,
            plot_characteristics,
            plot_options,
            zstat=zstat,
            labela=labela,
            labelb=labelb,
            var=var,
            lat=lat,
            lon=lon,
            date_range=date_range,
            map_extent=map_extent,
        )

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
        Draws the distribution, see DistributionPlotly.make_distribution.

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
            Statistic parsed from a "distribution-<stat>" plot type, see DistributionPlot.get_data.
        station_statistic_range : tuple of float, optional
            Minimum and maximum of the statistic's own per-station values, see DistributionPlot.get_data.
        """

        return self.distribution.make_distribution(
            fig,
            networkspeci,
            data_labels,
            plot_characteristics,
            plot_options,
            data_range_min=data_range_min,
            data_range_max=data_range_max,
            zstat=zstat,
            station_statistic_range=station_statistic_range,
        )

    def make_table(
        self,
        fig,
        networkspeci,
        data_labels,
        plot_characteristics,
        plot_options,
        zstats=None,
        statsummary=False,
        subsection=None,
        plotting_paradigm=None,
        stats_df=None,
    ):
        """
        Draws the table, see TableTablePlotly.make_table, or with statsummary the statsummary,
        see make_statsummary.

        Parameters
        ----------
        fig : plotly.graph_objects.Figure
            Figure to plot on.
        networkspeci : str or list
            Current networkspeci (e.g. EBAS|sconco3), or the networkspecies to show together.
        data_labels : list
            Data arrays to plot.
        plot_characteristics : dict
            Plot characteristics.
        plot_options : list
            Options to configure plot.
        zstats : list, optional
            Statistics.
        statsummary : boolean, optional
            To make the statsummary instead of the table.
        subsection : str, optional
            Currently active subsection.
        plotting_paradigm : str, optional
            Plotting paradigm (summary or station report).
        stats_df : pandas dataframe, optional
            Dataframe of previously calculated statistics.
        """

        if statsummary:
            return self.make_statsummary(
                fig,
                networkspeci,
                data_labels,
                plot_characteristics,
                plot_options,
                zstats=zstats,
                subsection=subsection,
                plotting_paradigm=plotting_paradigm,
                stats_df=stats_df,
            )

        return self.table.make_table(
            fig,
            networkspeci,
            data_labels,
            plot_characteristics,
            plot_options,
            zstats=zstats,
            subsection=subsection,
            plotting_paradigm=plotting_paradigm,
            stats_df=stats_df,
        )

    def make_statsummary(
        self,
        fig,
        networkspeci,
        data_labels,
        plot_characteristics,
        plot_options,
        zstats=None,
        subsection=None,
        plotting_paradigm=None,
        stats_df=None,
    ):
        """
        Draws the statsummary, see TableStatsummaryPlotly.make_statsummary.

        Parameters
        ----------
        fig : plotly.graph_objects.Figure
            Figure to plot on.
        networkspeci : str or list
            Current networkspeci (e.g. EBAS|sconco3), or the networkspecies to show together.
        data_labels : list
            Data arrays to plot.
        plot_characteristics : dict
            Plot characteristics.
        plot_options : list
            Options to configure plot.
        zstats : list, optional
            Statistics.
        subsection : str, optional
            Currently active subsection.
        plotting_paradigm : str, optional
            Plotting paradigm (summary or station report).
        stats_df : pandas dataframe, optional
            Dataframe of previously calculated statistics.
        """

        return self.statsummary.make_statsummary(
            fig,
            networkspeci,
            data_labels,
            plot_characteristics,
            plot_options,
            zstats=zstats,
            subsection=subsection,
            plotting_paradigm=plotting_paradigm,
            stats_df=stats_df,
        )
