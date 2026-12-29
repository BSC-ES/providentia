import matplotlib
import matplotlib.gridspec as gridspec
from matplotlib.offsetbox import AnchoredOffsetbox
import matplotlib.pyplot as plt
import mpl_toolkits.axisartist.floating_axes as fa

from .plot_formatting import (
    format_axis,
    harmonise_xy_lims_paradigm,
    set_axis_label,
    set_axis_title,
)
from .plot_options import format_plot_options
from ...plotting import Plotting
from .plots.timeseries import TimeseriesMatplotlib
from .plots.map import MapMatplotlib
from .plots.distribution import DistributionMatplotlib
from .plots.table_statsummary import TableStatsummaryMatplotlib
from .plots.table_table import TableTableMatplotlib
from .plots.fairmode_statsummary import FairmodeStatsummaryMatplotlib
from .plots.contingency_table import ContingencyTableMatplotlib
from .plots.scatter import ScatterMatplotlib
from .plots.metadata import MetadataMatplotlib
from .plots.boxplot import BoxplotMatplotlib
from .plots.histogram import HistogramMatplotlib
from .plots.periodic_stat import PeriodicStatisticMatplotlib
from .plots.periodic_violin import PeriodicViolinMatplotlib
from .plots.taylor import TaylorMatplotlib
from .plots.fairmode_target import FairmodeTargetMatplotlib
from .plots.table_heatmap import TableHeatmapMatplotlib
from ....warnings_prv import show_message


class PlottingMatplotlib(Plotting):
    """Class for plotting with matplotlib: PyQt dashboard (desktop app), report and library"""

    def __init__(self, read_instance=None, canvas_instance=None):
        """
        Initialise the PlottingMatplotlib instance.

        Parameters
        ----------
        read_instance : object, optional
            The data management instance containing configuration and raw data.
        canvas_instance : object, optional
            The instance that holds the plot characteristics and the selected data.
        """

        super().__init__(read_instance=read_instance, canvas_instance=canvas_instance)

        # each plot moved to plots/ is drawn by its own object, reached through make_<plot> below
        self.timeseries = TimeseriesMatplotlib(self)
        self.map = MapMatplotlib(self)
        self.distribution = DistributionMatplotlib(self)
        self.table = TableTableMatplotlib(self)
        self.statsummary = TableStatsummaryMatplotlib(self)
        self.fairmode_statsummary = FairmodeStatsummaryMatplotlib(self)
        self.contingencytable = ContingencyTableMatplotlib(self)
        self.scatter = ScatterMatplotlib(self)
        self.metadata = MetadataMatplotlib(self)
        self.boxplot = BoxplotMatplotlib(self)
        self.histogram = HistogramMatplotlib(self)
        self.periodic = PeriodicStatisticMatplotlib(self)
        self.periodic_violin = PeriodicViolinMatplotlib(self)
        self.taylor = TaylorMatplotlib(self)
        self.fairmode_target = FairmodeTargetMatplotlib(self)
        self.heatmap = TableHeatmapMatplotlib(self)

    def create_figure(
        self, plot_type, base_plot_type, networkspeci, width=None, height=None, legend=True
    ):
        """
        Creates the matplotlib figure and axes of a library plot.

        Parameters
        ----------
        plot_type : str
            Plot type, with its options (e.g. timeseries_bias).
        base_plot_type : str
            Plot type without options (e.g. timeseries).
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        width : float, optional
            Width of the figure, by default None (the one in the plot characteristics).
        height : float, optional
            Height of the figure, by default None (the one in the plot characteristics).
        legend : bool, optional
            Not used, as the legend of matplotlib figures is made apart.

        Returns
        -------
        fig : matplotlib.figure.Figure
            Figure.
        relevant_ax : object
            Axis to plot on (a dictionary of axes per temporal resolution for periodic plots,
            a list of axes for fairmode-statsummary).
        main_gs : matplotlib.gridspec.GridSpec
            Grid of the figure: the plot is in its first row, the second is left for the legend.
        """

        plot_characteristics = self.canvas_instance.plot_characteristics

        if (width is not None) and (height is not None):
            fig = plt.figure(figsize=(width, height))
        else:
            msg = "Width and/or height have not been passed. The default values will be set."
            show_message(self.read_instance, msg)
            fig = plt.figure(figsize=plot_characteristics[plot_type]["figsize"])

        # create axes
        main_gs = gridspec.GridSpec(
            2, 1, **plot_characteristics[plot_type]["main_gs"]
        )
        if base_plot_type == "map":
            ax = fig.add_subplot(main_gs[0], projection=self.canvas_instance.plotcrs)
        elif base_plot_type == "taylor":
            reference_stddev = 7.5
            ghelper = self.taylor.get_grid_helper(
                reference_stddev, plot_characteristics[plot_type]
            )
            ax = fig.add_subplot(
                main_gs[0], axes_class=fa.FloatingAxes, grid_helper=ghelper
            )
        elif base_plot_type == "fairmode-statsummary":
            # get current species
            speci = networkspeci.split("|")[1]

            # get number of rows and columns
            ncols = 4
            nrows = 8 if speci in ["sconco3", "sconcno2", "pm10"] else 7

            # create gridspec and add it to a list
            gs = gridspec.GridSpecFromSubplotSpec(
                nrows,
                ncols,
                subplot_spec=main_gs[0],
                **plot_characteristics["fairmode-statsummary"]["gridspec_kw"],
            )
            ax = [fig.add_subplot(gs[i, j]) for i in range(nrows) for j in range(ncols)]
        else:
            ax = fig.add_subplot(main_gs[0])

        if base_plot_type in ["periodic", "periodic-violin"]:
            gs = gridspec.GridSpecFromSubplotSpec(
                100, 100, subplot_spec=ax.get_subplotspec()
            )
            grid_dict = dict()
            grid_dict["hour"] = fig.add_subplot(gs[:46, :])
            grid_dict["dayofweek"] = fig.add_subplot(gs[54:, 64:])
            grid_dict["month"] = fig.add_subplot(gs[54:, :62])
            ax.spines["top"].set_color("none")
            ax.spines["bottom"].set_color("none")
            ax.spines["left"].set_color("none")
            ax.spines["right"].set_color("none")
            ax.tick_params(
                labelcolor="w", top=False, bottom=False, left=False, right=False
            )
            relevant_ax = grid_dict
        else:
            relevant_ax = ax

        # adjust margings and subplot spacing if defined
        if "subplots_adjust" in plot_characteristics[plot_type]:
            fig.subplots_adjust(
                **plot_characteristics[plot_type]["subplots_adjust"]
            )

        return fig, relevant_ax, main_gs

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
        labela="",
        map_extent=None,
        chunk_stat=None,
        chunk_resolution=None,
    ):
        """
        Sets the title and the axis labels of a library plot, formats its axes and adds its
        legend and colourbar. It is only for the library, whose legend and colourbar methods
        it calls.

        Parameters
        ----------
        fig : matplotlib.figure.Figure
            Figure of the plot.
        relevant_ax : object
            Axis of the plot.
        main_gs : matplotlib.gridspec.GridSpec
            Grid of the figure, whose second row is for the legend.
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

        # overwrite passed title, xlabels and ylabels
        if title:
            set_axis_title(self.read_instance, relevant_ax, title, plot_characteristics)
        if xlabel:
            set_axis_label(relevant_ax, "x", xlabel, plot_characteristics)
        if ylabel:
            set_axis_label(relevant_ax, "y", ylabel, plot_characteristics)

        # format plot axis/axes
        format_axis(
            self.read_instance,
            self.canvas_instance,
            relevant_ax,
            base_plot_type,
            plot_characteristics,
            map_extent=map_extent,
        )

        # format plot options
        format_plot_options(
            self.read_instance,
            self.canvas_instance,
            relevant_ax,
            [relevant_data_labels],
            networkspeci,
            base_plot_type,
            plot_type,
            plot_options,
            map_extent=map_extent,
            chunk_stat=chunk_stat,
            chunk_resolution=chunk_resolution,
        )

        # handle harmonisation of axes
        if base_plot_type == "scatter":
            harmonise_xy_lims_paradigm(
                self.read_instance,
                self.canvas_instance,
                relevant_ax,
                base_plot_type,
                plot_characteristics,
                plot_options,
                relim=True,
            )
        elif base_plot_type not in [
            "legend",
            "metadata",
            "map",
            "taylor",
            "fairmode-statsummary",
        ]:
            harmonise_xy_lims_paradigm(
                self.read_instance,
                self.canvas_instance,
                relevant_ax,
                base_plot_type,
                plot_characteristics,
                plot_options,
                relim=True,
                autoscale=True,
            )

        # make legend (embedded on plot axis)
        if (legend) & (base_plot_type != "legend"):
            if "legend" in plot_characteristics:
                # only make map legend in 'domain' plot option is a active
                # also remove observations from legend
                valid_legend = True
                if base_plot_type == "map":
                    if "domain" in plot_options:
                        set_obs_legend = False
                    else:
                        valid_legend = False

                if valid_legend:
                    legend_handles = self.canvas_instance.legend(
                        plot_type, data_labels=legend_data_labels, set_obs=set_obs_legend,
                        map_grid_data_label=labela if base_plot_type == "map" else None,
                    )
                    legend_ax = fig.add_subplot(main_gs[1])
                    legend_ax.axis("off")
                    legend_ax.legend(**legend_handles)

        # make colourbar (embedded on plot axis)
        if "cb" in plot_characteristics:
            label_units = (
                self.read_instance.multispecies_units
                if ("multispecies" in plot_options)
                and (self.read_instance.multispecies_units not in [None, ""])
                else None
            )
            cb_ax = self.canvas_instance.colourbar(
                fig,
                relevant_ax,
                zstat,
                networkspeci,
                plot_type,
                label_units=label_units,
            )
            # hide colourbar if requested, we still need to create it to get the correct cmap / bounds in the maps
            if not cb:
                cb_ax.set_visible(False)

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
        Draws the timeseries, see TimeseriesMatplotlib.make_timeseries.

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

        return self.timeseries.make_timeseries(
            relevant_axis,
            networkspeci,
            data_labels,
            plot_characteristics,
            plot_options,
            chunk_stat=chunk_stat,
            chunk_resolution=chunk_resolution,
        )

    def make_map(
        self,
        relevant_axis,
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
        Draws the map, see MapMatplotlib.make_map.

        Parameters
        ----------
        relevant_axis : object
            Axis to plot on.
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        plot_characteristics : dict
            Plot characteristics.
        plot_options : list
            Options to configure plot.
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
            Extent the map will be shown at, used to size the markers against
            the stations that will actually be on show.
        """

        return self.map.make_map(
            relevant_axis,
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
        Draws the distribution, see DistributionMatplotlib.make_distribution.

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
            see DistributionPlot.get_data.
        station_statistic_range : tuple of float, optional
            Minimum and maximum of the statistic's own per-station values, see DistributionPlot.get_data.
        """

        return self.distribution.make_distribution(
            relevant_axis,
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
        relevant_axis,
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
        Draws the table, see TableTableMatplotlib.make_table.

        Parameters
        ----------
        relevant_axis : object
            Axis to plot on.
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

        return self.table.make_table(
            relevant_axis,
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
        relevant_axis,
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
        Draws the statsummary, see TableStatsummaryMatplotlib.make_statsummary.

        Parameters
        ----------
        relevant_axis : object
            Axis to plot on.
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
            relevant_axis,
            networkspeci,
            data_labels,
            plot_characteristics,
            plot_options,
            zstats=zstats,
            subsection=subsection,
            plotting_paradigm=plotting_paradigm,
            stats_df=stats_df,
        )

    def make_fairmode_statsummary(
        self,
        relevant_axis,
        networkspeci,
        data_labels,
        plot_characteristics,
        plot_options,
    ):
        """
        Draws the FAIRMODE statsummary, see FairmodeStatsummaryMatplotlib.make_fairmode_statsummary.

        Parameters
        ----------
        relevant_axis : list
            Axes to plot on, four per row of the summary.
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        data_labels : list
            Data arrays to plot.
        plot_characteristics : dict
            Plot characteristics.
        plot_options : list
            Options to configure plot.
        """

        return self.fairmode_statsummary.make_fairmode_statsummary(
            relevant_axis,
            networkspeci,
            data_labels,
            plot_characteristics,
            plot_options,
        )

    def make_contingencytable(
        self,
        relevant_axis,
        networkspeci,
        data_labels,
        plot_characteristics,
        plot_options,
    ):
        """
        Draws the contingency table or the Gerrity score table, see ContingencyTableMatplotlib.make_contingencytable.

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

        return self.contingencytable.make_contingencytable(
            relevant_axis,
            networkspeci,
            data_labels,
            plot_characteristics,
            plot_options,
        )

    def make_scatter(
        self,
        relevant_axis,
        networkspeci,
        data_labels,
        plot_characteristics,
        plot_options,
    ):
        """
        Draws the scatter plot, see ScatterMatplotlib.make_scatter.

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

        return self.scatter.make_scatter(
            relevant_axis,
            networkspeci,
            data_labels,
            plot_characteristics,
            plot_options,
        )

    def make_metadata(
        self,
        relevant_axis,
        networkspeci,
        data_labels,
        plot_characteristics,
        plot_options,
    ):
        """
        Draws the metadata plot, see MetadataMatplotlib.make_metadata.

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

        return self.metadata.make_metadata(
            relevant_axis,
            networkspeci,
            data_labels,
            plot_characteristics,
            plot_options,
        )

    def make_boxplot(
        self,
        relevant_axis,
        networkspeci,
        data_labels,
        plot_characteristics,
        plot_options,
    ):
        """
        Draws the boxplot, see BoxplotMatplotlib.make_boxplot.

        Parameters
        ----------
        relevant_axis : object
            Axis to plot on.
        networkspeci : str or list
            Current networkspeci (e.g. EBAS|sconco3), or the networkspecies shown together.
        data_labels : list
            Data arrays to plot.
        plot_characteristics : dict
            Plot characteristics.
        plot_options : list
            Options to configure plot.
        """

        return self.boxplot.make_boxplot(
            relevant_axis,
            networkspeci,
            data_labels,
            plot_characteristics,
            plot_options,
        )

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
        Draws the histogram, see HistogramMatplotlib.make_histogram.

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
            Number of bins, shared by every subsection of a report.
        zstat : str, optional
            Statistic parsed from a "histogram-<stat>" plot type.
        station_statistic_range : tuple of float, optional
            Range of the statistic's own per-station values, shared by every subsection of a report.
        """

        return self.histogram.make_histogram(
            relevant_axis,
            networkspeci,
            data_labels,
            plot_characteristics,
            plot_options,
            data_range_min=data_range_min,
            data_range_max=data_range_max,
            n_bins=n_bins,
            zstat=zstat,
            station_statistic_range=station_statistic_range,
        )

    def make_periodic(
        self,
        relevant_axis,
        networkspeci,
        data_labels,
        plot_characteristics,
        plot_options,
        zstat=None,
    ):
        """
        Draws the periodic statistic (see PeriodicStatisticMatplotlib.make_periodic) or the
        periodic violin (see PeriodicViolinMatplotlib.make_periodic).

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
        zstat : str, optional
            Statistic to plot; the periodic violin when not given.
        """

        # the periodic violin when there is no statistic
        if zstat is None:
            return self.periodic_violin.make_periodic(
                relevant_axis,
                networkspeci,
                data_labels,
                plot_characteristics,
                plot_options,
            )
        return self.periodic.make_periodic(
            relevant_axis,
            networkspeci,
            data_labels,
            plot_characteristics,
            plot_options,
            zstat,
        )

    def make_taylor(
        self,
        relevant_axis,
        networkspeci,
        data_labels,
        plot_characteristics,
        plot_options,
        zstat,
        stddev_max=None,
    ):
        """
        Draws the Taylor diagram, see TaylorMatplotlib.make_taylor.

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
        zstat : str
            Statistic.
        stddev_max : float, optional
            Maximum standard deviation.

        Returns
        -------
        bool
            Returns True upon successful completion of the plot.
        """

        return self.taylor.make_taylor(
            relevant_axis,
            networkspeci,
            data_labels,
            plot_characteristics,
            plot_options,
            zstat,
            stddev_max=stddev_max,
        )

    def make_fairmode_target(
        self,
        relevant_axis,
        networkspeci,
        data_labels,
        plot_characteristics,
        plot_options,
    ):
        """
        Draws the FAIRMODE target plot, see FairmodeTargetMatplotlib.make_fairmode_target.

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

        return self.fairmode_target.make_fairmode_target(
            relevant_axis,
            networkspeci,
            data_labels,
            plot_characteristics,
            plot_options,
        )

    def make_heatmap(
        self,
        relevant_axis,
        networkspeci,
        data_labels,
        plot_characteristics,
        plot_options,
        zstat=None,
        subsection=None,
        plotting_paradigm=None,
        stats_df=None,
    ):
        """
        Draws the heatmap, see TableHeatmapMatplotlib.make_heatmap.

        Parameters
        ----------
        relevant_axis : object
            Axis to plot on.
        networkspeci : str or list
            Current networkspeci (e.g. EBAS|sconco3), or the networkspecies shown together.
        data_labels : list
            Data arrays to plot.
        plot_characteristics : dict
            Plot characteristics.
        plot_options : list
            Options to configure plot.
        zstat : str, optional
            Statistic.
        subsection : str, optional
            Currently active subsection.
        plotting_paradigm : str, optional
            Plotting paradigm (summary or station report).
        stats_df : pandas dataframe, optional
            Dataframe of previously calculated statistics.
        """

        return self.heatmap.make_heatmap(
            relevant_axis,
            networkspeci,
            data_labels,
            plot_characteristics,
            plot_options,
            zstat=zstat,
            subsection=subsection,
            plotting_paradigm=plotting_paradigm,
            stats_df=stats_df,
        )

    def remove_axis_objects(
        self, ax_elements, elements_to_skip=None, types_to_remove=None
    ):
        """
        Remove objects (artists, lines, collections, patches) from axis
        """

        # define default argument mutables
        if elements_to_skip is None:
            elements_to_skip = []
        if types_to_remove is None:
            types_to_remove = []

        # put elements from dicts in lists for periodic plots
        if isinstance(elements_to_skip, dict):
            elements_to_skip = list(elements_to_skip.values())

        # it is not possible to remove the elements directly with index from a FeatureArtist
        # first we need to find the indices of the elements to be removed and remove them
        # by index one by one (sorting is needed)
        inds_to_remove = []
        for element_ii, element in enumerate(ax_elements):
            if element not in elements_to_skip:
                if len(types_to_remove) > 0:
                    if isinstance(element, tuple(types_to_remove)):
                        inds_to_remove.append(element_ii)
                else:
                    inds_to_remove.append(element_ii)

        # remove
        for element_ii in sorted(inds_to_remove, reverse=True):
            ax_elements[element_ii].remove()

        return None

    def remove_axis_elements(self, ax, plot_type):
        """
        Remove all plotted axis elements
        """

        # get appropriate axes for nested axes
        axs_to_remove = []
        if isinstance(ax, dict):
            axs_to_remove = list(ax.values())
        elif isinstance(ax, list):
            axs_to_remove = ax
        else:
            if plot_type == "taylor":
                axs_to_remove.append(self.taylor_polar_relevant_axis)
            axs_to_remove.append(ax)

        # iterate through axes
        for ax_to_remove in axs_to_remove:
            # remove all plotted axis elements
            if plot_type == "legend":
                leg = ax_to_remove.get_legend()
                if leg:
                    leg.remove()

            elif plot_type == "map":
                self.remove_axis_objects(
                    ax_to_remove.artists, types_to_remove=[AnchoredOffsetbox]
                )
                # PathCollection corresponds to the scatter
                # QuadMesh corresponds to the pcolormesh from the gridded model
                self.remove_axis_objects(
                    ax_to_remove.collections,
                    types_to_remove=[matplotlib.collections.PathCollection,
                                     matplotlib.collections.QuadMesh],
                )
                # # TODO: Put line collection back into place when we turn on the auto_update in gridlines
                # self.remove_axis_objects(ax_to_remove.collections, types_to_remove=[matplotlib.collections.PathCollection],
                #                                                                     matplotlib.collections.LineCollection])

            elif plot_type == "cb":
                for objects in [ax_to_remove.artists, ax_to_remove.collections]:
                    self.remove_axis_objects(objects)

            elif plot_type == "timeseries":
                for objects in [ax_to_remove.lines, ax_to_remove.artists]:
                    self.remove_axis_objects(objects)

            elif plot_type == "periodic":
                for objects in [ax_to_remove.lines, ax_to_remove.artists]:
                    self.remove_axis_objects(objects)

            elif plot_type == "periodic-violin":
                for objects in [
                    ax_to_remove.lines,
                    ax_to_remove.artists,
                    ax_to_remove.collections,
                ]:
                    self.remove_axis_objects(objects)

            elif plot_type == "metadata":
                self.remove_axis_objects(ax_to_remove.texts)

            elif plot_type in ["distribution", "histogram"]:
                for objects in [ax_to_remove.lines, ax_to_remove.artists]:
                    self.remove_axis_objects(objects)

            elif plot_type in ["statsummary", "contingencytable", "table"]:
                self.remove_axis_objects(ax_to_remove.tables)

            elif plot_type in ["taylor", "scatter"]:
                for objects in [ax_to_remove.lines, ax_to_remove.artists]:
                    self.remove_axis_objects(objects)

            elif plot_type in ["boxplot"]:
                for objects in [
                    ax_to_remove.artists,
                    ax_to_remove.patches,
                    ax_to_remove.lines,
                ]:
                    self.remove_axis_objects(objects)

            elif plot_type == "fairmode-target":
                for objects in [
                    ax_to_remove.lines,
                    ax_to_remove.artists,
                    ax_to_remove.patches,
                    ax_to_remove.texts,
                ]:
                    self.remove_axis_objects(objects)

            elif plot_type == "fairmode-statsummary":
                self.remove_axis_objects(ax_to_remove.lines)

            elif plot_type == "heatmap":
                for objects in [
                    ax_to_remove.texts,
                    ax_to_remove.collections
                ]:
                    self.remove_axis_objects(objects)

        # remove tracked plot elements
        if plot_type in self.canvas_instance.plot_elements:
            self.canvas_instance.plot_elements[plot_type]["absolute"] = {}
            if "bias" in self.canvas_instance.plot_elements[plot_type]:
                del self.canvas_instance.plot_elements[plot_type]["bias"]

        return None

    def get_line_hover_values(self, plot_type, line_name, annotation_index):
        """
        Values of the dashboard's hover box of a plot drawn as lines, at the hovered point:
        the data labels shown (not the observations of a bias plot, nor a cleared label), the
        first of their lines, from which each plot reads the value of its title, and the value
        of each data label.

        Parameters
        ----------
        plot_type : str
            Plot hovered, as plot_elements holds it (e.g. periodic-violin).
        line_name : str
            Name the plot's lines are kept under in plot_elements (e.g. plot, plot_hour).
        annotation_index : dict
            Dictionary containing the index of the hovered point

        Returns
        -------
        tuple or None
            Data labels (list), first line (matplotlib Line2D) and values (list, one per data
            label), or None when no line is shown
        """

        active = self.canvas_instance.plot_elements[plot_type]["active"]

        data_labels = []
        values = []
        for data_label in self.canvas_instance.plot_elements["data_labels_active"]:
            # skip observations for bias plot
            if (
                active == "bias"
                and data_label == self.read_instance.observations_data_label
            ):
                continue

            # do not annotate if plot is cleared
            if data_label not in self.canvas_instance.plot_elements[plot_type][active].keys():
                continue

            line = self.canvas_instance.plot_elements[plot_type][active][data_label][
                line_name
            ][0]
            if not data_labels:
                first_line = line
            data_labels.append(data_label)
            values.append(line.get_ydata()[annotation_index["ind"][0]])

        if not data_labels:
            return None

        return data_labels, first_line, values
