""" Statsummary plot drawn with matplotlib """
from ....plots.table_statsummary import TableStatsummaryPlot
from .table import TableMatplotlib


class TableStatsummaryMatplotlib(TableStatsummaryPlot, TableMatplotlib):
    """Statsummary plot drawn with matplotlib, held by PlottingMatplotlib as self.statsummary"""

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
        Constructs a formatted table of several statistics (columns) per data label (rows), with merged cells and the data label cells coloured as the data labels.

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

        # keep the axis drawn on and its characteristics for the methods called on this plot afterwards
        self.ax = relevant_axis
        self.plot_characteristics = plot_characteristics

        # turn off axis to make table
        self.ax.axis("off")

        stats_df, col_labels, networkspecies, subsections, cell_colours, bias = self.get_data(
            networkspeci,
            data_labels,
            self.plot_characteristics,
            plot_options,
            zstats=zstats,
            subsection=subsection,
            plotting_paradigm=plotting_paradigm,
            stats_df=stats_df,
        )

        table = self.draw_table(
            stats_df, col_labels, networkspecies, subsections, cell_colours=cell_colours
        )

        # track plot elements
        if self.plotting.read_instance.mode not in ["report"]:
            self.plotting.track_plot_elements(
                self.plotting.read_instance.observations_data_label,
                "statsummary",
                "plot",
                [table],
                bias=bias,
            )
