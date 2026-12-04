""" Table plot drawn with matplotlib """
from ....plots.table_table import TableTablePlot
from .table import TableMatplotlib


class TableTableMatplotlib(TableTablePlot, TableMatplotlib):
    """Table plot drawn with matplotlib, held by PlottingMatplotlib as self.table"""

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
        Constructs a formatted table of a statistic per data label (columns), with merged cells and the column labels coloured as the data labels.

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

        stats_df, col_labels, networkspecies, subsections, col_colours, bias = self.get_data(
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
            stats_df, col_labels, networkspecies, subsections, col_colours=col_colours
        )

        # track plot elements
        if self.plotting.read_instance.mode not in ["report"]:
            self.plotting.track_plot_elements(
                self.plotting.read_instance.observations_data_label,
                "table",
                "plot",
                [table],
                bias=bias,
            )
