""" Table plot drawn with plotly """
from ....plots.table_table import TableTablePlot
from .table import TablePlotly


class TableTablePlotly(TableTablePlot, TablePlotly):
    """Table plot drawn with plotly, held by PlottingPlotly as self.table"""

    def make_table(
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
        Renders a table of a statistic per data label (columns) as a plotly table, with the column labels coloured as the data labels.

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

        # keep the figure drawn on and its characteristics for the methods called on this plot afterwards
        self.fig = fig
        self.plot_characteristics = plot_characteristics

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

        self.draw_table(stats_df, col_labels, networkspecies, subsections, col_colours=col_colours)
