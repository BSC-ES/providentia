""" Data of the statsummary plot, shared by both engines """
import numpy as np

from ...dashboard.components.legend import Legend
from .table import TablePlot


class TableStatsummaryPlot(TablePlot):
    """Statsummary data (one row per data label, one column per statistic); each engine's
    statsummary class inherits it and draws"""

    def get_data(
        self,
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
        Gets the data of the statsummary plot: the cell text, the column labels, the rows
        to merge and the colours of the cells. The drawing is done by make_statsummary in
        each engine's statsummary class (TableStatsummaryMatplotlib, TableStatsummaryPlotly).

        Parameters
        ----------
        networkspeci : str or list
            Current networkspeci (e.g. EBAS|sconco3), or the networkspecies to show together.
        data_labels : list
            Data arrays to plot.
        plot_characteristics : dict
            Plot characteristics.
        plot_options : list
            Options to configure plot. In the dashboard, "multispecies" is added to or
            removed from this same list.
        zstats : list, optional
            Statistics.
        subsection : str, optional
            Currently active subsection.
        plotting_paradigm : str, optional
            Plotting paradigm (summary or station report).
        stats_df : pandas dataframe, optional
            Dataframe of previously calculated statistics.

        Returns
        -------
        stats_df : pandas dataframe
            Rounded statistics, with the networkspecies and subsections columns
            kept only when shown, and the display labels of the data labels.
        col_labels : list
            Column labels.
        networkspecies : list
            Networkspeci of each row, to merge consecutive duplicate cells.
        subsections : list
            Subsection of each row, to merge consecutive duplicate cells.
        cell_colours : numpy array or None
            Colour of each cell, or None if not coloured.
        bias : boolean
            True if the statistics are of the bias.
        """

        stats_df, networkspecies, subsections, bias = self.prepare_stats_df(
            networkspeci,
            data_labels,
            plot_characteristics,
            plot_options,
            zstats,
            True,
            subsection,
            plotting_paradigm,
            stats_df,
        )

        # get number of "empty" cells (without stats) and
        # column labels (hide networkspecies, subsections and data labels)
        empty_cells = len(stats_df.columns) - len(zstats)
        col_labels = [""] * empty_cells + zstats

        # set cell colours
        cell_colours = None
        if "cell_colours" in plot_characteristics:
            if plot_characteristics["cell_colours"]:
                # colour rows
                label_col = empty_cells - 1
                cell_colours = []
                for data_label in stats_df.iloc[:, label_col]:
                    # observations in white background
                    if data_label == self.plotting.read_instance.observations_data_label:
                        colour = "white"
                    # models in legend colour background
                    else:
                        colour = self.plotting.read_instance.plotting_params[data_label]["colour"]
                    row_colours = ["white"] * stats_df.shape[1]
                    row_colours[label_col] = colour
                    cell_colours.append(row_colours)
                cell_colours = np.array(cell_colours, dtype=object)

        # show any renamed display text, after the colour lookups above,
        # which need the real identifiers; the statsummary has data labels as rows
        stats_df["labels"] = [
            Legend.get_display_label(self.plotting.read_instance, data_label)
            for data_label in stats_df["labels"]
        ]

        return stats_df, col_labels, networkspecies, subsections, cell_colours, bias
