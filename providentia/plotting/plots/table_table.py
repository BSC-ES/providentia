""" Data of the table plot, shared by both engines """
from ...dashboard.components.legend import Legend
from .table import TablePlot


class TableTablePlot(TablePlot):
    """Table data (one column per data label); each engine's table class inherits it and draws"""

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
        Gets the data of the table plot: the cell text, the column labels, the rows to
        merge and the colours of the column labels. The drawing is done by make_table in
        each engine's table class (TableTableMatplotlib, TableTablePlotly).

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
            kept only when shown.
        col_labels : list
            Column labels, with the display labels of the data labels.
        networkspecies : list
            Networkspeci of each row, to merge consecutive duplicate cells.
        subsections : list
            Subsection of each row, to merge consecutive duplicate cells.
        col_colours : list or None
            Colour of each column label, or None if not coloured.
        bias : boolean
            True if the statistics are of the bias.
        """

        stats_df, networkspecies, subsections, bias = self.prepare_stats_df(
            networkspeci,
            data_labels,
            plot_characteristics,
            plot_options,
            zstats,
            False,
            subsection,
            plotting_paradigm,
            stats_df,
        )

        # get number of "empty" cells (without stats) and
        # column labels (hide networkspecies, subsections and data labels)
        empty_cells = len(stats_df.columns) - len(data_labels)

        # set column colours
        col_colours = None
        if "col_colours" in plot_characteristics:
            if plot_characteristics["col_colours"]:
                col_colours = []
                for data_label in data_labels:
                    # observations in white
                    if data_label == self.plotting.read_instance.observations_data_label:
                        colour = "white"
                    # models in legend colors
                    else:
                        colour = self.plotting.read_instance.plotting_params[data_label][
                            "colour"
                        ]
                    col_colours.extend([colour])
                col_colours = ["white"] * empty_cells + col_colours

        # show any renamed display text, after the colour lookups above,
        # which need the real identifiers; the table has data labels as columns
        col_labels = [""] * empty_cells + [
            Legend.get_display_label(self.plotting.read_instance, data_label)
            for data_label in data_labels
        ]

        return stats_df, col_labels, networkspecies, subsections, col_colours, bias
