""" Table and statsummary plots drawn with plotly """
from matplotlib.colors import to_hex
import plotly.graph_objects as go

from ....plots.table import TablePlot


class TablePlotly(TablePlot):
    """Table and statsummary drawn with plotly, held by PlottingPlotly as self.table"""

    def __init__(self, plotting):
        """
        Initialise the TablePlotly instance.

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
        Renders a table of statistical metrics as a plotly table, with the
        cells or column labels coloured as the data labels.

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
        zstats : list, optional
            Statistics.
        statsummary : boolean, optional
            To indicate if making alternative statistical summary table plot.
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

        (
            stats_df,
            col_labels,
            networkspecies,
            subsections,
            cell_colours,
            col_colours,
            bias,
        ) = self.get_table_data(
            networkspeci,
            data_labels,
            self.plot_characteristics,
            plot_options,
            zstats=zstats,
            statsummary=statsummary,
            subsection=subsection,
            plotting_paradigm=plotting_paradigm,
            stats_df=stats_df,
        )

        # plotly tables are filled column by column, and show values as matplotlib does
        # when written as text
        columns = [[str(value) for value in stats_df[column]] for column in stats_df.columns]

        # plotly cannot merge cells: in the networkspecies and subsections columns (if any),
        # a value repeated in the rows below is left blank instead
        for column, rows in zip(
            ["networkspecies", "subsections"], (networkspecies, subsections)
        ):
            if column in stats_df.columns:
                column_ii = list(stats_df.columns).index(column)
                columns[column_ii] = [
                    "" if (row_ii > 0) and (row == rows[row_ii - 1]) else value
                    for row_ii, (row, value) in enumerate(zip(rows, columns[column_ii]))
                ]

        # model colours are RGB tuples (0-1), which plotly does not accept
        if cell_colours is not None:
            cells_fill = [
                [to_hex(colour) for colour in column] for column in cell_colours.T
            ]
        else:
            cells_fill = "white"
        if col_colours is not None:
            header_fill = [to_hex(colour) for colour in col_colours]
        else:
            header_fill = "white"

        # plotly leaves 80px on the left, right and bottom and 100px on top by default: only the
        # room that the title needs is kept, so that the table takes more of the figure
        self.fig.update_layout(margin=self.plot_characteristics["margin"])

        # plotly sets column widths as shares of the table, which it stretches across the
        # figure: the columns with labels (networkspecies, subsections, data labels), the ones
        # without a header, take the share of their longest text and a little padding, and the
        # columns of statistics all take the same share, that of the longest of them, so the
        # labels take no more room than they need
        text_lengths = [
            max(len(str(text)) for text in [label, *column])
            for label, column in zip(col_labels, columns)
        ]
        stats_width = max(
            (length for length, label in zip(text_lengths, col_labels) if label), default=0
        )
        column_widths = [
            stats_width if label else length + self.plot_characteristics["label_padding"]
            for length, label in zip(text_lengths, col_labels)
        ]

        self.fig.add_trace(
            go.Table(
                columnwidth=column_widths,
                header=dict(
                    values=col_labels,
                    fill_color=header_fill,
                    line_color="black",
                    font_size=self.plot_characteristics["fontsize"],
                    align="center",
                    # the same height for the header and the rows, which plotly makes taller
                    height=self.plot_characteristics["row_height"],
                ),
                cells=dict(
                    values=columns,
                    fill_color=cells_fill,
                    line_color="black",
                    font_size=self.plot_characteristics["fontsize"],
                    align="center",
                    # the same height for the header and the rows, which plotly makes taller
                    height=self.plot_characteristics["row_height"],
                ),
            )
        )
