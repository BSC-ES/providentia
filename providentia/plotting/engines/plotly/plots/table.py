""" Table plots (table and statsummary) drawn with plotly """
from matplotlib.backends.backend_agg import RendererAgg
from matplotlib.colors import to_hex
from matplotlib.font_manager import FontProperties
from matplotlib.table import Cell, Table
import plotly.graph_objects as go

from ....plots.table import TablePlot


class TablePlotly(TablePlot):
    """Drawing shared by the table plots with plotly; TableTablePlotly and
    TableStatsummaryPlotly inherit it"""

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

    def draw_table(
        self, stats_df, col_labels, networkspecies, subsections, cell_colours=None, col_colours=None
    ):
        """
        Draws a table of statistics on self.fig as a plotly table, with the networkspecies
        and subsections left blank where they repeat (plotly cannot merge cells).

        Parameters
        ----------
        stats_df : pandas dataframe
            Statistics to show, as get_data returns them.
        col_labels : list
            Column labels.
        networkspecies : list
            Networkspeci of each row.
        subsections : list
            Subsection of each row.
        cell_colours : numpy array, optional
            Colour of each cell.
        col_colours : list, optional
            Colour of each column label.
        """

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

        # make table not stretched across the figure with each column as wide as its widest text
        dpi = 100
        renderer = RendererAgg(1, 1, dpi)
        font = FontProperties(family="DejaVu Sans", size=self.plot_characteristics["fontsize"])
        column_widths = [
            max(
                renderer.get_text_width_height_descent(str(text), font, ismath=False)[0]
                for text in [label, *column]
            )
            * (1 + 2 * Cell.PAD)
            for label, column in zip(col_labels, columns)
        ]
        # in whole pixels: plotly rounds the figure's height to a pixel and floors the table's,
        # so rows of a fraction of a pixel overflow it by less than a pixel, and it scrolls
        row_height = round(
            Table.FONTSIZE / 72 * dpi * 1.2 * self.plot_characteristics["cell_height"]
        )
        margin = self.plot_characteristics["margin"]
        self.fig.update_layout(
            autosize=False,
            width=sum(column_widths) + margin["l"] + margin["r"],
            # 1 px more than the rows: plotly clips the table at its height, which cut the
            # bottom border of the last row in half
            height=row_height * (len(stats_df) + 1) + margin["t"] + margin["b"] + 1,
            # the largest font, in pixels as the table's font, that a page may scale the table
            # to (ines-providentia's table_fit.js); a notebook draws the figure at its own size
            meta={"max_fontsize": self.plot_characteristics["max_fontsize"] / 72 * dpi},
        )
        # the font in points, as matplotlib's, drawn in pixels at the same dpi; the browser
        # draws DejaVu Sans, which the widths were measured with, when it has it
        text_font = dict(
            family="DejaVu Sans, Verdana, sans-serif",
            size=self.plot_characteristics["fontsize"] / 72 * dpi,
        )

        self.fig.add_trace(
            go.Table(
                columnwidth=column_widths,
                header=dict(
                    values=col_labels,
                    fill_color=header_fill,
                    line_color=self.plot_characteristics["line_color"],
                    font=text_font,
                    align="center",
                    # the same height for the header and the rows, which plotly makes taller
                    height=row_height,
                ),
                cells=dict(
                    values=columns,
                    fill_color=cells_fill,
                    line_color=self.plot_characteristics["line_color"],
                    font=text_font,
                    align="center",
                    # the same height for the header and the rows, which plotly makes taller
                    height=row_height,
                ),
            )
        )
