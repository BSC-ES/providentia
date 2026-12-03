""" Table and statsummary plots drawn with matplotlib """
from itertools import groupby

from matplotlib import transforms
import numpy as np

from ....plots.table import TablePlot


class TableMatplotlib(TablePlot):
    """Table and statsummary drawn with matplotlib, held by PlottingMatplotlib as self.table"""

    def __init__(self, plotting):
        """
        Initialise the TableMatplotlib instance.

        Parameters
        ----------
        plotting : object
            The plotting instance (PlottingMatplotlib) that holds this object.
        """

        super().__init__(plotting)

        # axis the plot was last drawn on and its characteristics, set by the drawing method,
        # so that the methods called on that plot afterwards do not need them passed
        self.ax = None
        self.plot_characteristics = None

    def make_table(
        self,
        relevant_axis,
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
        Constructs a formatted table of statistical metrics, featuring merged cells and dynamic colour-coding.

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

        # keep the axis drawn on and its characteristics for the methods called on this plot afterwards
        self.ax = relevant_axis
        self.plot_characteristics = plot_characteristics

        # turn off axis to make table
        self.ax.axis("off")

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

        # add the cell or column colours, if any, to the table arguments
        if cell_colours is not None:
            self.plot_characteristics["plot"]["cellColours"] = cell_colours
        if col_colours is not None:
            self.plot_characteristics["plot"]["colColours"] = col_colours

        # make table
        table = self.ax.table(
            cellText=stats_df.values,
            colLabels=col_labels,
            **self.plot_characteristics["plot"],
        )

        # merge cells in networkspecies and subsections columns (if any)
        column_ii = 0
        for column, rows in zip(
            ["networkspecies", "subsections"], (networkspecies, subsections)
        ):
            if column in stats_df.columns:
                # count consecutive duplicates
                count_dups = [sum(1 for _ in group) for _, group in groupby(rows)]

                # merge cells that have consecutive duplicates
                current_row = 0
                for count_ii, count in enumerate(count_dups):
                    cells_to_merge = [
                        (current_row + i, column_ii) for i in range(1, count + 1)
                    ]
                    self.merge_cells(table, cells_to_merge)
                    current_row += count
                column_ii += 1

        # adjust cell height
        if "cell_height" in self.plot_characteristics:
            table.scale(1, self.plot_characteristics["cell_height"])

        # adjust fontsize
        if "fontsize" in self.plot_characteristics:
            table.auto_set_font_size(False)
            table.set_fontsize(self.plot_characteristics["fontsize"])
            table.auto_set_column_width(np.arange(-1, len(col_labels) + 1))

        # track plot elements
        if self.plotting.read_instance.mode not in ["report"]:
            if statsummary:
                self.plotting.track_plot_elements(
                    self.plotting.read_instance.observations_data_label,
                    "statsummary",
                    "plot",
                    [table],
                    bias=bias,
                )
            else:
                self.plotting.track_plot_elements(
                    self.plotting.read_instance.observations_data_label,
                    "table",
                    "plot",
                    [table],
                    bias=bias,
                )

    def merge_cells(self, table, cells, visibility=False):
        """
        Merge cells in a matplotlib Table.
        Reference: https://stackoverflow.com/a/53819765/12684122

        Parameters
        ----------
        table : matplotlib.Table
            The table object containing the cells.
        cells : list of tuple
            List of table coordinates to merge, e.g. [(0, 1), (0, 0), (0, 2)].
        visibility : bool
            Whether we want to show or hide the texts in the cells other than 0.
        """

        cells_array = [np.asarray(c) for c in cells]
        h = np.array(
            [cells_array[i + 1][0] - cells_array[i][0] for i in range(len(cells_array) - 1)]
        )
        v = np.array(
            [cells_array[i + 1][1] - cells_array[i][1] for i in range(len(cells_array) - 1)]
        )

        # if it's a horizontal merge, all values for `h` are 0
        if not np.any(h):
            # sort by horizontal coord
            cells = np.array(sorted(list(cells), key=lambda v: v[1]))
            edges = ["BTL"] + ["BT" for i in range(len(cells) - 2)] + ["BTR"]
        elif not np.any(v):
            cells = np.array(sorted(list(cells), key=lambda h: h[0]))
            edges = ["TRL"] + ["RL" for i in range(len(cells) - 2)] + ["BRL"]
        else:
            raise ValueError("Only horizontal and vertical merges allowed")

        for cell, e in zip(cells, edges):
            table[cell[0], cell[1]].visible_edges = e

        txts = [table[cell[0], cell[1]].get_text() for cell in cells]
        tpos = [np.array(t.get_position()) for t in txts]

        # transpose the text of the left cell
        trans = (tpos[-1] - tpos[0]) / 2

        # didn't had to check for ha because I only want ha='center'
        txts[0].set_transform(transforms.Affine2D().translate(*trans))
        if not visibility:
            for txt in txts[1:]:
                txt.set_visible(False)
