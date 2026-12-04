""" Contingency table and Gerrity score table drawn with matplotlib """
import numpy as np

from ....plots.contingency_table import ContingencyTable


class ContingencyTableMatplotlib(ContingencyTable):
    """Contingency table drawn with matplotlib, held by PlottingMatplotlib as self.contingencytable"""

    def __init__(self, plotting):
        """
        Initialise the ContingencyTableMatplotlib instance.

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

    def make_contingencytable(
        self,
        relevant_axis,
        networkspeci,
        data_labels,
        plot_characteristics,
        plot_options,
    ):
        """
        Renders a contingency table or a gerrity score table per station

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

        # keep the axis drawn on and its characteristics for the methods called on this plot afterwards
        self.ax = relevant_axis
        self.plot_characteristics = plot_characteristics

        # get the table of each model (None if there is no data, a message is shown)
        contingency_data = self.get_data(
            networkspeci, data_labels, plot_characteristics, plot_options
        )
        if contingency_data is None:
            return
        make_gerrity, tables = contingency_data

        # draw the table of each model
        for data_label, results_df in tables:
            if not results_df.empty:
                table = self.ax.table(
                    cellText=results_df.values,
                    colLabels=results_df.columns,
                    rowLabels=None if make_gerrity else results_df.index,
                    **self.plot_characteristics["plot"],
                )

                if not make_gerrity:
                    # Show data label on a row above value columns
                    for col in range(len(results_df.columns)):
                        # Center horizontally
                        if col == 3:
                            text = data_label
                        else:
                            text = ""
                        table.add_cell(
                            row=-1,
                            col=col,
                            width=1,
                            height=table[0, 0].get_height(),
                            text=text,
                            loc="center",
                        )
                    cells_to_merge = [
                        (-1, col) for col in range(len(results_df.columns))
                    ]
                    self.plotting.table.merge_cells(table, cells_to_merge, visibility=True)

                    # Show observations label above index column
                    table.add_cell(
                        row=0,
                        col=-1,
                        width=table[0, 0].get_width(),
                        height=table[0, 0].get_height(),
                        text=self.plotting.read_instance.observations_data_label,
                        loc="center",
                    )

                # adjust cell height
                if "cell_height" in self.plot_characteristics:
                    table.scale(1, self.plot_characteristics["cell_height"])

                # adjust fontsize
                if "fontsize" in self.plot_characteristics:
                    table.auto_set_font_size(False)
                    table.set_fontsize(self.plot_characteristics["fontsize"])
                    table.auto_set_column_width(
                        np.arange(-1, len(results_df.columns) + 1)
                    )

                # track plot elements
                if self.plotting.read_instance.mode not in ["report"]:
                    self.plotting.track_plot_elements(
                        data_label, "contingencytable", "plot", [table], bias=False
                    )
