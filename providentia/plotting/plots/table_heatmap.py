""" Data of the heatmap plot """
import numpy as np
import pandas as pd

from ...statistics import get_z_statistic_type
from .table import TablePlot


class TableHeatmapPlot(TablePlot):
    """Heatmap data (a table of one statistic shown as colours); the matplotlib heatmap
    class inherits it and draws"""

    def get_data(
        self,
        networkspeci,
        data_labels,
        plot_options,
        zstat=None,
        subsection=None,
        plotting_paradigm=None,
        stats_df=None,
    ):
        """
        Gets the data of the heatmap: the statistic per networkspeci (and subsection, for
        a report summary) and data label, calculated unless a report passes it, cut to the
        rows shown and converted to the multispecies units if asked. In the dashboard it
        also sets the multispecies option in plot_options (in place). The drawing is done
        by make_heatmap in TableHeatmapMatplotlib.

        Parameters
        ----------
        networkspeci : str or list
            Current networkspeci (e.g. EBAS|sconco3), or the networkspecies shown
            together (multispecies plots).
        data_labels : list
            Data arrays to plot.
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

        Returns
        -------
        stats_df : pandas.DataFrame
            Statistic per row (networkspeci, and subsection when there are several) and
            data label (columns).
        subsections : list
            Subsections in the statistics, before the rows were cut.
        networkspecies : list
            Networkspecies shown, the first being the current one.
        bias : bool
            Whether the statistic is a bias (or "bias" is in the plot options).
        """

        # get the networkspecies shown
        networkspeci, networkspecies = self.get_networkspecies(networkspeci, plot_options)

        # bias plot?
        if ("bias" in plot_options) or (get_z_statistic_type(zstat) == "modbias"):
            bias = True
        else:
            bias = False

        # if statistical dataframe is not provided (dashboard and library) then create it
        if not isinstance(stats_df, pd.DataFrame):
            stats_df = self.calculate_stats_df(
                networkspecies, data_labels, [zstat], bias, False, drop_observations=bias
            )

        # get subsections
        subsections = list(np.unique(stats_df.index.get_level_values("subsections")))

        # get the rows shown, in the multispecies units if asked
        stats_df = self.cut_stats_df(
            stats_df, networkspeci, [zstat], "heatmap", plot_options, subsection, plotting_paradigm
        )

        # replace subsection name by networkspecies if there is only one
        if (len(subsections) == 1) or (plotting_paradigm == "station"):
            stats_df = stats_df.droplevel(level="subsections")

        return stats_df, subsections, networkspecies, bias
