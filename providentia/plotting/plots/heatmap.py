""" Data of the heatmap """
import numpy as np
import pandas as pd

from ...statistics import calculate_statistic, get_z_statistic_type
from ..plot_aux import convert_multispecies_df_units


class HeatmapPlot:
    """Heatmap data; the matplotlib heatmap class inherits it and draws"""

    def __init__(self, plotting):
        """
        Initialise the HeatmapPlot instance.

        Parameters
        ----------
        plotting : object
            The plotting instance (PlottingMatplotlib) that holds this object,
            with the read and canvas instances and the plot element tracking.
        """

        self.plotting = plotting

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
        by make_heatmap in HeatmapMatplotlib.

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

        # normalise networkspeci argument - it may be a single networkspeci (str)
        # or a list of networkspecies to show together (multispecies plots), e.g.
        # from a plot's checkable networkspecies combobox selection
        if isinstance(networkspeci, (list, tuple)):
            all_networkspecies = list(networkspeci)
            networkspeci = all_networkspecies[0]
        else:
            all_networkspecies = [networkspeci]

        # bias plot?
        if ("bias" in plot_options) or (get_z_statistic_type(zstat) == "modbias"):
            bias = True
        else:
            bias = False

        # always make multispecies plot if there is more than one networkspeci and plot can be multispecies
        # remove first to make sure we don't use a previous appended multispecies
        if self.plotting.read_instance.mode == "dashboard":
            if 'multispecies' in plot_options:
                plot_options.remove('multispecies')
            if ((len(all_networkspecies) > 1)
                and ('multispecies' not in plot_options)):
                plot_options.append('multispecies')

        # if multispecies in plot options then make plot for all networkspecies
        if "multispecies" in plot_options:
            networkspecies = all_networkspecies
        else:
            networkspecies = [networkspeci]

        # if statistical dataframe is not provided (dashboard and library) then create it
        if not isinstance(stats_df, pd.DataFrame):
            stats_df = self.calculate_stats_df(networkspecies, data_labels, zstat, bias)

        # get subsections
        subsections = list(np.unique(stats_df.index.get_level_values("subsections")))

        # get relevant data
        if plotting_paradigm == "station":
            stats_df = stats_df.iloc[
                stats_df.index.get_level_values("subsections") == subsection
            ]
        if "multispecies" not in plot_options:
            stats_df = stats_df.iloc[
                stats_df.index.get_level_values("networkspecies") == networkspeci
            ]
        else:
            # convert units
            if self.plotting.read_instance.multispecies_units is not None:
                stats_df = convert_multispecies_df_units(
                    self.plotting.read_instance, stats_df, [zstat], "heatmap"
                )

        # replace subsection name by networkspecies if there is only one
        if (len(subsections) == 1) or (plotting_paradigm == "station"):
            stats_df = stats_df.droplevel(level="subsections")

        return stats_df, subsections, networkspecies, bias

    def calculate_stats_df(self, networkspecies, data_labels, zstat, bias):
        """
        Calculates the statistic per networkspeci and data label, in the form the report
        passes it to get_data (one row per subsection and networkspeci, one column per
        data label), with "Unique" as the only subsection.

        Parameters
        ----------
        networkspecies : list
            Networkspecies shown.
        data_labels : list
            Data arrays to plot.
        zstat : str
            Statistic.
        bias : bool
            Whether the statistic is a bias: it is calculated against the observations,
            which are left out.

        Returns
        -------
        pandas.DataFrame
            Statistic per (subsections, networkspecies) row and data label column.
        """

        rows = []
        for selected_networkspeci in networkspecies:
            # get valid data labels for networkspeci
            valid_data_labels = self.plotting.canvas_instance.selected_station_data_labels[
                selected_networkspeci
            ]

            # cut data_labels for those in valid data labels
            cut_data_labels = [
                data_label for data_label in data_labels if data_label in valid_data_labels
            ]

            # remove observations for bias statistics
            if bias and (self.plotting.read_instance.observations_data_label in cut_data_labels):
                cut_data_labels.remove(self.plotting.read_instance.observations_data_label)

            # calculate statistic per data label
            for dl in cut_data_labels:
                if bias:
                    stats_calc = calculate_statistic(
                            self.plotting.read_instance,
                            self.plotting.canvas_instance,
                            selected_networkspeci,
                            [zstat],
                            [self.plotting.read_instance.observations_data_label],
                            [dl],
                        )
                else:
                    stats_calc = calculate_statistic(
                            self.plotting.read_instance,
                            self.plotting.canvas_instance,
                            selected_networkspeci,
                            [zstat],
                            [dl],
                            []
                    )
                rows.append({
                    "subsections": "Unique",
                    "networkspecies": selected_networkspeci,
                    "labels": dl,
                    zstat: float(stats_calc[0]),
                })

        stats_df = pd.DataFrame(rows)
        stats_df = stats_df.pivot(
            index=["subsections", "networkspecies"],
            columns="labels",
            values=zstat,
        )
        # order labels in the same order as iteration, pivot does not preserve original order
        return stats_df.reindex(columns=cut_data_labels)
