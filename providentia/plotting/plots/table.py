""" Data shared by the table plots (table, statsummary and heatmap) """
import copy

import numpy as np
from packaging.version import Version
import pandas as pd

from ...statistics import calculate_statistic, get_z_statistic_type
from ...warnings_prv import show_message
from ..plot_aux import get_multispecies_conversion_factor, round_decimal_places


class TablePlot:
    """Data shared by the table plots; TableTablePlot, TableStatsummaryPlot and TableHeatmapPlot inherit it"""

    def __init__(self, plotting):
        """
        Initialise the TablePlot instance.

        Parameters
        ----------
        plotting : object
            The plotting instance (PlottingMatplotlib or PlottingPlotly) that holds this object,
            with the read and canvas instances and the plot element tracking.
        """

        self.plotting = plotting

    def get_networkspecies(self, networkspeci, plot_options):
        """
        Gets the networkspecies shown: one, or in a multispecies plot all those passed.
        In the dashboard it also sets the multispecies option in plot_options (in place),
        on when more than one networkspeci is passed.

        Parameters
        ----------
        networkspeci : str or list
            Current networkspeci (e.g. EBAS|sconco3), or the networkspecies to show together.
        plot_options : list
            Options to configure plot.

        Returns
        -------
        networkspeci : str
            The current networkspeci (the first, when several are passed).
        networkspecies : list
            The networkspecies shown.
        """

        # normalise networkspeci argument - it may be a single networkspeci (str)
        # or a list of networkspecies to show together (multispecies plots), e.g.
        # from a plot's checkable networkspecies combobox selection
        if isinstance(networkspeci, (list, tuple)):
            all_networkspecies = list(networkspeci)
            networkspeci = all_networkspecies[0]
        else:
            all_networkspecies = [networkspeci]

        # always make multispecies plot if there is more than one networkspeci and plot can be multispecies
        # remove first to make sure we don't use a previous appended multispecies
        if self.plotting.read_instance.mode == "dashboard":
            if 'multispecies' in plot_options:
                plot_options.remove('multispecies')
            if ((len(all_networkspecies) > 1)
                and ('multispecies' not in plot_options)):
                plot_options.append('multispecies')

        if "multispecies" in plot_options:
            networkspecies = all_networkspecies
        else:
            networkspecies = [networkspeci]

        return networkspeci, networkspecies

    def cut_stats_df(
        self, stats_df, networkspeci, zstats, base_plot_type, plot_options, subsection, plotting_paradigm
    ):
        """
        Cuts the statistics to the rows shown: those of the current networkspeci unless it
        is a multispecies plot (whose statistics are then converted to the multispecies
        units, if asked), and those of the current subsection on a report's station page.

        Parameters
        ----------
        stats_df : pandas dataframe
            Statistics per (subsections, networkspecies) row, or per
            (subsections, networkspecies, labels) row for the statsummary.
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        zstats : list
            Statistics.
        base_plot_type : str
            Plot type ("table", "statsummary" or "heatmap"), for the unit conversion.
        plot_options : list
            Options to configure plot.
        subsection : str
            Currently active subsection.
        plotting_paradigm : str
            Plotting paradigm (summary or station report).

        Returns
        -------
        pandas dataframe
            Statistics of the rows shown.
        """

        if "multispecies" not in plot_options:
            # if not multispecies, get data for the current / first networkspeci only
            stats_df = stats_df.iloc[
                stats_df.index.get_level_values("networkspecies") == networkspeci
            ]
        elif self.plotting.read_instance.multispecies_units is not None:
            # convert units
            stats_df = self.convert_multispecies_df_units(stats_df, zstats, base_plot_type)

        if plotting_paradigm == "station":
            stats_df = stats_df.iloc[
                stats_df.index.get_level_values("subsections") == subsection
            ]

        return stats_df

    def prepare_stats_df(
        self,
        networkspeci,
        data_labels,
        plot_characteristics,
        plot_options,
        zstats,
        statsummary,
        subsection,
        plotting_paradigm,
        stats_df,
    ):
        """
        Gets the statistics of a table or statsummary, ready to show: calculated unless a
        report passes them, cut to the rows shown, converted to the multispecies units if
        asked, rounded, with the networkspecies and subsections columns kept only when shown.
        In the dashboard it also sets the multispecies option in plot_options (in place).

        Parameters
        ----------
        networkspeci : str or list
            Current networkspeci (e.g. EBAS|sconco3), or the networkspecies to show together.
        data_labels : list
            Data arrays to plot.
        plot_characteristics : dict
            Plot characteristics.
        plot_options : list
            Options to configure plot.
        zstats : list
            Statistics.
        statsummary : boolean
            True for the statsummary (one row per data label), False for the table.
        subsection : str
            Currently active subsection.
        plotting_paradigm : str
            Plotting paradigm (summary or station report).
        stats_df : pandas dataframe or None
            Dataframe of previously calculated statistics.

        Returns
        -------
        stats_df : pandas dataframe
            Rounded statistics, with the networkspecies and subsections columns
            kept only when shown.
        networkspecies : list
            Networkspeci of each row, to merge consecutive duplicate cells.
        subsections : list
            Subsection of each row, to merge consecutive duplicate cells.
        bias : boolean
            True if the statistics are of the bias.
        """

        # get the networkspecies shown
        networkspeci, networkspecies = self.get_networkspecies(networkspeci, plot_options)

        # bias plot?
        if "bias" in plot_options:
            bias = True
        else:
            bias = False

        # in the dashboard we need to create statistical dataframe as it is not provided in function arguments
        if not isinstance(stats_df, pd.DataFrame):
            stats_df = self.calculate_stats_df(
                networkspecies, data_labels, zstats, bias, statsummary
            )

        # when we have 1 stat in the statsummary, the column name is 0
        # we need to rename it to the stat name
        if (len(stats_df.columns) == 1) and (stats_df.columns[0] == 0):
            stats_df = stats_df.rename(columns={stats_df.columns[0]: zstats[0]})

        # rename columns to save space
        columns = {}
        for column in stats_df.columns:
            new_colum_name = copy.deepcopy(column)
            # rename columns to replace Diurnal, Weekly and Monthly by D, W, M
            if "diurnal" in column:
                new_colum_name = column.replace("diurnal", "D")
            elif "weekly" in column:
                new_colum_name = column.replace("weekly", "W")
            elif "monthly" in column:
                new_colum_name = column.replace("monthly", "M")
            columns[column] = new_colum_name
        stats_df = stats_df.rename(columns=columns)

        # get the rows shown, in the multispecies units if asked
        stats_df = self.cut_stats_df(
            stats_df,
            networkspeci,
            zstats,
            "statsummary" if statsummary else "table",
            plot_options,
            subsection,
            plotting_paradigm,
        )

        # round dataframe
        decimal_places = plot_characteristics["round_decimal_places"]["table"]
        if Version(pd.__version__) >= Version("2.1.0"):
            stats_df = stats_df.map(
                lambda x: round_decimal_places(x, decimal_places)
            )
        else:
            stats_df = stats_df.applymap(
                lambda x: round_decimal_places(x, decimal_places)
            )

        # get labels
        networkspecies = list(stats_df.index.get_level_values("networkspecies"))
        subsections = list(stats_df.index.get_level_values("subsections"))

        # reset index after filtering
        stats_df = stats_df.reset_index()
        
        # hide subsections from station plots or if there is only 1 section
        if plotting_paradigm == "station" or len(np.unique(subsections)) == 1:
            stats_df = stats_df.drop(columns="subsections")

        # hide networkspecies from plots that are not multispecies
        if "multispecies" not in plot_options:
            stats_df = stats_df.drop(columns="networkspecies")

        # remove parent names from subsections
        if ("subsections" in stats_df.columns) and (
            not plot_characteristics["parent_section_names"]
        ):
            stats_df["subsections"] = [
                subsection_label.split("·")[1]
                if "·" in subsection_label
                else subsection_label
                for subsection_label in subsections
            ]

        # remove network names from networkspecies
        if (
            ("multispecies" in plot_options)
            and ("networkspecies" in stats_df.columns)
            and (not plot_characteristics["multispecies"]["network_names"])
        ):
            stats_df["networkspecies"] = [
                networkspeci_label.split("|")[1]
                for networkspeci_label in networkspecies
            ]

        return stats_df, networkspecies, subsections, bias

    def calculate_stats_df(
        self, networkspecies, data_labels, zstats, bias, statsummary, drop_observations=False
    ):
        """
        Calculates the statistics per networkspeci and data label, in the form the report
        passes them to get_data, with "Unique" as the only subsection.

        Parameters
        ----------
        networkspecies : list
            Networkspecies shown.
        data_labels : list
            Data arrays to plot.
        zstats : list
            Statistics.
        bias : bool
            Whether the statistics are calculated against the observations.
        statsummary : bool
            Whether it is a statsummary (several statistics) rather than a table (or a heatmap).
        drop_observations : bool, optional
            Whether to leave out the observations, as the heatmap does for a bias statistic.

        Returns
        -------
        pandas.DataFrame
            For a statsummary, one row per (subsections, networkspecies, labels) and one
            column per statistic; for a table, one row per (subsections, networkspecies)
            and one column per data label.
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

            # remove observations, for a bias statistic compared against them
            if drop_observations and (self.plotting.read_instance.observations_data_label in cut_data_labels):
                cut_data_labels.remove(self.plotting.read_instance.observations_data_label)

            for dl in cut_data_labels:
                if bias:
                    stat_per_data_labels = calculate_statistic(
                            self.plotting.read_instance,
                            self.plotting.canvas_instance,
                            selected_networkspeci,
                            zstats,
                            [self.plotting.read_instance.observations_data_label],
                            [dl],
                        )
                else:
                    stat_per_data_labels = calculate_statistic(
                            self.plotting.read_instance,
                            self.plotting.canvas_instance, 
                            selected_networkspeci, 
                            zstats, 
                            [dl], 
                            [])

                if len(zstats) == 1:
                    stat_per_data_labels = {zstats[0]: stat_per_data_labels}

                # get floats instead of arrays with 1 element each and save
                # convert arrays([x]) -> x
                stat_values = {
                    stat: (
                        float(value[0])
                        if isinstance(value, np.ndarray)
                        else float(value)
                    )
                    for stat, value in stat_per_data_labels.items()
                }
                rows.append({
                    "subsections": "Unique",
                    "networkspecies": selected_networkspeci,
                    "labels": dl,
                    **stat_values,
                })

        stats_df = (
            pd.DataFrame(rows)
            .set_index(["subsections", "networkspecies", "labels"])
        )
        
        # for table, set data labels as column and one row per networkspeci
        if not statsummary:
            stats_df = stats_df[zstats[0]].unstack("labels")
            stats_df = stats_df.reindex(networkspecies, level="networkspecies")
            stats_df = stats_df.reindex(
                columns=[dl for dl in data_labels if dl in stats_df.columns]
            )

        return stats_df

    def convert_multispecies_df_units(self, stats_df, zstats, base_plot_type):
        """
        Convert units in multispecies dataframe

        Parameters
        ----------
        stats_df : pandas.Dataframe
            Multispecies statistics dataframe
        zstats : list or str
            Statistics in the dataframe.
        base_plot_type : str
            Plot type ("statsummary", "table" or "heatmap").

        Returns
        -------
        pandas.Dataframe
            Multispecies statistics dataframe with converted units
        """

        for networkspeci in self.plotting.read_instance.networkspecies:
            speci = networkspeci.split("|")[1]
            conversion_factor = get_multispecies_conversion_factor(self.plotting.read_instance, speci)
            if conversion_factor is not None:
                mask = stats_df.index.get_level_values("networkspecies") == networkspeci

                if base_plot_type in ["statsummary"]:
                    # get stats that are in measurement units
                    stat_cols = []
                    stat_names = []
                    for col in zstats:
                        # get units
                        base_zstat = col.split("_bias")[0].split("-")[0]
                        z_statistic_type = get_z_statistic_type(base_zstat)
                        if z_statistic_type == "basic":
                            units = self.plotting.read_instance.basic_stats[base_zstat]["units"]
                        else:
                            units = self.plotting.read_instance.modbias_stats[base_zstat]["units"]

                        # get stat position in dataframe and collect stats that are in measurement units
                        col_position = stats_df.columns.get_loc(col)
                        if units == "[measurement_units]":
                            stat_cols.append(col_position)
                            stat_names.append(col)

                    # convert stats that are in measurement units
                    if len(stat_cols) > 0:
                        msg = f"Converting units of {stat_names} for {networkspeci} to {self.plotting.read_instance.multispecies_units}."
                        show_message(self.plotting.read_instance, msg)
                        stats_df.iloc[mask, stat_cols] *= conversion_factor

                elif base_plot_type in ["heatmap", "table"]:
                    # get units
                    if isinstance(zstats, list):
                        zstat = zstats[0]
                    else:
                        zstat = zstats
                    base_zstat = zstat.split("_bias")[0].split("-")[0]
                    z_statistic_type = get_z_statistic_type(zstat)
                    if z_statistic_type == "basic":
                        units = self.plotting.read_instance.basic_stats[base_zstat]["units"]
                    else:
                        units = self.plotting.read_instance.modbias_stats[base_zstat]["units"]

                    # check if stat is in measurement units and convert stat if it is
                    if units == "[measurement_units]":
                        msg = f"Converting units of {zstat} for {networkspeci} to {self.plotting.read_instance.multispecies_units}."
                        show_message(self.plotting.read_instance, msg)
                        stats_df.iloc[mask, :] *= conversion_factor

        return stats_df
