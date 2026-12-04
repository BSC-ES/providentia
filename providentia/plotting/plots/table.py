""" Data of the table and statsummary plots, shared by both engines """
import copy

import numpy as np
from packaging.version import Version
import pandas as pd

from ...dashboard.components.legend import Legend
from ...statistics import calculate_statistic
from ..plot_aux import convert_multispecies_df_units, round_decimal_places


class TablePlot:
    """Table data; each engine's table class inherits it and draws"""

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

    def get_data(
        self,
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
        Gets the data of the table and statsummary plots: the cell text, the column
        labels, the rows to merge and the colours of the cells or columns.
        The drawing is done by make_table in each engine's table class (TableMatplotlib, TablePlotly).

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
        statsummary : boolean, optional
            To indicate if making alternative statistical summary table plot.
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
            kept only when shown, and display labels.
        col_labels : list
            Column labels.
        networkspecies : list
            Networkspeci of each row, to merge consecutive duplicate cells.
        subsections : list
            Subsection of each row, to merge consecutive duplicate cells.
        cell_colours : numpy array or None
            Colour of each cell (statsummary), or None if not coloured.
        col_colours : list or None
            Colour of each column label (table), or None if not coloured.
        bias : boolean
            True if the statistics are of the bias.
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
        if "bias" in plot_options:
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

        # in the dashboard we need to create statistical dataframe as it is not provided in function arguments
        if not isinstance(stats_df, pd.DataFrame):
            if "multispecies" in plot_options:
                networkspecies = all_networkspecies
            else:
                networkspecies = [networkspeci]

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

        # get column labels
        col_labels = stats_df.columns.tolist()

        # get relevant data
        if "multispecies" not in plot_options:
            # if not multispecies, get data for the current / first networkspeci only
            stats_df = stats_df.iloc[
                stats_df.index.get_level_values("networkspecies") == networkspeci
            ]
        elif self.plotting.read_instance.multispecies_units is not None:
            # convert units
            base_plot_type = "statsummary" if statsummary else "table"
            stats_df = convert_multispecies_df_units(
                self.plotting.read_instance, stats_df, zstats, base_plot_type
            )

        if plotting_paradigm == "station":
            stats_df = stats_df.iloc[
                stats_df.index.get_level_values("subsections") == subsection
            ]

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
        
        # get number of "empty" cells (without stats) and
        # column labels (hide networkspecies, subsections and data labels)
        if statsummary:
            empty_cells = len(stats_df.columns) - len(zstats)
            col_labels = [""] * empty_cells + zstats
        else:
            empty_cells = len(stats_df.columns) - len(data_labels)
            col_labels = [""] * empty_cells + data_labels

        # set cell colors
        cell_colours = None
        col_colours = None
        if statsummary:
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
        else:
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
        # which need the real identifiers
        # statsummary has data labels as rows, table has them as columns
        if statsummary:
            stats_df["labels"] = [
                Legend.get_display_label(self.plotting.read_instance, data_label)
                for data_label in stats_df["labels"]
            ]
        else:
            col_labels = [""] * empty_cells + [
                Legend.get_display_label(self.plotting.read_instance, data_label)
                for data_label in data_labels
            ]
        
        return (
            stats_df,
            col_labels,
            networkspecies,
            subsections,
            cell_colours,
            col_colours,
            bias,
        )

    def calculate_stats_df(self, networkspecies, data_labels, zstats, bias, statsummary):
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
            Whether it is a statsummary (several statistics) rather than a table.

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
