""" Data of the contingency table and of the Gerrity score table """
import sys

import numpy as np
import pandas as pd
import yaml

from providentia.auxiliar import PROVIDENTIA_ROOT, join, get_conversion_factor
from ...calculate import ModBias
from ...dashboard.components.legend import Legend
from ...warnings_prv import show_message

contingency_settings = yaml.safe_load(
    open(join(PROVIDENTIA_ROOT, "settings/contingency.yaml"))
)


class ContingencyTable:
    """Contingency table data; the matplotlib contingency table class inherits it and draws"""

    def __init__(self, plotting):
        """
        Initialise the ContingencyTable instance.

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
        plot_characteristics,
        plot_options,
    ):
        """
        Gets the data of the contingency table, or of the Gerrity score table per station.
        The drawing is done by make_contingencytable in ContingencyTableMatplotlib.

        Parameters
        ----------
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        data_labels : list
            Data arrays to plot.
        plot_characteristics : dict
            Plot characteristics.
        plot_options : list
            Options to configure plot.

        Returns
        -------
        contingency_data : tuple or None
            None if the table cannot be made (no data, no model data or no limits for the
            species; a message is shown), otherwise (make_gerrity, data_label, results_df):
            whether it is a Gerrity score table, the first model, and the table as a pandas
            DataFrame: for Gerrity, one row per station and one score column per model
            ("Gerrity Score" with one model, "Gerrity Score (<model>)" with several);
            otherwise the contingency table of the first model.
        """

        # get limits, a species without limits in settings/contingency.yaml cannot be made
        speci = networkspeci.split("|")[1]
        if speci not in contingency_settings:
            msg = f"Contingency table cannot be made for {speci}, it has no limits in settings/contingency.yaml."
            show_message(self.plotting.read_instance, msg)
            return
        limits = contingency_settings[speci]["limits"]
        limits_units = contingency_settings[speci]["units"]

        # get input and output units
        standard_parameter_speci = self.plotting.read_instance.parameter_dictionary[speci]
        initial_units = limits_units
        final_units = self.plotting.read_instance.measurement_units[speci]

        # convert units using conversion factor
        conversion_factor = get_conversion_factor(
            initial_units, final_units, standard_parameter_speci
        )
        if isinstance(conversion_factor, str):
            self.plotting.read_instance.logger.error(conversion_factor)
            sys.exit(1)
        limits = [limit * conversion_factor for limit in limits]

        # define categories
        index_levels = plot_characteristics["index_levels"]
        levels = plot_characteristics["levels"]
        edges = plot_characteristics["edges"]
        gerrity_row_limit = plot_characteristics["gerrity_row_limit"]

        # get valid data labels for networkspeci
        valid_data_labels = self.plotting.canvas_instance.selected_station_data_labels[
            networkspeci
        ]

        # cut data_labels for those in valid data labels
        cut_data_labels = [
            data_label for data_label in data_labels if data_label in valid_data_labels
        ]

        # check if there is data
        if (
            "per_station"
            not in self.plotting.canvas_instance.selected_station_data[networkspeci]
        ):
            msg = "Contingency table cannot be calculated without data."
            show_message(self.plotting.read_instance, msg)
            return

        # get observations data (flattened)
        observations_data = self.plotting.canvas_instance.selected_station_data[networkspeci][
            "per_station"
        ][0, :, :]
        n_stations = observations_data.shape[0]

        # if gerrity score is in plot options or we select more than one station, then make gerrity plot
        make_gerrity = True if "gerrity" in plot_options or n_stations > 1 else False
        if "gerrity" not in plot_options and n_stations > 1:
            msg = "Contingency table will be replaced by Gerrity score table because there is data for more than one station."
            show_message(self.plotting.read_instance, msg)

        # models to compare with the observations; the contingency table of one station
        # shows one model, the first
        model_data_labels = [
            data_label
            for data_label in cut_data_labels
            if data_label != self.plotting.read_instance.observations_data_label
        ]
        if not model_data_labels:
            msg = "Contingency table cannot be calculated without model data."
            show_message(self.plotting.read_instance, msg)
            return
        if (not make_gerrity) and (len(model_data_labels) > 1):
            msg = f"Contingency table shows {model_data_labels[0]} only, as it shows one model at a time."
            show_message(self.plotting.read_instance, msg)
            model_data_labels = model_data_labels[:1]

        # iterate through models
        results_df = None
        for data_label in model_data_labels:
            # get model data (flattened)
            results = []
            model_data = self.plotting.canvas_instance.selected_station_data[networkspeci][
                "per_station"
            ][valid_data_labels.index(data_label), :, :]

            for station_ind in np.arange(n_stations):
                st_observations_data = observations_data[station_ind, :]
                st_model_data = model_data[station_ind, :]

                # calculate rolling average for PM10 and PM2.5
                if speci in ["pm2p5", "pm10"]:
                    st_observations_data = (
                        pd.Series(st_observations_data)
                        .rolling(window=24, min_periods=18)
                        .mean()
                        .to_numpy()
                    )
                    st_model_data = (
                        pd.Series(st_model_data)
                        .rolling(window=24, min_periods=18)
                        .mean()
                        .to_numpy()
                    )

                # calculate contingency table
                contingency_table = ModBias.calculate_contingency_table(
                    st_observations_data,
                    st_model_data,
                    limits,
                    index_levels,
                    self.plotting.read_instance.time_index,
                    edges,
                )

                # calculate gerrity score per station
                if make_gerrity:
                    gerrity_score = round(
                        ModBias.calculate_gerrity_score(contingency_table), 2
                    )
                    current_lon = round(
                        self.plotting.canvas_instance.selected_station_metadata[networkspeci][
                            "longitude"
                        ][station_ind][0],
                        2,
                    )
                    current_lat = round(
                        self.plotting.canvas_instance.selected_station_metadata[networkspeci][
                            "latitude"
                        ][station_ind][0],
                        2,
                    )
                    current_station_reference = (
                        self.plotting.canvas_instance.selected_station_metadata[networkspeci][
                            "station_reference"
                        ][station_ind][0]
                    )

                    # do not make table / append data if station reference is nan
                    if pd.isna(current_station_reference):
                        continue
                    current_station_name = (
                        self.plotting.canvas_instance.selected_station_metadata[networkspeci][
                            "station_name"
                        ][station_ind][0]
                    )

                    results.append(
                        {
                            "Station reference": current_station_reference,
                            "Station name": current_station_name,
                            "Latitude": current_lat,
                            "Longitude": current_lon,
                            "Gerrity Score": gerrity_score,
                        }
                    )

                    # hide last rows if there is a limit
                    if gerrity_row_limit is not None:
                        if (
                            station_ind > gerrity_row_limit - 1
                            and n_stations != gerrity_row_limit
                        ):
                            results.append(
                                {
                                    "Station reference": "...",
                                    "Station name": "...",
                                    "Latitude": "...",
                                    "Longitude": "...",
                                    "Gerrity Score": "...",
                                }
                            )
                            break

                # show contingency table (only available per station)
                else:
                    results_df = pd.DataFrame(
                        contingency_table.table.values, index=levels, columns=levels
                    )

            # Gerrity: one table, the stations of the first model and one score column per model
            if make_gerrity:
                model_results_df = pd.DataFrame(results)
                if results_df is None:
                    results_df = model_results_df
                elif not model_results_df.empty:
                    display_label = Legend.get_display_label(
                        self.plotting.read_instance, data_label
                    )
                    results_df[f"Gerrity Score ({display_label})"] = model_results_df[
                        "Gerrity Score"
                    ].values

        # with several models, the first score column is named after its model too
        # (the names as shown in the legend, which the user can rename)
        if make_gerrity and (len(model_data_labels) > 1):
            display_label = Legend.get_display_label(
                self.plotting.read_instance, model_data_labels[0]
            )
            results_df = results_df.rename(
                columns={"Gerrity Score": f"Gerrity Score ({display_label})"}
            )

        return make_gerrity, model_data_labels[0], results_df
