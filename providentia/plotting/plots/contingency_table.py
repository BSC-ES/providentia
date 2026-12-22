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
        limits = self.get_limits(networkspeci)
        if limits is None:
            return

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

        # models to compare with the observations
        model_data_labels = self.get_model_data_labels(
            networkspeci, data_labels, make_gerrity
        )
        if not model_data_labels:
            return

        # PM10 and PM2.5 are compared as rolling daily means
        rolling_mean = speci in ["pm2p5", "pm10"]
        if rolling_mean:
            observations_data = self.rolling_daily_mean(observations_data)

        if make_gerrity:
            results_df = self.get_gerrity_table(
                networkspeci,
                observations_data,
                model_data_labels,
                limits,
                plot_characteristics,
                rolling_mean,
            )
        # contingency table of the one station and the first model
        else:
            model_data = self.get_model_data(
                networkspeci, model_data_labels[0], rolling_mean
            )
            contingency_table = self.get_contingency_table(
                observations_data[0, :], model_data[0, :], limits, plot_characteristics
            )
            levels = plot_characteristics["levels"]
            results_df = pd.DataFrame(
                contingency_table.table.values, index=levels, columns=levels
            )

        return make_gerrity, model_data_labels[0], results_df

    @staticmethod
    def rolling_daily_mean(data):
        """
        24-sample rolling mean of each station's time series, with at least 18 values
        in the window, for all stations at once.

        Parameters
        ----------
        data : numpy.ndarray
            Data with one row per station and one column per time.

        Returns
        -------
        numpy.ndarray
            The rolling means, in the same shape.
        """

        return pd.DataFrame(data.T).rolling(window=24, min_periods=18).mean().to_numpy().T

    def get_limits(self, networkspeci):
        """
        Gets the category limits of the species from settings/contingency.yaml,
        converted to the units of the data.

        Parameters
        ----------
        networkspeci : str
            Network and species (e.g. EBAS|sconco3).

        Returns
        -------
        limits : list or None
            The limits in the units of the data, or None if the species has no limits
            in settings/contingency.yaml (a message is shown).
        """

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
        final_units = self.plotting.read_instance.measurement_units[networkspeci]

        # convert units using conversion factor
        conversion_factor = get_conversion_factor(
            initial_units, final_units, standard_parameter_speci
        )
        if isinstance(conversion_factor, str):
            self.plotting.read_instance.logger.error(conversion_factor)
            sys.exit(1)

        return [limit * conversion_factor for limit in limits]

    def get_model_data_labels(self, networkspeci, data_labels, make_gerrity):
        """
        Gets the models to compare with the observations: those of data_labels with data
        for the networkspeci; the contingency table of one station shows one model, the first.

        Parameters
        ----------
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        data_labels : list
            Data arrays to plot.
        make_gerrity : bool
            Whether the table is a Gerrity score table.

        Returns
        -------
        model_data_labels : list
            The models to compare, empty if there is none (a message is shown).
        """

        # get valid data labels for networkspeci
        valid_data_labels = self.plotting.canvas_instance.selected_station_data_labels[
            networkspeci
        ]

        # cut data_labels for those in valid data labels
        cut_data_labels = [
            data_label for data_label in data_labels if data_label in valid_data_labels
        ]

        model_data_labels = [
            data_label
            for data_label in cut_data_labels
            if data_label != self.plotting.read_instance.observations_data_label
        ]
        if not model_data_labels:
            msg = "Contingency table cannot be calculated without model data."
            show_message(self.plotting.read_instance, msg)
            return []
        if (not make_gerrity) and (len(model_data_labels) > 1):
            msg = f"Contingency table shows {model_data_labels[0]} only, as it shows one model at a time."
            show_message(self.plotting.read_instance, msg)
            model_data_labels = model_data_labels[:1]

        return model_data_labels

    def get_model_data(self, networkspeci, data_label, rolling_mean):
        """
        Gets the data of one model per station.

        Parameters
        ----------
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        data_label : str
            The model.
        rolling_mean : bool
            Whether the data is compared as rolling daily means (PM10 and PM2.5).

        Returns
        -------
        model_data : numpy.ndarray
            The model's data, one row per station and one column per time.
        """

        valid_data_labels = self.plotting.canvas_instance.selected_station_data_labels[
            networkspeci
        ]
        model_data = self.plotting.canvas_instance.selected_station_data[networkspeci][
            "per_station"
        ][valid_data_labels.index(data_label), :, :]

        # get rolling daily mean for model (only PM10 and PM2.5)
        if rolling_mean:
            model_data = self.rolling_daily_mean(model_data)

        return model_data

    def get_gerrity_table(
        self,
        networkspeci,
        observations_data,
        model_data_labels,
        limits,
        plot_characteristics,
        rolling_mean,
    ):
        """
        Gets the Gerrity score table: one row per station, one score column per model.

        Parameters
        ----------
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        observations_data : numpy.ndarray
            The observations, one row per station and one column per time
            (already rolling daily means for PM10 and PM2.5).
        model_data_labels : list
            The models to compare.
        limits : list
            The category limits, in the units of the data.
        plot_characteristics : dict
            Plot characteristics.
        rolling_mean : bool
            Whether the data is compared as rolling daily means (PM10 and PM2.5).

        Returns
        -------
        results_df : pandas.DataFrame
            The stations of the first model, with "Gerrity Score" with one model, or
            "Gerrity Score (<model>)" per model with several.
        """

        gerrity_row_limit = plot_characteristics["gerrity_row_limit"]
        station_metadata = self.plotting.canvas_instance.selected_station_metadata[
            networkspeci
        ]
        n_stations = observations_data.shape[0]

        # iterate through models
        results_df = None
        for data_label in model_data_labels:
            results = []
            model_data = self.get_model_data(networkspeci, data_label, rolling_mean)

            for station_ind in np.arange(n_stations):
                # a station without a reference has no row in the Gerrity table,
                # so its table and score are not calculated
                current_station_reference = station_metadata["station_reference"][
                    station_ind
                ][0]
                if pd.isna(current_station_reference):
                    continue

                # calculate contingency table
                contingency_table = self.get_contingency_table(
                    observations_data[station_ind, :],
                    model_data[station_ind, :],
                    limits,
                    plot_characteristics,
                )

                # calculate gerrity score per station
                gerrity_score = round(
                    ModBias.calculate_gerrity_score(contingency_table), 2
                )
                current_lon = round(station_metadata["longitude"][station_ind][0], 2)
                current_lat = round(station_metadata["latitude"][station_ind][0], 2)
                current_station_name = station_metadata["station_name"][station_ind][0]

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

            # one table, the stations of the first model and one score column per model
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
        if len(model_data_labels) > 1:
            display_label = Legend.get_display_label(
                self.plotting.read_instance, model_data_labels[0]
            )
            results_df = results_df.rename(
                columns={"Gerrity Score": f"Gerrity Score ({display_label})"}
            )

        return results_df

    def get_contingency_table(self, observations, model, limits, plot_characteristics):
        """
        Gets the contingency table of one station: its observations against one model,
        each value put in the category its limits give.

        Parameters
        ----------
        observations : numpy.ndarray
            The station's observations, one value per time
            (already rolling daily means for PM10 and PM2.5).
        model : numpy.ndarray
            The station's model data, one value per time (rolled as the observations).
        limits : list
            The category limits, in the units of the data.
        plot_characteristics : dict
            Plot characteristics.

        Returns
        -------
        contingency_table : xskillscore.Contingency
            The contingency table, from which the Gerrity score is also taken.
        """

        return ModBias.calculate_contingency_table(
            observations,
            model,
            limits,
            plot_characteristics["index_levels"],
            self.plotting.read_instance.time_index,
            plot_characteristics["edges"],
        )
