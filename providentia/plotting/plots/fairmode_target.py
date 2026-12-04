""" Data of the FAIRMODE target plot """
import numpy as np
import pandas as pd

from ...calculate import ModBias
from ...dashboard.components.legend import Legend
from ...read_aux import get_valid_metadata
from ...statistics import get_fairmode_data
from ...warnings_prv import show_message
from ..plot_aux import get_fairmode_RV_exceendance
from ..plotting import fairmode_settings


class FairmodeTargetPlot:
    """FAIRMODE target data; the matplotlib FAIRMODE target class inherits it and draws"""

    def __init__(self, plotting):
        """
        Initialise the FairmodeTargetPlot instance.

        Parameters
        ----------
        plotting : object
            The plotting instance (PlottingMatplotlib) that holds this object,
            with the read and canvas instances and the plot element tracking.
        """

        self.plotting = plotting

        # annotation text of the last plot and the colour of each of its parts, set by
        # get_data and read by format_plot_options (engines/matplotlib/plot_options.py)
        self.annotate_text = None
        self.annotate_colour = None

    def get_data(self, networkspeci, data_labels, plot_characteristics):
        """
        Gets the data of the FAIRMODE target plot: per model, the position of each station
        on the target, with the station classifications that set its marker, and the
        annotation text (self.annotate_text and self.annotate_colour). It also sets
        canvas_instance.fairmode_target_stations, for the hover and the legend. The drawing
        is done by make_fairmode_target in FairmodeTargetMatplotlib.

        Parameters
        ----------
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        data_labels : list
            Data arrays to plot.
        plot_characteristics : dict
            Plot characteristics.

        Returns
        -------
        tuple or None
            None when there is no valid data after filtering by coverage (dashboard).
            Otherwise (classification_type, classifications, models, complete): the
            classification that sets the markers, its value per station, per model
            {"x", "y"} (the position of each station) in the order to draw them, and
            whether every model could be calculated (False when one has no valid value
            at any station; the models from that one on are left out).
        """

        # resample to daily for PM10 and PM2.5 if data is hourly
        # get MDA8 for ozone if data is hourly
        # finally filter by coverage
        data, valid_station_idxs = get_fairmode_data(
            self.plotting.read_instance, self.plotting.canvas_instance, networkspeci, data_labels
        )

        # skip making plot if there is no valid data
        # library and report modes are already handling this in advance
        if (self.plotting.read_instance.mode not in ["report", "library"]) and (
            not any(valid_station_idxs)
        ):
            msg = "No valid data to create FAIRMODE target plot after filtering by coverage."
            show_message(self.plotting.read_instance, msg)
            self.plotting.read_instance.handle_layout_update(
                "None",
                sender=self.plotting.canvas_instance.get_plot_type_position("fairmode-target"),
            )
            return None

        observations_data = data[0, :, :]

        # get settings
        speci = networkspeci.split("|")[1]
        u_95r_RV = fairmode_settings[speci].get("u_95r_RV")
        RV = fairmode_settings[speci].get("RV")
        alpha = fairmode_settings[speci].get("alpha")
        beta = fairmode_settings[speci].get("beta")
        coverage = fairmode_settings[speci].get("coverage")
        exc_threshold = fairmode_settings[speci].get("exc_threshold")
        percentile = fairmode_settings[speci].get("percentile")
        units = fairmode_settings[speci].get("units")

        # get RV and exceedance threshold per units
        RV, exc_threshold = get_fairmode_RV_exceendance(
            self.plotting.read_instance, speci, RV, exc_threshold, units
        )

        # get metadata without nans
        classification_type = plot_characteristics["markers"]["type"].lower()
        valid_station_references = get_valid_metadata(
            self.plotting, "station_reference", valid_station_idxs, networkspeci
        )
        valid_station_names = get_valid_metadata(
            self.plotting, "station_name", valid_station_idxs, networkspeci
        )

        # both classifications are fetched, not just whichever one drives the
        # marker shapes below - the hover annotation shows both regardless
        # ("Area:"/"Type:", the same wording the legend title would use)
        valid_area_classifications = None
        valid_station_type_classifications = None
        for other_type in ("area", "station"):
            try:
                fetched = get_valid_metadata(
                    self.plotting,
                    f"{other_type}_classification",
                    valid_station_idxs,
                    networkspeci,
                )
            except:
                fetched = np.full(
                    len(valid_station_references), np.nan, dtype=np.float32
                )
            if other_type == "area":
                valid_area_classifications = fetched
            else:
                valid_station_type_classifications = fetched

        # each model plots one marker per station, in this same order (see
        # the per-station loop below) - kept here so the hover annotation
        # can name the station a given point is for
        self.plotting.canvas_instance.fairmode_target_stations = (
            valid_station_names,
            valid_station_references,
            valid_area_classifications,
            valid_station_type_classifications,
        )

        valid_station_classifications = (
            valid_area_classifications
            if classification_type == "area"
            else valid_station_type_classifications
        )
        if np.all(pd.isnull(valid_station_classifications)):
            self.plotting.read_instance.logger.info(
                f"Data for {classification_type}_classification is not available and will not be shown in the legend"
            )

        # get number of stations
        n_stations = len(valid_station_references)

        # initialise annotation text
        self.annotate_text = []
        self.annotate_colour = []
        if "parameters" in plot_characteristics["annotate_options"]:
            self.annotate_text.append(f"α={alpha}")
            self.annotate_text.append(f"\nβ={beta}")
            self.annotate_text.append(f"\nRV={RV}")
            self.annotate_text.append(f"\nU₉₅,ᵣᴿⱽ={u_95r_RV}")
            self.annotate_colour.extend(["black"] * 4)
        if "covered_stations" in plot_characteristics["annotate_options"]:
            self.annotate_text.append(
                f"\n\n{n_stations} stations with\ncoverage above {coverage}%"
            )
            self.annotate_colour.append("black")

        # get valid data labels for networkspeci
        valid_data_labels = self.plotting.canvas_instance.selected_station_data_labels[
            networkspeci
        ]

        # cut data_labels for those in valid data labels
        cut_data_labels = [
            data_label for data_label in data_labels if data_label in valid_data_labels
        ]

        # iterate through data labels
        models = {}
        for data_label in cut_data_labels:
            # continue for observations data label
            if data_label == self.plotting.read_instance.observations_data_label:
                continue

            # get model data
            model_data = data[valid_data_labels.index(data_label), :, :]

            # calculate MQI for the current station
            x_points = []
            y_points = []
            bad_stations = []

            # get FAIRMODE statistics per station
            mqi_array = np.full(n_stations, np.nan)

            for station_idx, station in enumerate(valid_station_references):
                st_observations_data = observations_data[station_idx, :]
                st_model_data = model_data[station_idx, :]

                x, y, mqi = ModBias.calculate_fairmode_stats(
                    st_observations_data,
                    st_model_data,
                    u_95r_RV,
                    RV,
                    alpha,
                    beta,
                    exc_threshold,
                    percentile,
                    "target",
                )

                x_points.append(x)
                y_points.append(y)
                mqi_array[station_idx] = mqi
                if mqi > 1:
                    bad_stations.append(station)

            # show warning when data is not available; the models before this one are
            # still drawn, but not the legend or the title, and the annotation text is
            # left as it is
            if np.all(np.isnan(x_points)) or np.all(np.isnan(y_points)):
                msg = "CRMSE / β·RMSᵤ or MB / β·RMSᵤ is nan for all stations."
                show_message(self.plotting.read_instance, msg)
                return classification_type, valid_station_classifications, models, False

            models[data_label] = {"x": x_points, "y": y_points}

            # add MQI90
            self.annotate_text.append(
                "\n\n" + Legend.get_display_label(self.plotting.read_instance, data_label)
            )
            self.annotate_colour.append("black")
            if "MQI90" in plot_characteristics["annotate_options"] and not np.all(
                np.isnan(mqi_array)
            ):
                # calculate MQI90
                mqi_sorted = sorted(mqi_array[~np.isnan(mqi_array)])
                i_90 = int(0.9 * len(mqi_sorted)) - 1
                MQI90 = mqi_sorted[i_90]
                MQI90_formatted = "{0:.{1}f}".format(
                    MQI90, plot_characteristics["annotate_text"]["round_decimal_places"]
                )
                self.annotate_text.append(f"\nMQI₉₀ = {MQI90_formatted}")
                if MQI90 > 1:
                    mqi_color = "red"
                else:
                    mqi_color = "green"
                self.annotate_colour.append(mqi_color)

            # add bad stations
            if "N_bad_stations" in plot_characteristics["annotate_options"]:
                if len(bad_stations) == 1:
                    stations_name = "station"
                else:
                    stations_name = "stations"
                self.annotate_text.append(
                    f"\n{len(bad_stations)} {stations_name} with MQI > 1"
                )
                self.annotate_colour.append("black")
            if "bad_stations" in plot_characteristics["annotate_options"]:
                if len(bad_stations) > 0:
                    formatted_stations = "\n".join(
                        station.replace("_", "") for station in bad_stations
                    )
                    self.annotate_text.append(f":\n{formatted_stations}")
                    self.annotate_colour.append("black")
                if data_label != cut_data_labels[-1]:
                    self.annotate_text.append("\n\n")
                    self.annotate_colour.append("black")

        # strip empty characters from start
        self.annotate_text[0] = self.annotate_text[0].strip()

        return classification_type, valid_station_classifications, models, True
