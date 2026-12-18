""" Data of the FAIRMODE target plot """
import numpy as np
import pandas as pd

from ...calculate import ModBias
from ...dashboard.components.legend import Legend
from ...warnings_prv import show_message
from ..plot_aux import get_hex_code
from .fairmode import FairmodePlot


class FairmodeTargetPlot(FairmodePlot):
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

        super().__init__(plotting)

        # annotation text of the last plot and the colour of each of its parts, set by
        # make_fairmode_target (FairmodeTargetMatplotlib) from get_annotate_text and read by
        # format_plot_options (engines/matplotlib/plot_options.py)
        self.annotate_text = None
        self.annotate_colour = None

    def get_data(self, networkspeci, data_labels, plot_characteristics):
        """
        Gets the data of the FAIRMODE target plot: per model, the position of each station
        on the target and its MQI, with the station classifications that set its marker.
        It also sets canvas_instance.fairmode_target_stations, for the hover, the legend and
        the annotation (get_annotate_text). The drawing is done by make_fairmode_target in
        FairmodeTargetMatplotlib.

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
            {"x", "y", "mqi"} (the position and the MQI of each station) in the order to
            draw them, and
            whether every model could be calculated (False when one has no valid value
            at any station; the models from that one on are left out).
        """

        # resample to daily for PM10 and PM2.5 if data is hourly
        # get MDA8 for ozone if data is hourly
        # finally filter by coverage
        data, valid_station_idxs = self.filter_data(networkspeci)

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
        settings = self.get_settings(speci)

        # get metadata without nans
        (
            valid_station_names,
            valid_station_references,
            valid_area_classifications,
            valid_station_type_classifications,
        ) = self.get_station_metadata(networkspeci, valid_station_idxs)

        # each model plots one marker per station, in this same order (see
        # the per-station loop below) - kept here so the hover annotation
        # can name the station a given point is for
        self.plotting.canvas_instance.fairmode_target_stations = (
            valid_station_names,
            valid_station_references,
            valid_area_classifications,
            valid_station_type_classifications,
        )

        # get valid station classification depending on what the user wants to show
        classification_type = plot_characteristics["markers"]["type"].lower()
        valid_station_classifications = (
            valid_area_classifications
            if classification_type == "area"
            else valid_station_type_classifications
        )
        if np.all(pd.isnull(valid_station_classifications)):
            self.plotting.read_instance.logger.info(
                f"Data for {classification_type}_classification is not available and will not be shown in the legend"
            )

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

            # get FAIRMODE statistics per station
            mqi_array = np.full(len(valid_station_references), np.nan)

            for station_idx in range(len(valid_station_references)):
                st_observations_data = observations_data[station_idx, :]
                st_model_data = model_data[station_idx, :]

                x, y, mqi = ModBias.calculate_fairmode_stats(
                    st_observations_data,
                    st_model_data,
                    settings["u_95r_RV"],
                    settings["RV"],
                    settings["alpha"],
                    settings["beta"],
                    settings["exc_threshold"],
                    settings["percentile"],
                    "target",
                )

                x_points.append(x)
                y_points.append(y)
                mqi_array[station_idx] = mqi

            # show warning when data is not available; the models before this one are
            # still drawn, but not the legend or the title, and the annotation shows
            # only those
            if np.all(np.isnan(x_points)) or np.all(np.isnan(y_points)):
                msg = "CRMSE / β·RMSᵤ or MB / β·RMSᵤ is nan for all stations."
                show_message(self.plotting.read_instance, msg)
                return classification_type, valid_station_classifications, models, False

            models[data_label] = {"x": x_points, "y": y_points, "mqi": mqi_array}

        return classification_type, valid_station_classifications, models, True

    def get_annotate_text(self, networkspeci, models, plot_characteristics):
        """
        Gets the annotation of the FAIRMODE target plot: the settings, the number of
        stations and, per model drawn, MQI90 and the stations with MQI > 1.

        Parameters
        ----------
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        models : dict
            The models get_data returned, {"x", "y", "mqi"} per model, only those drawn.
        plot_characteristics : dict
            Plot characteristics.

        Returns
        -------
        annotate_text : list
            The parts of the annotation text.
        annotate_colour : list
            The colour of each part.
        """

        speci = networkspeci.split("|")[1]
        settings = self.get_settings(speci)
        annotate_options = plot_characteristics["annotate_options"]

        # the stations of get_data, in the order of each model's MQI
        valid_station_references = self.plotting.canvas_instance.fairmode_target_stations[1]
        n_stations = len(valid_station_references)

        # initialise annotation text
        annotate_text = []
        annotate_colour = []
        if "parameters" in annotate_options:
            annotate_text.append(f"α={settings['alpha']}")
            annotate_text.append(f"\nβ={settings['beta']}")
            # RV can be converted to the units of the data, so it is rounded as MQI90
            rv_rounded = round(
                settings["RV"],
                plot_characteristics["annotate_text"]["round_decimal_places"],
            )
            annotate_text.append(f"\nRV={rv_rounded}")
            annotate_text.append(f"\nU₉₅,ᵣᴿⱽ={settings['u_95r_RV']}")
            annotate_colour.extend(["black"] * 4)
        if "covered_stations" in annotate_options:
            stations_name = "station" if n_stations == 1 else "stations"
            annotate_text.append(
                f"\n\n{n_stations} {stations_name} with\ncoverage above {settings['coverage']}%"
            )
            annotate_colour.append("black")

        for model_idx, (data_label, model) in enumerate(models.items()):
            mqi_array = model["mqi"]
            bad_stations = [
                station
                for station, mqi in zip(valid_station_references, mqi_array)
                if mqi > 1
            ]

            # add MQI90
            annotate_text.append(
                "\n\n" + Legend.get_display_label(self.plotting.read_instance, data_label)
            )
            annotate_colour.append("black")
            if "MQI90" in annotate_options and not np.all(np.isnan(mqi_array)):
                # calculate MQI90
                mqi_sorted = sorted(mqi_array[~np.isnan(mqi_array)])
                i_90 = int(0.9 * len(mqi_sorted)) - 1
                MQI90 = mqi_sorted[i_90]
                MQI90_formatted = "{0:.{1}f}".format(
                    MQI90, plot_characteristics["annotate_text"]["round_decimal_places"]
                )
                annotate_text.append(f"\nMQI₉₀ = {MQI90_formatted}")
                if MQI90 > 1:
                    mqi_color = "red"
                else:
                    mqi_color = "green"
                annotate_colour.append(mqi_color)

            # add bad stations
            if "N_bad_stations" in annotate_options:
                if len(bad_stations) == 1:
                    stations_name = "station"
                else:
                    stations_name = "stations"
                annotate_text.append(f"\n{len(bad_stations)} {stations_name} with MQI > 1")
                annotate_colour.append("black")
            if "bad_stations" in annotate_options:
                if len(bad_stations) > 0:
                    formatted_stations = "\n".join(
                        station.replace("_", "") for station in bad_stations
                    )
                    annotate_text.append(f":\n{formatted_stations}")
                    annotate_colour.append("black")
                # blank line before the next model drawn
                if model_idx < len(models) - 1:
                    annotate_text.append("\n\n")
                    annotate_colour.append("black")

        # strip empty characters from start
        if annotate_text:
            annotate_text[0] = annotate_text[0].strip()

        return annotate_text, annotate_colour

    def get_hover_content(self, data_label, plot_characteristics):
        """
        What the hover box of a point of the FAIRMODE target says, the same for every engine:
        the display label of its data label as title, in its colour, then the station the
        point is for (name, reference, area and station type), and its CRMSE / β·RMSᵤ and
        MB / β·RMSᵤ, each with its decimals. Each engine puts the values in and shows it.

        Parameters
        ----------
        data_label : str
            Data label of the point hovered.
        plot_characteristics : dict
            Plot characteristics, with the decimals of the values (marker_annotate_rounding),
            which only the dashboard has, so 2 when they are not given.

        Returns
        -------
        dict
            "title" (str), "colour" (str, a hex code) and "lines" (list of dict with "label"
            and "rounding", the decimals of the value, None for a value written as it is).
        """

        read_instance = self.plotting.read_instance
        rounding = plot_characteristics.get("marker_annotate_rounding", 2)

        return {
            "title": Legend.get_display_label(read_instance, data_label),
            "colour": get_hex_code(read_instance.plotting_params[data_label]["colour"]),
            "lines": [
                {"label": "Station", "rounding": None},
                {"label": "Reference", "rounding": None},
                {"label": "Area type", "rounding": None},
                {"label": "Station type", "rounding": None},
                {"label": "CRMSE / β·RMSᵤ", "rounding": rounding},
                {"label": "MB / β·RMSᵤ", "rounding": rounding},
            ],
        }
