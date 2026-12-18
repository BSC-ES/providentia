""" Data of the FAIRMODE statsummary plot """
import numpy as np

from ...calculate import ModBias
from ...dashboard.components.legend import Legend
from ..plot_aux import get_hex_code
from .fairmode import FairmodePlot


class FairmodeStatsummaryPlot(FairmodePlot):
    """FAIRMODE statsummary data; the matplotlib FAIRMODE statsummary class inherits it and draws"""

    def __init__(self, plotting):
        """
        Initialise the FairmodeStatsummaryPlot instance.

        Parameters
        ----------
        plotting : object
            The plotting instance (PlottingMatplotlib) that holds this object,
            with the read and canvas instances and the plot element tracking.
        """

        super().__init__(plotting)

    def get_data(
        self, networkspeci, data_labels, plot_characteristics
    ):
        """
        Gets the data of the FAIRMODE statistical summary plot: the statistics of
        every row for each data label, and the stations they were calculated for.
        The drawing is done by make_fairmode_statsummary in FairmodeStatsummaryMatplotlib.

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
        cut_data_labels : list
            Data labels that have valid data for the networkspeci.
        statistics : dict
            For each data label, the list with the statistics of each row (one value
            per station, or one value for the two summary rows).
        subplots : dict
            Rows of the plot, as in plot_characteristics["auxiliar"]["subplots"].
        stations : tuple
            Station names, references, area classifications and station type
            classifications, in the order of the statistics.
        exc_threshold : float or None
            Exceedance threshold, in the units of the data.
        None is returned instead if there is no valid data in the dashboard.
        """
        # resample to daily for PM10 and PM2.5 if data is hourly
        # get MDA8 for ozone if data is hourly
        # finally filter by coverage
        data, valid_station_idxs = self.filter_data(networkspeci)

        # skip if there is no valid data (the dashboard tells the user and clears the plot)
        # library and report modes are already handling this in advance
        if (self.plotting.read_instance.mode not in ["report", "library"]) and (
            not any(valid_station_idxs)
        ):
            return None

        observations_data = data[0, :, :]

        # get settings
        speci = networkspeci.split("|")[1]
        settings = self.get_settings(speci)

        # get station metadata without nans
        (
            valid_station_names,
            valid_station_references,
            valid_area_classifications,
            valid_station_type_classifications,
        ) = self.get_station_metadata(networkspeci, valid_station_idxs)

        # every row is built from arrays in this same station order -
        # kept so the hover annotation can name a hovered station
        stations = (
            valid_station_names,
            valid_station_references,
            valid_area_classifications,
            valid_station_type_classifications,
        )

        # get valid data labels for networkspeci
        valid_data_labels = self.plotting.canvas_instance.selected_station_data_labels[
            networkspeci
        ]

        # cut data_labels for those in valid data labels
        cut_data_labels = [
            data_label for data_label in data_labels if data_label in valid_data_labels
        ]

        # get subplots dictionary
        subplots = dict(plot_characteristics["auxiliar"]["subplots"])

        # get the variable that tells you if there are exceedances in this species
        has_exceedances = settings["exc_threshold"] is not None

        # if there is no threshold don't create the exceedances row, and keep
        # the separator after the observation rows by moving it to the mean row
        # (a new dict, so the shared plot characteristics are not changed)
        if not has_exceedances:
            subplots.pop("observed_exceedances", None)
            subplots["observed_mean"] = {**subplots["observed_mean"], "separator": True}

        # iterate through data labels
        statistics = {}
        for data_label in cut_data_labels:
            # get model data
            model_data = data[valid_data_labels.index(data_label), :, :]

            # calculate MQI for the current station
            exceedances = []
            means = []
            t_biases = []
            t_R_list = []
            t_sd_list = []
            h_perc_list = []

            for station_idx, station in enumerate(valid_station_references):
                st_observations_data = observations_data[station_idx, :]
                st_model_data = model_data[station_idx, :]

                mean, exc, t_bias, t_R, t_sd, h_perc = ModBias.calculate_fairmode_stats(
                    st_observations_data,
                    st_model_data,
                    settings["u_95r_RV"],
                    settings["RV"],
                    settings["alpha"],
                    settings["beta"],
                    settings["exc_threshold"],
                    settings["percentile"],
                    "summary",
                )

                means.append(mean)
                exceedances.append(exc)
                t_biases.append(t_bias)
                t_R_list.append(t_R)
                t_sd_list.append(t_sd)
                h_perc_list.append(h_perc)

            # plot data
            # join all statistics in one list
            statistics_list = [
                np.array(means),
                np.array(exceedances),
                np.array(t_biases),
                np.array(t_R_list),
                np.array(t_sd_list),
                np.array(h_perc_list),
                np.nanmean(t_sd_list),
                np.nanmean(t_R_list),
            ]

            # if there is no threshold don't create the exceedances row
            if not has_exceedances:
                statistics_list.pop(1)

            statistics[data_label] = statistics_list

        return cut_data_labels, statistics, subplots, stations, settings["exc_threshold"]

    def get_hover_content(self, data_label, plot_characteristics):
        """
        What the hover box of a dot of the FAIRMODE statsummary says, the same for every
        engine: the display label of its data label as title, in its colour, then the station
        the dot is for (name, reference, area and station type; only the dots of the middle
        zone are one station) and the dot's x, with its decimals. Each engine puts the values
        in and shows it.

        Parameters
        ----------
        data_label : str
            Data label of the dot hovered.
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
                {"label": "x", "rounding": rounding},
            ],
        }
