""" Data of the Taylor diagram """
import copy

import numpy as np
import pandas as pd

from ...dashboard.components.legend import Legend
from ...statistics import calculate_statistic
from ..plot_aux import get_deterministic_subsample, get_hex_code


class TaylorPlot:
    """Taylor diagram data; the matplotlib Taylor class inherits it and draws"""

    def __init__(self, plotting):
        """
        Initialise the TaylorPlot instance.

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
        zstat,
        stddev_max=None,
    ):
        """
        Gets the data of the Taylor diagram: the standard deviation of every data label
        and the correlation of each model with the observations, and for "perstation" the
        same pair per station for each model. For "perstation" it also sets
        canvas_instance.taylor_perstation_stations, the station names and references the
        hover shows. The drawing is done by make_taylor in TaylorMatplotlib.

        Parameters
        ----------
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        data_labels : list
            Data arrays to plot; with "individual", the observations are inserted into it.
        plot_characteristics : dict
            Plot characteristics.
        plot_options : list
            Options to configure plot.
        zstat : str
            Statistic.
        stddev_max : float, optional
            Maximum standard deviation; worked out from the data when not given.

        Returns
        -------
        stats_df : pandas.DataFrame
            Per data label, the standard deviation (first column) and the correlation
            statistic (second column, NaN for the observations).
        perstation_data : dict
            For "perstation", per model the (standard deviation, correlation) arrays of
            its stations; empty otherwise.
        stddev_max : float
            Maximum standard deviation of the axis.
        """

        # add observations to labels to get all standard deviation when plotting per label
        if "individual" in plot_options:
            data_labels.insert(0, self.plotting.read_instance.observations_data_label)

        # calculate statistics
        stats_dict = {}

        # get valid data labels for networkspeci
        valid_data_labels = self.plotting.canvas_instance.selected_station_data_labels[
            networkspeci
        ]

        # cut data_labels for those in valid data labels
        cut_data_labels = [
            data_label for data_label in data_labels if data_label in valid_data_labels
        ]

        # get data labels without observations
        obs_index = valid_data_labels.index(self.plotting.read_instance.observations_data_label)
        data_labels_sans_obs = copy.deepcopy(cut_data_labels)
        if self.plotting.read_instance.observations_data_label in data_labels_sans_obs:
            data_labels_sans_obs.remove(self.plotting.read_instance.observations_data_label)

        # standard deviation - absolute calculations of observations and models
        stats_calc = calculate_statistic(
            self.plotting.read_instance,
            self.plotting.canvas_instance,
            networkspeci,
            "StdDev",
            data_labels,
            [],
        )
        stats_dict["StdDev"] = stats_calc

        # correlation - between observations and model
        stats_calc = calculate_statistic(
            self.plotting.read_instance,
            self.plotting.canvas_instance,
            networkspeci,
            zstat,
            [self.plotting.read_instance.observations_data_label] * len(data_labels_sans_obs),
            data_labels_sans_obs,
        )
        stats_calc = np.insert(stats_calc, obs_index, np.nan)
        stats_dict[zstat] = stats_calc

        # per-station (StdDev, correlation) pairs per model, scoped to the
        # current station selection (per_station=True, not map=True)
        self.plotting.canvas_instance.taylor_perstation_stations = {}

        perstation_data = {}
        if "perstation" in plot_options:
            perstation_max_points = plot_characteristics.get("perstation_max_points")
            all_station_inds = self.plotting.canvas_instance.station_inds[networkspeci]
            for data_label in data_labels_sans_obs:
                station_stddev = calculate_statistic(
                    self.plotting.read_instance,
                    self.plotting.canvas_instance,
                    networkspeci,
                    "StdDev",
                    [data_label],
                    [],
                    per_station=True,
                )
                station_corr = calculate_statistic(
                    self.plotting.read_instance,
                    self.plotting.canvas_instance,
                    networkspeci,
                    zstat,
                    [self.plotting.read_instance.observations_data_label],
                    [data_label],
                    per_station=True,
                )
                # guard against an empty selection returning a bare array
                if (station_stddev.size == 0) or (station_corr.size == 0):
                    continue
                station_stddev = station_stddev[0]
                station_corr = station_corr[0]
                valid = ~np.isnan(station_stddev) & ~np.isnan(station_corr)
                station_stddev = station_stddev[valid]
                station_corr = station_corr[valid]
                # aligned to all_station_inds, same order, so the mask above
                # keeps identity lined up with the values it keeps
                station_inds = all_station_inds[valid]
                if station_stddev.size == 0:
                    continue

                # cap stations drawn - deterministic, so a redraw is stable
                if perstation_max_points is not None:
                    subset_inds = get_deterministic_subsample(
                        station_stddev.size, perstation_max_points
                    )
                    station_stddev = station_stddev[subset_inds]
                    station_corr = station_corr[subset_inds]
                    station_inds = station_inds[subset_inds]

                perstation_data[data_label] = (station_stddev, station_corr)
                self.plotting.canvas_instance.taylor_perstation_stations[data_label] = (
                    np.asarray(self.plotting.read_instance.station_names[networkspeci])[
                        station_inds
                    ],
                    np.asarray(self.plotting.read_instance.station_references[networkspeci])[
                        station_inds
                    ],
                )

        # get maximum stddev in dataframe (if not defined)
        if stddev_max is None:
            stddev_max = np.nanmax(stats_dict["StdDev"])
            # the individual stations behind a model's aggregate point can
            # spread wider than the aggregate itself, so the axis has to be
            # sized from them too, or a perstation cloud would run outside it
            if perstation_data:
                stddev_max = max(
                    stddev_max,
                    max(np.nanmax(station_stddev) for station_stddev, _ in perstation_data.values()),
                )

        # create stats dataframe
        stats_df = pd.DataFrame(data=stats_dict, index=data_labels, dtype=np.float64)

        return stats_df, perstation_data, stddev_max

    def get_hover_content(self, data_label, plot_characteristics):
        """
        What the hover box of a point of the Taylor diagram says, the same for every engine:
        the display label of its data label as title, in its colour, then the station's name
        and reference (only in "perstation" mode, where each point is one station), the
        correlation statistic the diagram was drawn with (zstat, kept by the drawing method)
        and the standard deviation, each with its decimals. Each engine puts the values in
        and shows it.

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
                {"label": self.zstat, "rounding": rounding},
                {"label": "StdDev", "rounding": rounding},
            ],
        }
