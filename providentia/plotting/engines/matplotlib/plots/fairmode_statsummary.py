""" FAIRMODE statsummary plot drawn with matplotlib """
import numpy as np

from ....plots.fairmode_statsummary import FairmodeStatsummaryPlot
from .....warnings_prv import show_message


class FairmodeStatsummaryMatplotlib(FairmodeStatsummaryPlot):
    """FAIRMODE statsummary drawn with matplotlib, held by PlottingMatplotlib as self.fairmode_statsummary"""

    def __init__(self, plotting):
        """
        Initialise the FairmodeStatsummaryMatplotlib instance.

        Parameters
        ----------
        plotting : object
            The plotting instance (PlottingMatplotlib) that holds this object.
        """

        super().__init__(plotting)

        # axes the plot was last drawn on (a list, four per row) and its characteristics, set by
        # the drawing method, so that the methods called on that plot afterwards do not need them passed
        self.ax = None
        self.plot_characteristics = None

    def make_fairmode_statsummary(
        self,
        relevant_axis,
        networkspeci,
        data_labels,
        plot_characteristics,
        plot_options,
    ):
        """
        Renders a FAIRMODE statistical summary plot to provide a detailed breakdown of model performance indicators.

        Parameters
        ----------
        relevant_axis : list
            Axes to plot on, four per row of the summary.
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        data_labels : list
            Data arrays to plot.
        plot_characteristics : dict
            Plot characteristics.
        plot_options : list
            Options to configure plot.
        """

        # keep the axes drawn on and their characteristics for the methods called on this plot afterwards
        self.ax = relevant_axis
        self.plot_characteristics = plot_characteristics

        data = self.get_data(
            networkspeci, data_labels, self.plot_characteristics
        )

        # skip making plot if there is no valid data
        if data is None:
            msg = "No valid data to create FAIRMODE statistic summary plot after filtering by coverage."
            show_message(self.plotting.read_instance, msg)
            self.plotting.read_instance.handle_layout_update(
                "None",
                sender=self.plotting.canvas_instance.get_plot_type_position(
                    "fairmode-statsummary"
                ),
            )
            return
        cut_data_labels, statistics, subplots, stations, exc_threshold = data
        speci = networkspeci.split("|")[1]
        n_stations = len(stations[1])

        # number of observation rows (no exceedances row for a species without a threshold)
        n_obs_rows = sum(row.startswith("observed_") for row in subplots)

        # every row is built from arrays in this same station order -
        # kept here so the hover annotation can name a hovered station
        self.plotting.canvas_instance.fairmode_statsummary_stations = stations

        self.plotting.fairmode_statsummary_row_titles = {}
        # per (data_label, row) station indices behind the middle-zone dots -
        # the collapsed left/right corner dots stand for more than one
        # station, so no single index is kept for those
        self.plotting.canvas_instance.fairmode_statsummary_row_station_indices = {}

        # iterate through data labels
        for data_label in cut_data_labels:
            self.plotting.fairmode_statsummary_row_titles[data_label] = []

            # get the statistics of each row
            statistics_list = statistics[data_label]

            # create list for track_plot_elements
            self.plotting.fairmode_statsummary_plot = []

            # apply configuration to each row
            for i, (row, fairmode_data) in enumerate(zip(subplots, statistics_list)):
                # for the observation rows, skip the models
                if i < n_obs_rows and data_label != self.plotting.read_instance.observations_data_label:
                    continue

                # skip the observations in all the rows but the observation ones
                if i >= n_obs_rows and data_label == self.plotting.read_instance.observations_data_label:
                    continue

                # get row dictionary
                plot_dict = subplots[row]

                # station indices behind fairmode_data, whittled down in
                # step with it below (None for the two scalar summary rows,
                # which are not per-station)
                if isinstance(fairmode_data, np.ndarray):
                    station_indices = np.arange(n_stations)
                else:
                    station_indices = None

                # remove axis from the dot on right side
                self.ax[i * 4 + 3].set_xticks([])

                # remove the axis of the dot
                for side in ["bottom", "top", "right"]:
                    self.ax[i * 4 + 3].spines[side].set_linestyle("none")

                # add dashed line on the left
                self.ax[i * 4 + 3].spines["left"].set_linestyle((10, (8, 5)))

                # configure color of the row and the dot on the right for rows 3 to 8
                if "range_style" in plot_dict:
                    # get the dictionary with the style of the row and its range
                    range_style_dict = self.plot_characteristics["auxiliar"]["range_style"][
                        plot_dict["range_style"]
                    ]
                    for span, color in zip(
                        range_style_dict["spans"], range_style_dict["colors"]
                    ):
                        self.ax[i * 4 + 1].axvspan(*span, color=color, lw=0)

                    # dot on the right configuration
                    # get the lowest and highest number on the range
                    min_span = range_style_dict["spans"][0][0]
                    max_span = range_style_dict["spans"][-1][-1]

                    # get the color of the dot on the right
                    arr = np.array(fairmode_data)[~np.isnan(fairmode_data)]
                    correct_arr = arr[(arr >= min_span) & (arr <= max_span)]

                    dot_color = self.plot_characteristics["auxiliar"]["right_dot_colors"][
                        "red"
                    ]
                    if len(arr) > 0 and len(correct_arr) / len(arr) >= 0.9:
                        dot_color = self.plot_characteristics["auxiliar"][
                            "right_dot_colors"
                        ]["green"]

                    # plot dot on the right
                    self.ax[i * 4 + 3].scatter(
                        **self.plot_characteristics["auxiliar"]["right_dot"],
                        color=dot_color,
                        edgecolor=dot_color,
                    )

                # y axis / grid
                # remove y axis ticks
                for j in range(4):
                    self.ax[i * 4 + j].set_yticks([])
                    self.ax[i * 4 + j].grid(False)

                # x axis
                # get the x axis limit for the current row
                x_limit = plot_dict["x_axis_limits"]

                # set x axis limits
                self.ax[i * 4 + 1].set_xlim(*x_limit)

                # right zone configuration
                # remove x ticks from the right dashed zone
                self.ax[i * 4 + 2].set_xticks([])

                # remove vertical lines separating middle and right dashed zone
                self.ax[i * 4 + 2].spines["left"].set_linestyle("none")
                self.ax[i * 4 + 1].spines["right"].set_linestyle("none")

                # change the linestyle to dashed
                for side in ["bottom", "top", "right"]:
                    self.ax[i * 4 + 2].spines[side].set_linestyle((10, (8, 5)))

                # right zone dot configuration
                # get the points that surpass the limit
                right_zone_mask = x_limit[1] < fairmode_data

                # set the right dashed zone range to (-1,1)
                self.ax[i * 4 + 2].set_xlim(-1, 1)

                # if there is a dot outside the limits
                if np.any(right_zone_mask):
                    # plot it in the middle of the right dashed zone
                    stations_dots = self.ax[i * 4 + 2].plot(
                        0,
                        0,
                        self.plot_characteristics["auxiliar"]["station_dots"]["marker"],
                        color=self.plotting.read_instance.plotting_params[data_label]["colour"],
                        markersize=self.plot_characteristics["auxiliar"]["station_dots"][
                            "markersize"
                        ],
                    )

                    # add the dots to the track plot elements list
                    self.plotting.fairmode_statsummary_plot.append(stations_dots[0])
                    self.plotting.fairmode_statsummary_row_titles[data_label].append(
                        f"{row}_right"
                    )

                    # remove it from the data plotted in the middle zone
                    fairmode_data = (
                        fairmode_data[~right_zone_mask]
                        if isinstance(fairmode_data, np.ndarray)
                        else np.array([])
                    )
                    if station_indices is not None:
                        station_indices = station_indices[~right_zone_mask]

                # left zone configuration
                # remove x ticks from the left dashed zone
                self.ax[i * 4 + 0].set_xticks([])

                # define left zone line style (can be dashed or no left zone)
                left_dashed_zone_linestyle = plot_dict["left_dashed_zone_linestyle"]

                # if left dashed zone exists in the current row
                if left_dashed_zone_linestyle != "none":
                    # convert to tuple [x,[x,x]] because yaml does not return python tuples
                    left_dashed_zone_linestyle = (
                        left_dashed_zone_linestyle[0],
                        tuple(left_dashed_zone_linestyle[1]),
                    )

                    # remove vertical lines separating middle and left dashed zone
                    self.ax[i * 4 + 1].spines["left"].set_linestyle("none")
                    self.ax[i * 4 + 0].spines["right"].set_linestyle("none")

                # change the linestyle to dashed or remove the dashed zone
                for side in ["bottom", "top", "left"]:
                    self.ax[i * 4 + 0].spines[side].set_linestyle(
                        left_dashed_zone_linestyle
                    )

                # left zone dot configuration
                # if left dashed zone exists in the current row
                if left_dashed_zone_linestyle != "none":
                    # get the points that surpass the limit
                    left_zone_mask = x_limit[0] > fairmode_data

                    # set the left dashed zone range to (-1,1)
                    self.ax[i * 4 + 0].set_xlim(-1, 1)

                    # if there is a dot outside the limits
                    if np.any(left_zone_mask):
                        # plot it in the middle of the left dashed zone
                        stations_dots = self.ax[i * 4 + 0].plot(
                            0,
                            0,
                            self.plot_characteristics["auxiliar"]["station_dots"]["marker"],
                            color=self.plotting.read_instance.plotting_params[data_label][
                                "colour"
                            ],
                            markersize=self.plot_characteristics["auxiliar"]["station_dots"][
                                "markersize"
                            ],
                        )

                        # add the dot to the track plot elements list
                        self.plotting.fairmode_statsummary_plot.append(stations_dots[0])
                        self.plotting.fairmode_statsummary_row_titles[data_label].append(
                            f"{row}_left"
                        )

                        # remove it from the data plotted in the middle zone
                        fairmode_data = (
                            fairmode_data[~left_zone_mask]
                            if isinstance(fairmode_data, np.ndarray)
                            else np.array([])
                        )
                        if station_indices is not None:
                            station_indices = station_indices[~left_zone_mask]

                # plot stations as dots
                stations_dots = self.ax[i * 4 + 1].plot(
                    fairmode_data,
                    np.zeros_like(fairmode_data),
                    self.plot_characteristics["auxiliar"]["station_dots"]["marker"],
                    color=self.plotting.read_instance.plotting_params[data_label]["colour"],
                    markersize=self.plot_characteristics["auxiliar"]["station_dots"][
                        "markersize"
                    ],
                )

                # change the size of the x-axis tick labels
                self.ax[i * 4 + 1].tick_params(
                    **self.plot_characteristics["auxiliar"]["station_dots"]["tick_params"]
                )

                # add the dots to the track plot elements list
                self.plotting.fairmode_statsummary_plot.append(stations_dots[0])
                self.plotting.fairmode_statsummary_row_titles[data_label].append(f"{row}")
                if station_indices is not None:
                    self.plotting.canvas_instance.fairmode_statsummary_row_station_indices[
                        (data_label, row)
                    ] = station_indices

            # track plot elements
            if self.plotting.read_instance.mode not in ["report"]:
                self.plotting.track_plot_elements(
                    data_label,
                    "fairmode-statsummary",
                    "plot",
                    self.plotting.fairmode_statsummary_plot,
                    bias=False,
                )

        # plot the row titles, descriptions, separators and units
        for i, (row, fairmode_data) in enumerate(zip(subplots, statistics_list)):
            # get row dictionary
            plot_dict = subplots[row]

            # get the row title
            row_title = plot_dict["title"]

            # write the threshold on the exceedances row title
            if row == "observed_exceedances":
                exc_threshold = round(
                    exc_threshold, self.plot_characteristics["round_decimal_places"]["title"]
                )
                row_title = row_title.format(exc_threshold)

            # add units to the first two rows
            if "units" in plot_dict:
                self.ax[i * 4 + 3].text(
                    *self.plot_characteristics["auxiliar"]["units"]["position"],
                    plot_dict["units"],
                    fontsize=self.plot_characteristics["auxiliar"]["units"]["fontsize"],
                )

            # add row title
            self.ax[i * 4 + 0].text(
                *self.plot_characteristics["auxiliar"]["row_title"]["position"],
                row_title,
                **self.plot_characteristics["auxiliar"]["row_title"],
                transform=self.ax[i * 4 + 0].transAxes,
            )

            # add left description
            self.ax[i * 4 + 0].text(
                *self.plot_characteristics["auxiliar"]["description"]["position"],
                plot_dict["description"],
                **self.plot_characteristics["auxiliar"]["description"],
                transform=self.ax[i * 4 + 0].transAxes,
            )

            # add separator
            if "separator" in plot_dict:
                self.ax[i * 4 + 0].text(
                    *self.plot_characteristics["auxiliar"]["separator"]["position"],
                    self.plot_characteristics["auxiliar"]["separator_text"],
                    **self.plot_characteristics["auxiliar"]["separator"],
                    transform=self.ax[i * 4 + 0].transAxes,
                )

    def get_annotation_values(self, annotation_index, data_label):
        """
        Values of the hover box of the dashboard's FAIRMODE statsummary at the hovered dot of
        a data label, read from its row drawn: the dots of a row are one line, so the dot
        hovered is the one closest to the pointer's x. Only a dot of the middle zone is one
        station; the dots of the left and right zones can stand for more than one, so they
        name none.

        Parameters
        ----------
        annotation_index : dict
            "ind": the position of the hovered row in the lines of the data label; "xdata":
            the x of the pointer
        data_label : str
            Data label of the dot hovered

        Returns
        -------
        list or None
            Station name, reference, area type and station type (str, or None for a dot
            that is not one station and for a classification that is nan), then the x of
            the dot (float), in the order of the lines of get_annotation, or None when the
            data label is cleared from the plot
        """

        canvas_instance = self.plotting.canvas_instance
        plot_elements = canvas_instance.plot_elements["fairmode-statsummary"]
        active_elements = plot_elements[plot_elements["active"]]

        # do not annotate if plot is cleared
        if data_label not in active_elements:
            return None

        # the dot of the hovered row closest to the pointer
        point_ind = annotation_index["ind"][0]
        line = active_elements[data_label]["plot"][point_ind]
        x = np.asarray(line.get_xdata())
        closest_ind = int(np.argmin(np.abs(x - annotation_index["xdata"])))

        # name, reference, area and station type of the station of a middle-zone dot; a
        # classification that is nan is left out
        station_values = [None, None, None, None]
        row_titles = self.plotting.fairmode_statsummary_row_titles.get(data_label, [])
        row = row_titles[point_ind] if point_ind < len(row_titles) else None
        station_inds = canvas_instance.fairmode_statsummary_row_station_indices.get(
            (data_label, row), []
        )
        if closest_ind < len(station_inds):
            station_idx = station_inds[closest_ind]
            for n_field, station_field in enumerate(
                canvas_instance.fairmode_statsummary_stations
            ):
                value = station_field[station_idx] if station_idx < len(station_field) else None
                if isinstance(value, str) and (value.lower() != "nan"):
                    station_values[n_field] = value

        return station_values + [x[closest_ind]]
