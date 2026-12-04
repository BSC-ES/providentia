""" HoverAnnotation: annotation shown when hovering over the points of the dashboard plots """

import copy
import datetime

import numpy as np
from PyQt5 import QtCore
from PyQt5.QtWidgets import QToolTip, QWidget

from providentia.auxiliar import correct_plot_type_name
from ..formatting import set_formatting
from ...plotting.plot_aux import get_hex_code
from .legend import Legend


class HoverAnnotation(object):
    def __init__(self, canvas_instance):
        """Initialise class

        Parameters
        ----------
        canvas_instance : object
            Canvas instance
        """

        self.canvas_instance = canvas_instance

        # set up formatting for canvas annotations
        self.canvas_instance.figure.canvas = set_formatting(
            self.canvas_instance.figure.canvas,
            self.canvas_instance.read_instance.formatting_dict["canvas_annotation"],
        )
        self.canvas_instance.figure.canvas.setToolTip("")
        QToolTip.hideText()

        # set up formatting for canvas annotation vline
        self.canvas_instance.canvas_annotation_vline = set_formatting(
            QWidget(self.canvas_instance),
            self.canvas_instance.read_instance.formatting_dict[
                "canvas_annotation_vline"
            ],
        )
        self.canvas_instance.canvas_annotation_vline.hide()

        return None

    def pointer_over_menu(self, event):
        """
        Whether the pointer is over one of the settings menus, which are Qt
        widgets sat on top of the canvas rather than anything drawn into it.

        Parameters
        ----------
        event : matplotlib.backend_bases.MouseEvent
            Mouse move event

        Returns
        -------
        bool
            Whether a menu is under the pointer
        """

        canvas_instance = self.canvas_instance
        if (event.x is None) or (event.y is None):
            return False

        # matplotlib counts from the bottom left of the figure in its own
        # pixels; Qt counts from the top left of the widget in screen ones
        ratio = canvas_instance.figure.canvas.devicePixelRatioF()
        position = QtCore.QPoint(
            int(event.x / ratio),
            int((canvas_instance.figure.bbox.height - event.y) / ratio),
        )

        # the hover line and the legend's editor are the canvas's own, and
        # follow the pointer around - they are not something to keep clear of
        not_menus = (
            getattr(canvas_instance, "canvas_annotation_vline", None),
            getattr(canvas_instance, "_legend_inline_editor", None),
        )

        for child in canvas_instance.children():
            if (
                isinstance(child, QWidget)
                and (child not in not_menus)
                and child.isVisible()
                and child.geometry().contains(position)
            ):
                return True

        return False

    def hover_legend_label(self, event):
        """
        Show the pointer over a legend label as editable, and say how.

        Parameters
        ----------
        event : matplotlib.backend_bases.MouseEvent
            Mouse move event

        Returns
        -------
        bool
            Whether a legend label is being hovered over
        """

        legend = self.canvas_instance.legend.matplotlib_legend
        figure_canvas = self.canvas_instance.figure.canvas

        hovered = None
        if (legend is not None) and (event.inaxes is not None):
            if event.inaxes == self.canvas_instance.plot_axes.get("legend"):
                for legend_label in legend.texts:
                    if legend_label.get_visible() and legend_label.contains(event)[0]:
                        hovered = legend_label
                        break

        if hovered is None:
            # only put the pointer back if this is what changed it, so that
            # nothing else setting a cursor is undone from here
            if getattr(self.canvas_instance, "_legend_hover_cursor", False):
                figure_canvas.unsetCursor()
                self.canvas_instance._legend_hover_cursor = False
            return False

        if not getattr(self.canvas_instance, "_legend_hover_cursor", False):
            figure_canvas.setCursor(QtCore.Qt.IBeamCursor)
            self.canvas_instance._legend_hover_cursor = True
        figure_canvas.setToolTip("Double-click to rename")

        return True

    def hover_annotation(self, event):
        """
        Handle hover events to display point annotations on timeseries, scatter, distribution, taylor
        and FAIRMODE target plots

        Parameters
        ----------
        event : matplotlib.backend_bases.MouseEvent
            Mouse move event used to determine hovered axis and point
        """

        # hide annotation and vline
        self.canvas_instance.figure.canvas.setToolTip("")
        QToolTip.hideText()
        self.canvas_instance.canvas_annotation_vline.hide()

        # an open settings menu sits over the canvas, and its controls are
        # there to be used - a tooltip following the pointer across them
        # gets in the way of reading and clicking them
        if self.pointer_over_menu(event):
            return None

        # a legend label can be renamed by double-clicking it, which nothing
        # on screen says, so hovering one shows the text cursor and a hint -
        # the same invitation an editable field on a page gives
        if self.hover_legend_label(event):
            return None

        # identify which axis is currently being hovered over
        plot_type = None
        for test_plot_type in self.canvas_instance.plot_axes:
            if not plot_type:
                if test_plot_type in ["periodic", "periodic-violin"]:
                    if hasattr(
                        self.canvas_instance.read_instance,
                        "periodic_relevant_temporal_resolutions",
                    ):
                        for (
                            resolution
                        ) in (
                            self.canvas_instance.read_instance.periodic_relevant_temporal_resolutions
                        ):
                            if (
                                event.inaxes
                                == self.canvas_instance.plot_axes[test_plot_type][
                                    resolution
                                ]
                            ):
                                plot_type = copy.deepcopy(test_plot_type)
                                break
                elif test_plot_type == "fairmode-statsummary":
                    for i in range(len(self.canvas_instance.plot_axes[test_plot_type])):
                        if (
                            event.inaxes
                            == self.canvas_instance.plot_axes[test_plot_type][i]
                        ):
                            plot_type = copy.deepcopy(test_plot_type)
                            break
                else:
                    if event.inaxes == self.canvas_instance.plot_axes[test_plot_type]:
                        plot_type = copy.deepcopy(test_plot_type)
                        break

        # if an axis is being hovered over then now check if a point is being hovered over
        if plot_type:
            # add active axis to self
            if plot_type in ["periodic", "periodic-violin"]:
                self.ax = self.canvas_instance.plot_axes[plot_type][resolution]
            elif plot_type == "fairmode-statsummary":
                self.ax = self.canvas_instance.plot_axes[plot_type][i]
            else:
                self.ax = self.canvas_instance.plot_axes[plot_type]

            # activate hover over plot
            if plot_type == "map":
                search_plot = "stations_scatter"
            elif plot_type == "periodic":
                search_plot = "periodic_plots"
            elif plot_type == "periodic-violin":
                search_plot = "violin_plot"
            else:
                search_plot = "{}_plot".format(correct_plot_type_name(plot_type))

            # get plot element name
            if plot_type == "periodic":
                plot_element_name = "plot_{}".format(resolution)
            elif plot_type == "periodic-violin":
                plot_element_name = "Median_plot_{}".format(resolution)
            else:
                plot_element_name = "plot"

            if (hasattr(self.canvas_instance.plotting, search_plot)) and (
                plot_type in self.canvas_instance.plot_elements
            ):
                is_contained = False

                for data_label in self.canvas_instance.plot_elements[
                    "data_labels_active"
                ]:
                    # skip observations for bias plot
                    if (
                        (
                            plot_type
                            in [
                                "timeseries",
                                "distribution",
                                "histogram",
                                "periodic",
                                "periodic-violin",
                            ]
                        )
                        and (
                            self.canvas_instance.plot_elements[plot_type]["active"]
                            == "bias"
                        )
                        and (
                            data_label
                            == self.canvas_instance.read_instance.observations_data_label
                        )
                    ):
                        continue

                    # do not annotate if plot is cleared
                    if (
                        data_label
                        not in self.canvas_instance.plot_elements[plot_type][
                            self.canvas_instance.plot_elements[plot_type]["active"]
                        ].keys()
                    ):
                        continue

                    if plot_type == "map":
                        (
                            is_contained,
                            annotation_index,
                        ) = self.canvas_instance.plotting.stations_scatter.contains(
                            event
                        )
                    else:
                        # do no annotate if hidedata is active
                        if (
                            len(
                                self.canvas_instance.plot_elements[plot_type][
                                    self.canvas_instance.plot_elements[plot_type][
                                        "active"
                                    ]
                                ][data_label][plot_element_name]
                            )
                            == 0
                        ):
                            continue
                        line = self.canvas_instance.plot_elements[plot_type][
                            self.canvas_instance.plot_elements[plot_type]["active"]
                        ][data_label][plot_element_name]
                        for n_point, point in enumerate(line):
                            is_contained, annotation_index = point.contains(event)
                            if is_contained:
                                if plot_type in [
                                    "fairmode-target",
                                    "fairmode-statsummary",
                                ]:
                                    annotation_index = {
                                        "ind": np.array([n_point], dtype=np.int32)
                                    }
                                break

                    if is_contained:
                        break

                # point is being hovered over?
                if is_contained:
                    # add event coordinates to self (handling pixel scaling)
                    self.x = round(
                        event.x / self.canvas_instance.read_instance.devicePixelRatio()
                    )
                    self.y = round(
                        event.y / self.canvas_instance.read_instance.devicePixelRatio()
                    )

                    # add xdata event to self
                    self.xdata = event.xdata

                    # update annotation and show vline
                    func = getattr(
                        self, "update_{}_annotation".format(correct_plot_type_name(plot_type))
                    )
                    if plot_type in ["periodic", "periodic-violin"]:
                        func(annotation_index, resolution)
                    elif plot_type in [
                        "fairmode-target",
                        "fairmode-statsummary",
                        "scatter",
                        "taylor",
                    ]:
                        func(annotation_index, data_label)
                    else:
                        func(annotation_index)

        return None

    def update_map_annotation(self, annotation_index):
        """
        Update the tooltip annotation for a hovered station on the map

        Parameters
        ----------
        annotation_index : dict
            Dictionary containing the index of the hovered station
        """

        # retrieve stations references and coordinates
        station_name = self.canvas_instance.read_instance.station_names[
            self.canvas_instance.read_instance.networkspeci
        ][
            self.canvas_instance.active_map_valid_station_inds[
                annotation_index["ind"][0]
            ]
        ]
        station_reference = self.canvas_instance.read_instance.station_references[
            self.canvas_instance.read_instance.networkspeci
        ][
            self.canvas_instance.active_map_valid_station_inds[
                annotation_index["ind"][0]
            ]
        ]
        station_location = self.canvas_instance.plotting.stations_scatter.get_offsets()[
            annotation_index["ind"][0]
        ]
        station_value = self.canvas_instance.z_statistic[annotation_index["ind"][0]]

        # create annotation text
        text_label = ("Station: {0}\n").format(station_name)
        text_label += ("Reference: {0}\n").format(station_reference)
        text_label += ("Longitude: {0:.2f}\n").format(station_location[0])
        text_label += ("Latitude: {0:.2f}\n").format(station_location[1])
        text_label += ("{0}: {1:.{2}f}").format(
            self.canvas_instance.map_z_stat.currentText(),
            station_value,
            self.canvas_instance.plot_characteristics["map"][
                "marker_annotate_rounding"
            ],
        )

        # update tooltip
        self.canvas_instance.figure.canvas.setToolTip(text_label)

        return None

    def update_timeseries_annotation(self, annotation_index):
        """
        Update the tooltip annotation for a hovered point on the timeseries

        Parameters
        ----------
        annotation_index : dict
            Dictionary containing the index of the hovered point
        """

        # initialise annotation text
        text_label = ""

        # iterate through active data labels
        for data_label in self.canvas_instance.plot_elements["data_labels_active"]:
            # skip observations for bias plot
            if (
                self.canvas_instance.plot_elements["timeseries"]["active"] == "bias"
                and data_label
                == self.canvas_instance.read_instance.observations_data_label
            ):
                continue

            # do not annotate if plot is cleared
            if (
                data_label
                not in self.canvas_instance.plot_elements["timeseries"][
                    self.canvas_instance.plot_elements["timeseries"]["active"]
                ].keys()
            ):
                continue

            # retrieve time and concentration
            line = self.canvas_instance.plot_elements["timeseries"][
                self.canvas_instance.plot_elements["timeseries"]["active"]
            ][data_label]["plot"][0]
            time = line.get_xdata()[annotation_index["ind"][0]]
            concentration = line.get_ydata()[annotation_index["ind"][0]]

            # first valid data label?
            if not text_label:
                # update vline position
                self.update_vline_position()

                # add time to annotation text
                text_label += ("<p style='white-space:pre'><i>Time: {0}</i>").format(
                    time.astype("datetime64[us]")
                    .astype(datetime.datetime)
                    .strftime("%d/%m/%Y %H:%M:%S")
                )

            # get colour for data label
            colour = self.canvas_instance.read_instance.plotting_params[data_label][
                "colour"
            ]

            # convert data label colour to hex code
            hex_colour = get_hex_code(colour)

            # add text label
            text_label += ('<br><font color="{0}">{1}: {2:.{3}f}</font>').format(
                hex_colour,
                Legend.get_display_label(self.canvas_instance.read_instance, data_label),
                concentration,
                self.canvas_instance.plot_characteristics["timeseries"][
                    "marker_annotate_rounding"
                ],
            )

        # end formatting of text label
        text_label += "</p>"

        # update tooltip and show vline
        self.canvas_instance.figure.canvas.setToolTip(text_label)
        self.canvas_instance.canvas_annotation_vline.show()

        return None

    def update_scatter_annotation(self, annotation_index, data_label):
        """
        Update the tooltip annotation for a hovered point on the scatter

        Parameters
        ----------
        annotation_index : dict
            Dictionary containing the index of the hovered point
        data_label : str
            Data label
        """

        # initialise annotation text
        text_label = ""

        # do not annotate if plot is cleared
        if (
            data_label
            not in self.canvas_instance.plot_elements["scatter"][
                self.canvas_instance.plot_elements["scatter"]["active"]
            ].keys()
        ):
            return None

        # retrieve concentrations in x and y axis
        line = self.canvas_instance.plot_elements["scatter"][
            self.canvas_instance.plot_elements["scatter"]["active"]
        ][data_label]["plot"][0]
        x = line.get_xdata()[annotation_index["ind"][0]]
        y = line.get_ydata()[annotation_index["ind"][0]]

        # get colour for data label
        colour = self.canvas_instance.read_instance.plotting_params[data_label][
            "colour"
        ]

        # convert data label colour to hex code
        hex_colour = get_hex_code(colour)

        # add text label
        text_label += ('<font color="{0}">{1}</font>').format(
            hex_colour,
            Legend.get_display_label(self.canvas_instance.read_instance, data_label),
        )
        # observations label
        text_label += ('<br><font color="{0}">{1}: {2:.{3}f}</font>').format(
            hex_colour,
            "x",
            x,
            self.canvas_instance.plot_characteristics["scatter"][
                "marker_annotate_rounding"
            ],
        )
        # model label
        text_label += ('<br><font color="{0}">{1}: {2:.{3}f}</font>').format(
            hex_colour,
            "y",
            y,
            self.canvas_instance.plot_characteristics["scatter"][
                "marker_annotate_rounding"
            ],
        )

        # update tooltip
        self.canvas_instance.figure.canvas.setToolTip(text_label)

        return None

    def update_fairmode_target_annotation(self, annotation_index, data_label):
        """
        Update the tooltip annotation for a hovered point on the FAIRMODE target plot

        Parameters
        ----------
        annotation_index : dict
            Dictionary containing the index of the hovered point
        data_label : str
            Data label
        """

        # initialise annotation text
        text_label = ""

        # do not annotate if plot is cleared
        if (
            data_label
            not in self.canvas_instance.plot_elements["fairmode-target"][
                self.canvas_instance.plot_elements["fairmode-target"]["active"]
            ].keys()
        ):
            return None

        # retrieve CRMSE / β·RMSᵤ and Mean Bias / β·RMSᵤ
        point_ind = annotation_index["ind"][0]
        line = self.canvas_instance.plot_elements["fairmode-target"][
            self.canvas_instance.plot_elements["fairmode-target"]["active"]
        ][data_label]["plot"][point_ind]
        x = line.get_xdata()[0]
        y = line.get_ydata()[0]

        # get colour for data label
        colour = self.canvas_instance.read_instance.plotting_params[data_label][
            "colour"
        ]

        # convert data label colour to hex code
        hex_colour = get_hex_code(colour)

        # each point is one station - name it first, as on the map
        (
            station_names,
            station_references,
            area_classifications,
            station_type_classifications,
        ) = getattr(
            self.canvas_instance, "fairmode_target_stations", ([], [], [], [])
        )
        if point_ind < len(station_names):
            text_label += ('<font color="{0}">Station: {1}</font><br>').format(
                hex_colour, station_names[point_ind]
            )
            text_label += ('<font color="{0}">Reference: {1}</font><br>').format(
                hex_colour, station_references[point_ind]
            )
            if point_ind < len(area_classifications):
                classification = area_classifications[point_ind]
                if isinstance(classification, str) and (
                    classification.lower() != "nan"
                ):
                    text_label += (
                        '<font color="{0}">Area type: {1}</font><br>'
                    ).format(hex_colour, classification)
            if point_ind < len(station_type_classifications):
                classification = station_type_classifications[point_ind]
                if isinstance(classification, str) and (
                    classification.lower() != "nan"
                ):
                    text_label += (
                        '<font color="{0}">Station type: {1}</font><br>'
                    ).format(hex_colour, classification)

        # add text label
        text_label += ('<font color="{0}">{1}</font>').format(
            hex_colour,
            Legend.get_display_label(self.canvas_instance.read_instance, data_label),
        )
        # CRMSE
        text_label += ('<br><font color="{0}">{1}: {2:.{3}f}</font>').format(
            hex_colour,
            "CRMSE / β·RMSᵤ",
            x,
            self.canvas_instance.plot_characteristics["fairmode-target"][
                "marker_annotate_rounding"
            ],
        )
        # MB
        text_label += ('<br><font color="{0}">{1}: {2:.{3}f}</font>').format(
            hex_colour,
            "MB / β·RMSᵤ",
            y,
            self.canvas_instance.plot_characteristics["fairmode-target"][
                "marker_annotate_rounding"
            ],
        )

        # update tooltip
        self.canvas_instance.figure.canvas.setToolTip(text_label)

        return None

    def update_fairmode_statsummary_annotation(self, annotation_index, data_label):
        """
        Update the tooltip annotation for a hovered point on the FAIRMODE statistics summary plot

        Parameters
        ----------
        annotation_index : dict
            Dictionary containing the index of the hovered point
        data_label : str
            Data label
        """

        # initialise annotation text
        text_label = ""

        # do not annotate if plot is cleared
        if (
            data_label
            not in self.canvas_instance.plot_elements["fairmode-statsummary"][
                self.canvas_instance.plot_elements["fairmode-statsummary"]["active"]
            ].keys()
        ):
            return None

        # retrieve CRMSE / β·RMSᵤ and Mean Bias / β·RMSᵤ
        point_ind = annotation_index["ind"][0]
        line = self.canvas_instance.plot_elements["fairmode-statsummary"][
            self.canvas_instance.plot_elements["fairmode-statsummary"]["active"]
        ][data_label]["plot"][point_ind]

        # get closest value to the point currently hovered
        x = line.get_xdata()
        closest_ind = int(np.argmin(np.abs(np.asarray(x) - self.xdata)))
        closest_value = x[closest_ind]

        # get colour for data label
        colour = self.canvas_instance.read_instance.plotting_params[data_label][
            "colour"
        ]

        # convert data label colour to hex code
        hex_colour = get_hex_code(colour)

        # only the middle-zone row keeps a station behind each point -
        # the collapsed "_left"/"_right" dots can stand for more than one
        row_titles = getattr(
            self.canvas_instance.plotting, "fairmode_statsummary_row_titles", {}
        ).get(data_label, [])
        row = row_titles[point_ind] if point_ind < len(row_titles) else None
        row_station_indices = getattr(
            self.canvas_instance, "fairmode_statsummary_row_station_indices", {}
        )
        if (data_label, row) in row_station_indices:
            station_inds = row_station_indices[(data_label, row)]
            if closest_ind < len(station_inds):
                (
                    station_names,
                    station_references,
                    area_classifications,
                    station_type_classifications,
                ) = getattr(
                    self.canvas_instance,
                    "fairmode_statsummary_stations",
                    ([], [], [], []),
                )
                station_idx = station_inds[closest_ind]
                if station_idx < len(station_names):
                    text_label += (
                        '<font color="{0}">Station: {1}</font><br>'
                    ).format(hex_colour, station_names[station_idx])
                    text_label += (
                        '<font color="{0}">Reference: {1}</font><br>'
                    ).format(hex_colour, station_references[station_idx])
                    if station_idx < len(area_classifications):
                        classification = area_classifications[station_idx]
                        if isinstance(classification, str) and (
                            classification.lower() != "nan"
                        ):
                            text_label += (
                                '<font color="{0}">Area type: {1}</font><br>'
                            ).format(hex_colour, classification)
                    if station_idx < len(station_type_classifications):
                        classification = station_type_classifications[station_idx]
                        if isinstance(classification, str) and (
                            classification.lower() != "nan"
                        ):
                            text_label += (
                                '<font color="{0}">Station type: {1}</font><br>'
                            ).format(hex_colour, classification)

        # add text label
        display_label = Legend.get_display_label(
            self.canvas_instance.read_instance, data_label
        )
        text_label += f'<font color="{hex_colour}">{display_label}</font>'

        # CRMSE
        rounding = self.canvas_instance.plot_characteristics["fairmode-statsummary"][
            "marker_annotate_rounding"
        ]
        text_label += (
            f'<br><font color="{hex_colour}">x: {closest_value:.{rounding}f}</font>'
        )

        # update tooltip
        self.canvas_instance.figure.canvas.setToolTip(text_label)

        return None

    def update_distribution_annotation(self, annotation_index):
        """
        Update the tooltip annotation for a hovered point on the distribution plot

        Parameters
        ----------
        annotation_index : dict
            Dictionary containing the index of the hovered point
        """

        # initialise annotation text
        text_label = ""

        # iterate through active data labels
        for data_label in self.canvas_instance.plot_elements["data_labels_active"]:
            # skip observations for bias plot
            if (
                self.canvas_instance.plot_elements["distribution"]["active"] == "bias"
            ) and (
                data_label == self.canvas_instance.read_instance.observations_data_label
            ):
                continue

            # do not annotate if plot is cleared
            if (
                data_label
                not in self.canvas_instance.plot_elements["distribution"][
                    self.canvas_instance.plot_elements["distribution"]["active"]
                ].keys()
            ):
                continue

            # retrieve concentration and density
            line = self.canvas_instance.plot_elements["distribution"][
                self.canvas_instance.plot_elements["distribution"]["active"]
            ][data_label]["plot"][0]
            concentration = line.get_xdata()[annotation_index["ind"][0]]
            density = line.get_ydata()[annotation_index["ind"][0]]

            # first valid data label?
            if not text_label:
                # update vline position
                self.update_vline_position()

                # "Station statistic" x-axis is the stat's own label, not the species
                station_statistic = self.canvas_instance.plot_characteristics[
                    "distribution"
                ].get("station_statistic")
                if station_statistic not in (None, "", "None"):
                    stats_dict = {
                        **self.canvas_instance.read_instance.basic_stats,
                        **self.canvas_instance.read_instance.modbias_stats,
                    }
                    x_label = stats_dict[station_statistic]["label"]
                else:
                    x_label = self.canvas_instance.read_instance.species[0]

                # create annotation text
                text_label += (
                    "<p style='white-space:pre'><i>{0}: {1:.{2}f}</i>"
                ).format(
                    x_label,
                    concentration,
                    self.canvas_instance.plot_characteristics["distribution"][
                        "marker_annotate_rounding"
                    ],
                )

            # get colour for data label
            colour = self.canvas_instance.read_instance.plotting_params[data_label][
                "colour"
            ]

            # convert data label colour to hex code
            hex_colour = get_hex_code(colour)

            # add text label
            text_label += ('<br><font color="{0}">{1}: {2:.{3}f}</font>').format(
                hex_colour,
                Legend.get_display_label(self.canvas_instance.read_instance, data_label),
                density,
                self.canvas_instance.plot_characteristics["distribution"][
                    "marker_annotate_rounding"
                ],
            )

        # update tooltip and show vline
        self.canvas_instance.figure.canvas.setToolTip(text_label)
        self.canvas_instance.canvas_annotation_vline.show()

        return None

    def update_histogram_annotation(self, annotation_index):
        """
        Update the tooltip annotation for a hovered bin on the histogram plot

        Parameters
        ----------
        annotation_index : dict
            Dictionary containing the index of the hovered point
        """

        # initialise annotation text
        text_label = ""

        # iterate through active data labels
        for data_label in self.canvas_instance.plot_elements["data_labels_active"]:
            # skip observations for bias plot
            if (
                self.canvas_instance.plot_elements["histogram"]["active"] == "bias"
            ) and (
                data_label == self.canvas_instance.read_instance.observations_data_label
            ):
                continue

            # do not annotate if plot is cleared
            if (
                data_label
                not in self.canvas_instance.plot_elements["histogram"][
                    self.canvas_instance.plot_elements["histogram"]["active"]
                ].keys()
            ):
                continue

            # the picked vertex is a bin edge, not its centre - convert;
            # the last vertex just repeats the final edge, fold it back
            line = self.canvas_instance.plot_elements["histogram"][
                self.canvas_instance.plot_elements["histogram"]["active"]
            ][data_label]["plot"][0]
            edges = line.get_xdata()
            bin_ind = min(annotation_index["ind"][0], len(edges) - 2)
            concentration = (edges[bin_ind] + edges[bin_ind + 1]) / 2.0
            density = line.get_ydata()[annotation_index["ind"][0]]

            # first valid data label?
            if not text_label:
                # update vline position
                self.update_vline_position()

                # "Station statistic" x-axis is the stat's own label, not the species
                station_statistic = self.canvas_instance.plot_characteristics[
                    "histogram"
                ].get("station_statistic")
                if station_statistic not in (None, "", "None"):
                    stats_dict = {
                        **self.canvas_instance.read_instance.basic_stats,
                        **self.canvas_instance.read_instance.modbias_stats,
                    }
                    x_label = stats_dict[station_statistic]["label"]
                else:
                    x_label = self.canvas_instance.read_instance.species[0]

                # create annotation text
                text_label += (
                    "<p style='white-space:pre'><i>{0}: {1:.{2}f}</i>"
                ).format(
                    x_label,
                    concentration,
                    self.canvas_instance.plot_characteristics["histogram"][
                        "marker_annotate_rounding"
                    ],
                )

            # get colour for data label
            colour = self.canvas_instance.read_instance.plotting_params[data_label][
                "colour"
            ]

            # convert data label colour to hex code
            hex_colour = get_hex_code(colour)

            # add text label
            text_label += ('<br><font color="{0}">{1}: {2:.{3}f}</font>').format(
                hex_colour,
                Legend.get_display_label(self.canvas_instance.read_instance, data_label),
                density,
                self.canvas_instance.plot_characteristics["histogram"][
                    "marker_annotate_rounding"
                ],
            )

        # update tooltip and show vline
        self.canvas_instance.figure.canvas.setToolTip(text_label)
        self.canvas_instance.canvas_annotation_vline.show()

        return None

    def update_taylor_annotation(self, annotation_index, data_label):
        """
        Update the tooltip annotation for a hovered point on the Taylor diagram plot

        Parameters
        ----------
        annotation_index : dict
            Dictionary containing the index of the hovered point
        """

        # initialise annotation text
        text_label = ""

        # do not annotate if plot is cleared
        if (
            data_label
            not in self.canvas_instance.plot_elements["taylor"][
                self.canvas_instance.plot_elements["taylor"]["active"]
            ].keys()
        ):
            return None

        # retrieve time and concentration
        line = self.canvas_instance.plot_elements["taylor"][
            self.canvas_instance.plot_elements["taylor"]["active"]
        ][data_label]["plot"][0]
        point_ind = annotation_index["ind"][0]
        corr_stat = line.get_xdata()[point_ind]
        stddev = line.get_ydata()[point_ind]

        # get colour for data label
        colour = self.canvas_instance.read_instance.plotting_params[data_label][
            "colour"
        ]

        # convert data label colour to hex code
        hex_colour = get_hex_code(colour)

        # in "perstation" mode each point is one station, so name it first -
        # in the default aggregated mode a point pools every selected
        # station, so there is no single station to name
        perstation_stations = getattr(
            self.canvas_instance, "taylor_perstation_stations", {}
        )
        if data_label in perstation_stations:
            station_names, station_references = perstation_stations[data_label]
            if point_ind < len(station_names):
                text_label += ('<font color="{0}">Station: {1}</font><br>').format(
                    hex_colour, station_names[point_ind]
                )
                text_label += (
                    '<font color="{0}">Reference: {1}</font><br>'
                ).format(hex_colour, station_references[point_ind])

        # add text label
        text_label += ('<font color="{0}">{1}</font>').format(
            hex_colour,
            Legend.get_display_label(self.canvas_instance.read_instance, data_label),
        )
        # corr stat
        text_label += ('<br><font color="{0}">{1}: {2:.{3}f}</font>').format(
            hex_colour,
            self.canvas_instance.taylor_corr_stat.currentText(),
            np.cos(corr_stat),
            self.canvas_instance.plot_characteristics["taylor"][
                "marker_annotate_rounding"
            ],
        )
        # stddev
        text_label += ('<br><font color="{0}">{1}: {2:.{3}f}</font>').format(
            hex_colour,
            "StdDev",
            stddev,
            self.canvas_instance.plot_characteristics["taylor"][
                "marker_annotate_rounding"
            ],
        )

        # update tooltip
        self.canvas_instance.figure.canvas.setToolTip(text_label)

        return None

    def update_periodic_annotation(self, annotation_index, resolution):
        """
        Update the tooltip annotation for a hovered point on the periodic plot

        Parameters
        ----------
        annotation_index : dict
            Dictionary containing the index of the hovered point
        resolution : str
            Temporal resolution
        """

        # initialise annotation text
        text_label = ""

        # iterate through active data labels
        for data_label in self.canvas_instance.plot_elements["data_labels_active"]:
            # skip observations for bias plot
            if (
                self.canvas_instance.plot_elements["periodic"]["active"] == "bias"
                and data_label
                == self.canvas_instance.read_instance.observations_data_label
            ):
                continue

            # do not annotate if plot is cleared
            if (
                data_label
                not in self.canvas_instance.plot_elements["periodic"][
                    self.canvas_instance.plot_elements["periodic"]["active"]
                ].keys()
            ):
                continue

            # retrieve time and concentration
            line = self.canvas_instance.plot_elements["periodic"][
                self.canvas_instance.plot_elements["periodic"]["active"]
            ][data_label]["plot_" + resolution][0]
            time = line.get_xdata()[annotation_index["ind"][0]]
            concentration = line.get_ydata()[annotation_index["ind"][0]]

            # first valid data label?
            if not text_label:
                # update vline position
                self.update_vline_position()

                # create annotation text
                if resolution == "hour":
                    resolution_text = "Hour"
                    time_text = time
                else:
                    time_options = [
                        self.canvas_instance.temporal_axis_mapping_dict["long"][
                            resolution
                        ][xtick]
                        for xtick in self.canvas_instance.periodic_xticks[resolution]
                    ]
                    if resolution == "dayofweek":
                        time_text = time_options[time]
                        resolution_text = "Day"
                    elif resolution == "month":
                        time_text = time_options[time - 1]
                        resolution_text = "Month"
                text_label += ("<p style='white-space:pre'><i>{0}: {1}</i>").format(
                    resolution_text, time_text
                )

            # get colour for data label
            colour = self.canvas_instance.read_instance.plotting_params[data_label][
                "colour"
            ]

            # convert data label colour to hex code
            hex_colour = get_hex_code(colour)

            # add text label
            text_label += ('<br><font color="{0}">{1}: {2:.{3}f}</font>').format(
                hex_colour,
                Legend.get_display_label(self.canvas_instance.read_instance, data_label),
                concentration,
                self.canvas_instance.plot_characteristics["periodic"][
                    "marker_annotate_rounding"
                ],
            )

        # update tooltip and show vline
        self.canvas_instance.figure.canvas.setToolTip(text_label)
        self.canvas_instance.canvas_annotation_vline.show()

        return None

    def update_periodic_violin_annotation(self, annotation_index, resolution):
        """
        Update the tooltip annotation for a hovered point on the periodic violin plot

        Parameters
        ----------
        annotation_index : dict
            Dictionary containing the index of the hovered point
        resolution : str
            Temporal resolution
        """

        # initialise annotation text
        text_label = ""

        # iterate through active data labels
        for data_label in self.canvas_instance.plot_elements["data_labels_active"]:
            # skip observations for bias plot
            if (
                self.canvas_instance.plot_elements["periodic-violin"]["active"]
                == "bias"
                and data_label
                == self.canvas_instance.read_instance.observations_data_label
            ):
                continue

            # do not annotate if plot is cleared
            if (
                data_label
                not in self.canvas_instance.plot_elements["periodic-violin"][
                    self.canvas_instance.plot_elements["periodic-violin"]["active"]
                ].keys()
            ):
                continue

            # retrieve time and concentration
            line = self.canvas_instance.plot_elements["periodic-violin"][
                self.canvas_instance.plot_elements["periodic-violin"]["active"]
            ][data_label]["Median_plot_" + resolution][0]
            time = line.get_xdata()[annotation_index["ind"][0]]
            concentration = line.get_ydata()[annotation_index["ind"][0]]

            # first valid data label?
            if not text_label:
                # update vline position
                self.update_vline_position()

                # create annotation text
                if resolution == "hour":
                    resolution_text = "Hour"
                    time_text = time
                else:
                    time_options = [
                        self.canvas_instance.temporal_axis_mapping_dict["long"][
                            resolution
                        ][xtick]
                        for xtick in self.canvas_instance.periodic_xticks[resolution]
                    ]
                    if resolution == "dayofweek":
                        time_text = time_options[time]
                        resolution_text = "Day"
                    elif resolution == "month":
                        time_text = time_options[time - 1]
                        resolution_text = "Month"
                text_label += ("<p style='white-space:pre'><i>{0}: {1}</i>").format(
                    resolution_text, time_text
                )

            # get colour for data label
            colour = self.canvas_instance.read_instance.plotting_params[data_label][
                "colour"
            ]

            # convert data label colour to hex code
            hex_colour = get_hex_code(colour)

            # add text label
            text_label += ('<br><font color="{0}">{1}: {2:.{3}f}</font>').format(
                hex_colour,
                Legend.get_display_label(self.canvas_instance.read_instance, data_label),
                concentration,
                self.canvas_instance.plot_characteristics["periodic-violin"][
                    "marker_annotate_rounding"
                ],
            )

        # update tooltip and show vline
        self.canvas_instance.figure.canvas.setToolTip(text_label)
        self.canvas_instance.canvas_annotation_vline.show()

        return None

    def update_vline_position(self):
        """
        Update the position of the vertical line on hover
        """

        # get current canvas width / height
        (
            canvas_width,
            canvas_height,
        ) = self.canvas_instance.figure.canvas.get_width_height()

        # get axis ylim (in data coordinates)
        ylim = self.ax.get_ylim()

        # transform matplotlib ylim data coordinates to display coordinates, handling pixel scaling
        ymin_display_mpl = round(
            self.ax.transData.transform([0, ylim[0]])[1]
            / self.canvas_instance.read_instance.devicePixelRatio()
        )
        ymax_display_mpl = round(
            self.ax.transData.transform([0, ylim[1]])[1]
            / self.canvas_instance.read_instance.devicePixelRatio()
        )

        # transform matplotlib display coordinates to Qt display coordinates
        ymin_display_qt = int(canvas_height - ymin_display_mpl)
        ymax_display_qt = int(canvas_height - ymax_display_mpl)

        # calculate length of vline to plot
        vline_length = ymin_display_qt - ymax_display_qt

        # update vline position
        self.canvas_instance.canvas_annotation_vline.setGeometry(
            self.x, ymax_display_qt, 1, vline_length
        )

        return None
