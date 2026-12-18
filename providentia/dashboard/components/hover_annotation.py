""" HoverAnnotation: annotation shown when hovering over the points of the dashboard plots """

import copy

import numpy as np
from PyQt5 import QtCore
from PyQt5.QtWidgets import QToolTip, QWidget

from providentia.auxiliar import correct_plot_type_name
from ..formatting import set_formatting
from ...plotting.plot_aux import get_point_annotation_lines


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
                                    # the dots of a statsummary row are one line, so the
                                    # dot under the pointer is found from its x
                                    if plot_type == "fairmode-statsummary":
                                        annotation_index["xdata"] = event.xdata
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
                    if plot_type in ["timeseries", "distribution", "histogram"]:
                        self.show_line_annotation(plot_type, annotation_index)
                        return None
                    if plot_type in ["periodic", "periodic-violin"]:
                        self.show_line_annotation(plot_type, annotation_index, resolution)
                        return None
                    if plot_type == "map":
                        self.show_point_annotation(
                            plot_type,
                            annotation_index,
                            self.canvas_instance.map_z_stat.currentText(),
                        )
                        return None
                    if plot_type in [
                        "scatter",
                        "taylor",
                        "fairmode-target",
                        "fairmode-statsummary",
                    ]:
                        self.show_point_annotation(
                            plot_type, annotation_index, data_label=data_label
                        )
                        return None

        return None

    def show_line_annotation(self, plot_type, annotation_index, resolution=None):
        """
        Show the hover box of a plot with the vertical line: its title with the value under
        the pointer, then one line per data label in its colour with its value, as the
        get_annotation of the plot describes it and with the values its get_annotation_values
        reads; and the vertical line under the pointer

        Parameters
        ----------
        plot_type : str
            Plot hovered (e.g. timeseries)
        annotation_index : dict
            Dictionary containing the index of the hovered point
        resolution : str, optional
            Temporal resolution hovered, for the periodic plots (hour, dayofweek, month)
        """

        # the object of the plot, e.g. plotting.periodic_violin for periodic-violin
        plot = getattr(self.canvas_instance.plotting, correct_plot_type_name(plot_type))
        plot_characteristics = self.canvas_instance.plot_characteristics[plot_type]

        # the periodic plots' box depends on the temporal resolution hovered
        if resolution is None:
            annotation_values = plot.get_annotation_values(annotation_index)
        else:
            annotation_values = plot.get_annotation_values(annotation_index, resolution)
        if annotation_values is None:
            return None
        data_labels, title_value, values = annotation_values
        if resolution is None:
            annotation = plot.get_annotation(data_labels, plot_characteristics)
        else:
            annotation = plot.get_annotation(data_labels, plot_characteristics, resolution)
        # a time (the timeseries) is written with the format of its plot, a number (e.g. the
        # concentration of the distribution) with the decimals of the values, and a text
        # (e.g. the period of the periodic plots) is already written
        if "title_format" in annotation:
            title_value = title_value.strftime(annotation["title_format"])
        elif not isinstance(title_value, str):
            title_value = "{0:.{1}f}".format(title_value, annotation["rounding"])

        text_label = "<p style='white-space:pre'><i>{0}: {1}</i>".format(
            annotation["title"], title_value
        )
        for line, value in zip(annotation["lines"], values):
            text_label += '<br><font color="{0}">{1}: {2:.{3}f}</font>'.format(
                line["colour"], line["label"], value, annotation["rounding"]
            )
        text_label += "</p>"

        self.update_vline_position()
        self.canvas_instance.figure.canvas.setToolTip(text_label)
        self.canvas_instance.canvas_annotation_vline.show()

        return None

    def show_point_annotation(self, plot_type, annotation_index, zstat=None, data_label=None):
        """
        Show the hover box of a plot whose points are hovered one at a time: its title and
        colour if it has them, then one line per value, as the get_annotation of the plot
        describes it and with the values its get_annotation_values reads

        Parameters
        ----------
        plot_type : str
            Plot hovered (e.g. map)
        annotation_index : dict
            Dictionary containing the index of the hovered point
        zstat : str, optional
            Name of the statistic shown, for the map
        data_label : str, optional
            Data label of the point hovered, for the plots whose box depends on it (e.g.
            scatter)
        """

        plot = getattr(self.canvas_instance.plotting, correct_plot_type_name(plot_type))
        plot_characteristics = self.canvas_instance.plot_characteristics[plot_type]

        # the box of the map depends on its statistic, the others on the data label hovered
        if data_label is None:
            values = plot.get_annotation_values(annotation_index)
            annotation = plot.get_annotation(plot_characteristics, zstat)
        else:
            values = plot.get_annotation_values(annotation_index, data_label)
            annotation = plot.get_annotation(data_label, plot_characteristics)
        if values is None:
            return None

        lines = get_point_annotation_lines(annotation, values)
        if annotation["title"] is not None:
            lines.insert(0, annotation["title"])

        text_label = "<br>".join(lines)
        if annotation["colour"] is not None:
            text_label = '<font color="{0}">{1}</font>'.format(annotation["colour"], text_label)
        text_label = "<p style='white-space:pre'>{0}</p>".format(text_label)

        self.canvas_instance.figure.canvas.setToolTip(text_label)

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
