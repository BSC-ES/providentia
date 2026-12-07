""" FAIRMODE target plot drawn with matplotlib """
import matplotlib.lines as mlines
import matplotlib.pyplot as plt
import numpy as np

from ....plots.fairmode_target import FairmodeTargetPlot
from ..plot_formatting import set_axis_title
from ....plotting import fairmode_settings


class FairmodeTargetMatplotlib(FairmodeTargetPlot):
    """FAIRMODE target drawn with matplotlib, held by PlottingMatplotlib as self.fairmode_target"""

    def __init__(self, plotting):
        """
        Initialise the FairmodeTargetMatplotlib instance.

        Parameters
        ----------
        plotting : object
            The plotting instance (PlottingMatplotlib) that holds this object.
        """

        super().__init__(plotting)

        # axis the plot was last drawn on and its characteristics, set by the drawing method,
        # so that the methods called on that plot afterwards do not need them passed
        self.ax = None
        self.plot_characteristics = None

    def make_fairmode_target(
        self,
        relevant_axis,
        networkspeci,
        data_labels,
        plot_characteristics,
        plot_options,
    ):
        """
        Renders a FAIRMODE Target plot to assess model quality objectives (MQO) and uncertainty.

        Parameters
        ----------
        relevant_axis : object
            Axis to plot on.
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        data_labels : list
            Data arrays to plot.
        plot_characteristics : dict
            Plot characteristics.
        plot_options : list
            Options to configure plot.
        """

        # keep the axis drawn on and its characteristics for the methods called on this plot afterwards
        self.ax = relevant_axis
        self.plot_characteristics = plot_characteristics

        # get the position of each station on the target per model
        target_data = self.get_data(networkspeci, data_labels, self.plot_characteristics)
        if target_data is None:
            return
        classification_type, classifications, models, complete = target_data
        self.annotate_text, self.annotate_colour = self.get_annotation(
            networkspeci, models, self.plot_characteristics
        )

        # draw the target: circles, side texts and diagonals
        self.draw_target()

        # iterate through models
        for data_label, model in models.items():
            # create list for track_plot_elements; kept on the plotting object,
            # where the hover looks for it
            self.plotting.fairmode_target_plot = []

            # plot data
            # we need to create the plot point by point to be able to set the marker
            # depending on the area classification since Matplotlib doesn't have a way to
            # set different markers at the same time
            for x, y, classification in zip(model["x"], model["y"], classifications):
                if (
                    classification
                    not in self.plot_characteristics["markers"][
                        f"{classification_type}_classification"
                    ].keys()
                ):
                    marker = "h"
                else:
                    marker = self.plot_characteristics["markers"][
                        f"{classification_type}_classification"
                    ][classification]
                stations_dots = self.ax.plot(
                    x,
                    y,
                    markeredgecolor=self.plotting.read_instance.plotting_params[data_label][
                        "colour"
                    ],
                    marker=marker,
                    **self.plot_characteristics["plot"],
                )
                self.plotting.fairmode_target_plot.append(stations_dots[0])

            # track plot elements
            if self.plotting.read_instance.mode not in ["report"]:
                self.plotting.track_plot_elements(
                    data_label,
                    "fairmode-target",
                    "plot",
                    self.plotting.fairmode_target_plot,
                    bias=False,
                )

        # a model with no valid value at any station stops the plot there (see get_data)
        if not complete:
            return

        self.refresh_legend(self.ax, self.plot_characteristics)

        # add title if using dashboard
        if self.plotting.read_instance.mode not in ["report", "library"]:
            set_axis_title(
                self.plotting.read_instance,
                self.ax,
                fairmode_settings[networkspeci.split("|")[1]]["title"],
                self.plot_characteristics,
            )

    def draw_target(self):
        """
        Draws the target of the FAIRMODE target plot: its background circle, the circles of
        radius 1 (continuous line) and 0.5 (dotted line), the text on its four sides, and
        the diagonals.
        """

        # add target
        main_circle = plt.Circle(**self.plot_characteristics["auxiliar"]["circle"]["main"])
        self.ax.add_patch(main_circle)

        # add a black circle with radius 1 (continuous line)
        big_circle = plt.Circle(**self.plot_characteristics["auxiliar"]["circle"]["big"])
        self.ax.add_patch(big_circle)

        # add a black circle with radius 0.5 (dotted line)
        small_circle = plt.Circle(**self.plot_characteristics["auxiliar"]["circle"]["small"])
        self.ax.add_patch(small_circle)

        # add text in the sides
        self.ax.text(
            **self.plot_characteristics["auxiliar"]["sides"]["top"],
            transform=self.ax.transAxes,
        )
        self.ax.text(
            **self.plot_characteristics["auxiliar"]["sides"]["bottom"],
            transform=self.ax.transAxes,
        )
        self.ax.text(
            **self.plot_characteristics["auxiliar"]["sides"]["left"],
            transform=self.ax.transAxes,
        )
        self.ax.text(
            **self.plot_characteristics["auxiliar"]["sides"]["right"],
            transform=self.ax.transAxes,
        )

        # add diagonal lines (y = x and y = -x)
        xmin = np.min(self.plot_characteristics["xticks"]["ticks"])
        xmax = np.max(self.plot_characteristics["xticks"]["ticks"])
        ymin = np.min(self.plot_characteristics["yticks"]["ticks"])
        ymax = np.max(self.plot_characteristics["yticks"]["ticks"])
        self.ax.plot(
            [xmin, xmax],
            [ymin, ymax],
            **self.plot_characteristics["auxiliar"]["crosses"]["increasing"],
        )
        self.ax.plot(
            [xmin, xmax],
            [ymax, ymin],
            **self.plot_characteristics["auxiliar"]["crosses"]["decreasing"],
        )

    def refresh_legend(self, relevant_axis, plot_characteristics):
        """
        Add or remove the FAIRMODE target classification legend, from the
        station classifications already cached on canvas_instance by the
        last full draw - lets the dashboard's "Legend" checkbox toggle it
        without redoing the whole plot.

        Parameters
        ----------
        relevant_axis : object
            Axis to plot on.
        plot_characteristics : dict
            Plot characteristics.
        """

        # a Legend isn't in ax.lines/artists/patches/texts, so
        # remove_axis_elements() never clears a previous one on its own
        if not plot_characteristics["markers"].get("legend_active", True):
            if relevant_axis.get_legend() is not None:
                relevant_axis.get_legend().remove()
            return

        _, _, area_classifications, station_classifications = getattr(
            self.plotting.canvas_instance, "fairmode_target_stations", ([], [], [], [])
        )
        classification_type = plot_characteristics["markers"]["type"].lower()
        classifications = (
            area_classifications
            if classification_type == "area"
            else station_classifications
        )
        if not len(classifications):
            return

        marker_map = plot_characteristics["markers"][
            f"{classification_type}_classification"
        ]
        legend_elements = [
            mlines.Line2D(
                [],
                [],
                marker=marker_map.get(classification, "h"),
                label=classification,
                **plot_characteristics["markers"]["plot"],
            )
            for classification in np.unique(classifications)
            if classification == classification
        ]
        relevant_axis.legend(
            handles=legend_elements, **plot_characteristics["markers"]["legend"]
        )
