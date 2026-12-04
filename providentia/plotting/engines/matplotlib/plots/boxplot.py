""" Boxplot drawn with matplotlib """
import copy

import matplotlib.pyplot as plt
import numpy as np

from ....plots.boxplot import BoxplotPlot
from ....plot_aux import get_multispecies_aliases
from .... import plot_formatting
from .....dashboard.components.legend import Legend


class BoxplotMatplotlib(BoxplotPlot):
    """Boxplot drawn with matplotlib, held by PlottingMatplotlib as self.boxplot"""

    def __init__(self, plotting):
        """
        Initialise the BoxplotMatplotlib instance.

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

    def make_boxplot(
        self,
        relevant_axis,
        networkspeci,
        data_labels,
        plot_characteristics,
        plot_options,
    ):
        """
        Renders box-and-whisker plots to visualise data distributions across observations and models.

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

        # get the networkspecies shown and the values of each box
        networkspecies, boxes = self.get_data(networkspeci, data_labels, plot_options)

        # iterate through networkspecies
        ns_current = 0
        # positions is otherwise only set inside the "have some data labels
        # to plot" branch below - if every data label ends up filtered out
        # for every networkspeci (e.g. every legend entry hidden), it is
        # still read afterwards to set (empty) xticks, so it must exist
        # regardless of whether anything was actually plotted
        positions = []
        for ns in networkspecies:
            # data labels of the boxes of this networkspeci
            cut_data_labels = [data_label for data_label, _ in boxes[ns]]

            # only proceed if have some data labels to plot
            if len(cut_data_labels) > 0:
                # get data label width and spacing
                if (
                    ("individual" in plot_options)
                    or ("obs" in plot_options)
                    or (len(networkspecies) == 1)
                    or (len(cut_data_labels) == 1)
                ):
                    widths = self.plot_characteristics["group_widths"]["singlespecies"]
                else:
                    available_width = self.plot_characteristics["group_widths"][
                        "multispecies"
                    ]
                    remainder_width = 1.0 - available_width
                    start_point = -0.5 + (remainder_width / 2.0)
                    widths = available_width / (len(cut_data_labels) + 0.15)
                    spacing = (available_width - (widths * len(cut_data_labels))) / (
                        len(cut_data_labels) - 1
                    )

                # get plot positions
                if (
                    ("individual" in plot_options)
                    or ("obs" in plot_options)
                    or (len(cut_data_labels) == 1)
                ):
                    positions = [ns_current]
                elif len(networkspecies) == 1:
                    positions = np.arange(len(cut_data_labels))
                else:
                    positions = [
                        (
                            (start_point + (widths / 2.0))
                            + (spacing * data_label_ii)
                            + (widths * data_label_ii)
                        )
                        + ns_current
                        for data_label_ii in range(len(cut_data_labels))
                    ]

                # iterate ns_current
                ns_current += 1

                # iterate through the boxes making plot
                for data_label_ii, (data_label, data_array) in enumerate(boxes[ns]):
                    # make boxplot
                    boxplot = self.ax.boxplot(
                        x=data_array,
                        positions=[positions[data_label_ii]],
                        widths=widths,
                        **self.plot_characteristics["plot"],
                    )

                    # set box colour
                    for element in ["boxes", "whiskers", "fliers", "medians", "caps"]:
                        plt.setp(
                            boxplot[element],
                            color=self.plotting.read_instance.plotting_params[data_label][
                                "colour"
                            ],
                        )
                    # set fill colour to be white
                    for patch in boxplot["boxes"]:
                        patch.set(facecolor="white")

                    # track plot elements
                    if self.plotting.read_instance.mode not in ["report"]:
                        self.plotting.track_plot_elements(
                            data_label, "boxplot", "plot_{}".format(ns), boxplot, bias=False
                        )

        # set xticklabels
        # labels for multispecies plot
        xtick_params = copy.deepcopy(self.plot_characteristics["xtick_params"])
        xticklabel_params = copy.deepcopy(self.plot_characteristics["xticklabels"])
        if ("multispecies" in plot_options) & (
            len(networkspecies) > 1
        ):
            xticks = np.arange(len(networkspecies))
            # if all networks or species are same, drop them from xtick label
            networks = [ns.split("|")[0] for ns in networkspecies]
            species = [ns.split("|")[1] for ns in networkspecies]
            if len(np.unique(networks)) == 1:
                xtick_labels = copy.deepcopy(species)
            elif len(np.unique(species)) == 1:
                xtick_labels = copy.deepcopy(networks)
            else:
                xtick_labels = copy.deepcopy(networkspecies)
            # get aliases for multispecies (if have any)
            xtick_labels, xlabel = get_multispecies_aliases(xtick_labels)

            # set xlabel if xlabels have changed due to alias, and have one to set
            if xlabel != "":
                self.plot_characteristics["xlabel"]["xlabel"] = xlabel
                self.ax.set_xlabel(**self.plot_characteristics["xlabel"])
        # labels for standard plot
        else:
            xticks = positions
            xtick_labels = [
                Legend.get_display_label(self.plotting.read_instance, data_label)
                for data_label in cut_data_labels
            ]

        # modify xticks to be horizontal as just have 1 label
        if len(xtick_labels) == 1:
            xtick_params["rotation"] = 0
            xticklabel_params = {}

        # set xticks / xticklabels
        if self.plotting.read_instance.mode == "dashboard":
            # dashboard panels are narrower than a report/library figure and
            # change width with the layout, so work out whether the category
            # labels can be shown without clashing or running off screen,
            # rather than always drawing them at the fixed rotation used
            # elsewhere
            shown = plot_formatting.fit_xticklabels(
                self.ax, xtick_labels, xtick_params, xticklabel_params,
                xticks=xticks,
            )
            self.plotting.canvas_instance.xtick_cache["boxplot"] = {
                "xticks": xticks,
                "xtick_labels": xtick_labels,
                "xtick_params": xtick_params,
                "xticklabel_params": xticklabel_params,
            }
            self.plotting.canvas_instance.sync_xlabels_checkbox("boxplot", shown)
        else:
            self.ax.set_xticks(xticks)
            self.ax.xaxis.set_tick_params(**xtick_params)
            self.ax.set_xticklabels(xtick_labels, **xticklabel_params)
