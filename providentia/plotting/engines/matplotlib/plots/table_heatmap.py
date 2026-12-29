""" Heatmap drawn with matplotlib """
import copy

import matplotlib
from packaging.version import Version
import pandas as pd
import seaborn as sns

from ....plots.table_heatmap import TableHeatmapPlot
from ....plot_aux import round_decimal_places
from .. import plot_formatting
from .....statistics import (
    generate_colourbar,
    get_z_statistic_comboboxes,
    resolve_colourmap,
)
from .....dashboard.components.legend import Legend


class TableHeatmapMatplotlib(TableHeatmapPlot):
    """Heatmap drawn with matplotlib, held by PlottingMatplotlib as self.heatmap"""

    def __init__(self, plotting):
        """
        Initialise the TableHeatmapMatplotlib instance.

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

    def make_heatmap(
        self,
        relevant_axis,
        networkspeci,
        data_labels,
        plot_characteristics,
        plot_options,
        zstat=None,
        subsection=None,
        plotting_paradigm=None,
        stats_df=None,
    ):
        """
        Renders a statistical heatmap using Seaborn to visualise performance metrics across observations and models.

        Parameters
        ----------
        relevant_axis : object
            Axis to plot on.
        networkspeci : str or list
            Current networkspeci (e.g. EBAS|sconco3), or the networkspecies shown together.
        data_labels : list
            Data arrays to plot.
        plot_characteristics : dict
            Plot characteristics.
        plot_options : list
            Options to configure plot.
        zstat : str, optional
            Statistic.
        subsection : str, optional
            Currently active subsection.
        plotting_paradigm : str, optional
            Plotting paradigm (summary or station report).
        stats_df : pandas dataframe, optional
            Dataframe of previously calculated statistics.
        """

        # keep the axis drawn on and its characteristics for the methods called on this plot afterwards
        self.ax = relevant_axis
        self.plot_characteristics = plot_characteristics

        # get the statistic per row and data label
        stats_df, subsections, networkspecies, bias = self.get_data(
            networkspeci,
            data_labels,
            plot_options,
            zstat=zstat,
            subsection=subsection,
            plotting_paradigm=plotting_paradigm,
            stats_df=stats_df,
        )

        # determine if want to add annotations or not from plot_options
        if "annotate" in plot_options:
            # get rounded labels
            decimal_places = self.plot_characteristics["round_decimal_places"]["table"]
            if Version(pd.__version__) >= Version("2.1.0"):
                annotate = stats_df.map(
                    lambda x: round_decimal_places(x, decimal_places)
                )
            else:
                annotate = stats_df.applymap(
                    lambda x: round_decimal_places(x, decimal_places)
                )
        else:
            annotate = False

        # plot heatmap - coloured by what the statistic measures, the same way
        # the map is (see resolve_colourmap()), so a signed bias reads
        # diverging and an error reads as one continuous scale. Only the
        # colourmaps of the preset are used, a heatmap having no basemap for
        # its land and ocean colours to apply to
        heatmap_kwargs = dict(self.plot_characteristics["plot"])
        if not heatmap_kwargs.get("cmap"):
            colourmap = resolve_colourmap(
                self.plotting.read_instance,
                zstat,
                self.plot_characteristics,
                networkspecies[0].split("|")[-1],
            )
            if colourmap:
                heatmap_kwargs["cmap"] = colourmap
        heatmap = sns.heatmap(
            stats_df,
            ax=self.ax,
            annot=annotate,
            fmt="",
            **heatmap_kwargs,
        )

        # add colourbar in dashboard
        if self.plotting.read_instance.mode == "dashboard":
            self.draw_colourbar(zstat, bias, networkspecies[0], plot_options=plot_options)

        # remove networkspecies-subsections label from y-axis
        self.ax.set_ylabel("")

        # set the tick labels, and the separators and names of a multispecies heatmap
        self.set_ticklabels(stats_df, subsections, networkspecies, plot_options, plotting_paradigm)

        # fit heatmap in its dashboard position
        slot = getattr(self.plotting.canvas_instance, "heatmap_slot", None)
        if (self.plotting.read_instance.mode == "dashboard") and (slot is not None):
            self.fit_in_dashboard(stats_df, slot)

        # track plot elements
        if self.plotting.read_instance.mode not in ["report"]:
            self.plotting.track_plot_elements(
                self.plotting.read_instance.observations_data_label,
                "heatmap",
                "plot",
                [heatmap],
                bias=bias,
            )

    def draw_colourbar(self, zstat, bias, networkspeci, plot_options=None):
        """
        Draws the colourbar of the heatmap in the dashboard, next to the heatmap's
        position (canvas_instance.heatmap_slot), replacing the one of the last draw.

        Parameters
        ----------
        zstat : str
            Statistic.
        bias : bool
            Whether the statistic is a bias.
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        plot_options : list, optional
            Options to configure plot.
        """

        # remove previous colourbar axis, as heatmap axis is reused between updates
        for child_ax in list(self.ax.child_axes):
            if child_ax.get_label() == "heatmap_cb":
                child_ax.remove()
        cb_x, cb_y, cb_width, cb_height = self.plot_characteristics["cb"]["position"]
        slot = getattr(self.plotting.canvas_instance, "heatmap_slot", None)
        fig = self.ax.figure
        cb_ax = self.ax.inset_axes(
            [cb_x, slot.y0 + (slot.height - cb_height) / 2 + cb_y, cb_width, cb_height],
            transform=matplotlib.transforms.blended_transform_factory(
                fig.transFigure
                + matplotlib.transforms.ScaledTranslation(
                    1.0, 0.0, self.ax.transAxes
                ),
                fig.transFigure,
            ),
        )
        cb_ax.set_label("heatmap_cb")
        label_units = (
            self.plotting.read_instance.multispecies_units
            if plot_options
            and ("multispecies" in plot_options)
            and (self.plotting.read_instance.multispecies_units not in [None, ""])
            else None
        )
        generate_colourbar(
            self.plotting.read_instance,
            [self.ax],
            [cb_ax],
            get_z_statistic_comboboxes(zstat, bias=bias),
            self.plot_characteristics,
            networkspeci,
            label_units=label_units,
        )

    def set_ticklabels(self, stats_df, subsections, networkspecies, plot_options, plotting_paradigm):
        """
        Sets the tick labels of the heatmap: the rows (networkspecies or subsections) and,
        outside the dashboard, the columns (data labels); for a multispecies report summary
        with several subsections, also the lines between networkspecies and their names.

        Parameters
        ----------
        stats_df : pandas.DataFrame
            Statistic per row and data label, as drawn.
        subsections : list
            Subsections in the statistics.
        networkspecies : list
            Networkspecies shown.
        plot_options : list
            Options to configure plot.
        plotting_paradigm : str
            Plotting paradigm (summary or station report).
        """

        # if there is only one subsection or station data
        yticklabels = stats_df.index.get_level_values("networkspecies")
        if (plotting_paradigm == "station") or (len(subsections) == 1):
            # for multispecies, remove network names from labels
            # only when there is one network and requested by user in plot_characteristics
            # by defining network_names as False
            networks = [ns.split("|")[0] for ns in networkspecies]
            if (("multispecies" in plot_options)
                and (not self.plot_characteristics["multispecies"]["network_names"])
                and (len(set(networks)) == 1 )
            ):
                if not self.plot_characteristics["multispecies"]["network_names"]:
                    yticklabels = [
                        networkspeci.split("|")[1]
                        if "|" in networkspeci
                        else networkspeci
                        for networkspeci in stats_df.index
                    ]
        # if there is summary data for more than one subsection
        elif (plotting_paradigm == "summary") and (len(subsections) > 1):
            # remove parent names from subsections
            if not self.plot_characteristics["parent_section_names"]:
                yticklabels = []
                for subsection_label in stats_df.index.get_level_values("subsections"):
                    if "·" in subsection_label:
                        subsection_label = subsection_label.split("·")[1]
                    yticklabels.append(subsection_label)

        self.ax.set_yticklabels(
            yticklabels, **self.plot_characteristics["yticklabels"]
        )

        # set xticklabels
        dashboard_slot = getattr(self.plotting.canvas_instance, "heatmap_slot", None)
        fit_heatmap_labels = (self.plotting.read_instance.mode == "dashboard") and (
            dashboard_slot is not None
        )
        if not fit_heatmap_labels:
            if self.plot_characteristics["xtick_params"].get("labelbottom", True):
                self.ax.set_xticklabels(
                    stats_df.columns,
                    **self.plot_characteristics["xticklabels"]
                )
            else:
                self.ax.set_xticklabels([])
                self.ax.set_xlabel("")

        # axis cuts off due to bug in matplotlib 3.1.1 - hack fix
        if Version(matplotlib.__version__) <= Version("3.1.1"):
            if len(stats_df.index) > 1:
                bottom, top = self.ax.get_ylim()
                self.ax.set_ylim(bottom + 0.5, top - 0.5)

        networkspecies = list(stats_df.index.get_level_values("networkspecies")[:: (len(subsections))])
        n_rows = len(subsections) * len(networkspecies)
        n_cols = len(stats_df.columns)

        # format for multispecies
        if "multispecies" in plot_options:
            if self.plot_characteristics["multispecies"]["xmin"]:
                xmin = self.plot_characteristics["multispecies"]["xmin"]
            else:
                if n_rows == n_cols:
                    xmin = -0.35 * n_rows - 0.35 * n_cols
                else:
                    xmin = -0.35 * n_rows + 0.1 * n_cols

            # if we have more than one subsection and we are plotting summaries
            if (len(subsections) > 1) and (plotting_paradigm == "summary"):
                # add horizontal lines to separate networkspecies
                y_separators = []
                for networkspeci_ii in range(len(networkspecies) + 1):
                    y_separators.append(len(subsections) * networkspeci_ii)
                self.ax.hlines(
                    y=y_separators,
                    xmin=xmin,
                    xmax=0,
                    clip_on=False,
                    **self.plot_characteristics["multispecies"]["hlines"],
                )

                # annotate networkspecies names on the left
                for networkspeci, y_separator in zip(networkspecies, y_separators[:-1]):
                    y_position = (len(subsections) / 2) + y_separator
                    # remove network names from networkspecies
                    if not self.plot_characteristics["multispecies"]["network_names"]:
                        networkspeci_label = networkspeci.split("|")[1]
                    else:
                        networkspeci_label = networkspeci

                    if Version(matplotlib.__version__) >= Version("3.3"):
                        self.ax.annotate(
                            text=networkspeci_label,
                            annotation_clip=False,
                            xy=(xmin, y_position),
                            **self.plot_characteristics["multispecies"]["yticklabels"],
                        )
                    else:
                        self.ax.annotate(
                            s=networkspeci_label,
                            annotation_clip=False,
                            xy=(xmin, y_position),
                            **self.plot_characteristics["multispecies"]["yticklabels"],
                        )

        # format for non multispecies
        else:
            # vertically align yticklabels due to bug again in matplotlib - hack fix. Remove in Future!
            for tick in self.ax.get_yticklabels():
                tick.set_verticalalignment("center")

    def fit_in_dashboard(self, stats_df, slot):
        """
        Fits the heatmap in its dashboard position, leaving the space that its labels (left)
        and colourbar (right) actually take outside the axis, and fits its x tick labels.

        Parameters
        ----------
        stats_df : pandas.DataFrame
            Statistic per row and data label, as drawn.
        slot : object
            Position of the heatmap in the dashboard (canvas_instance.heatmap_slot).
        """

        fig = self.ax.figure
        # done twice as colourbar width changes with the axis width
        for _ in range(2):
            tight_bbox = self.ax.get_tightbbox(
                fig.canvas.get_renderer()
            ).transformed(fig.transFigure.inverted())
            ax_bbox = self.ax.get_position()
            left_pad = max(ax_bbox.x0 - tight_bbox.x0, 0)
            right_pad = max(tight_bbox.x1 - ax_bbox.x1, 0)

            # leave the same space on both sides, so heatmap itself is centred
            # in the space, and not the group of labels, heatmap and colourbar
            left_pad = right_pad = max(left_pad, right_pad)

            # do not let very long labels remove the heatmap entirely
            available_width = max(
                slot.width - left_pad - right_pad, slot.width * 0.2
            )

            # scale heatmap, keeping it centred in the available space
            scale = getattr(self.plotting.canvas_instance, "heatmap_scale", 1.0)
            width = available_width * scale
            height = slot.height * scale
            self.ax.set_position(
                [
                    slot.x0 + left_pad + (available_width - width) / 2,
                    slot.y0 + (slot.height - height) / 2,
                    width,
                    height,
                ]
            )
            self.ax.apply_aspect()

        self.ax.set_xlabel("")
        xtick_labels = [
            Legend.get_display_label(self.plotting.read_instance, data_label)
            for data_label in stats_df.columns
        ]
        xtick_params = copy.deepcopy(self.plot_characteristics["xtick_params"])
        xticklabel_params = copy.deepcopy(self.plot_characteristics["xticklabels"])
        shown = plot_formatting.fit_xticklabels(
            self.ax, xtick_labels, xtick_params, xticklabel_params,
        )
        self.plotting.canvas_instance.xtick_cache["heatmap"] = {
            "xtick_labels": xtick_labels,
            "xtick_params": xtick_params,
            "xticklabel_params": xticklabel_params,
        }
        self.plotting.canvas_instance.sync_xlabels_checkbox("heatmap", shown)
