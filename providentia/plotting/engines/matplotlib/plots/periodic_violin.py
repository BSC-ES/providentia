""" Periodic violin plot drawn with matplotlib """
import numpy as np

from ....plots.periodic_violin import PeriodicViolinPlot


class PeriodicViolinMatplotlib(PeriodicViolinPlot):
    """Periodic violin drawn with matplotlib, held by PlottingMatplotlib as self.periodic_violin"""

    def __init__(self, plotting):
        """
        Initialise the PeriodicViolinMatplotlib instance.

        Parameters
        ----------
        plotting : object
            The plotting instance (PlottingMatplotlib) that holds this object.
        """

        super().__init__(plotting)

        # axes the plot was last drawn on (one per temporal resolution) and its characteristics,
        # set by the drawing method, so that the methods called on that plot afterwards do not
        # need them passed
        self.ax = None
        self.plot_characteristics = None

    def make_periodic(
        self,
        relevant_axis,
        networkspeci,
        data_labels,
        plot_characteristics,
        plot_options,
    ):
        """
        Renders the distribution of each period as a violin, with its median, per data label, on
        every relevant temporal resolution.

        Parameters
        ----------
        relevant_axis : dict
            Axis to plot on per temporal resolution.
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        data_labels : list
            Data arrays to plot.
        plot_characteristics : dict
            Plot characteristics.
        plot_options : list
            Options to configure plot.
        """

        # keep the axes drawn on and its characteristics for the methods called on this plot afterwards
        self.ax = relevant_axis
        self.plot_characteristics = plot_characteristics

        # get the data labels to draw and the medians and PDFs of every relevant temporal
        # resolution
        cut_data_labels, resolutions_data = self.get_data(
            networkspeci, data_labels, self.plot_characteristics, plot_options
        )

        # hide non-relevant resolution axes
        for (
            nonrelevant_temporal_resolution
        ) in self.plotting.read_instance.periodic_nonrelevant_temporal_resolutions:
            # get subplot axis
            relevant_sub_ax = self.ax[nonrelevant_temporal_resolution]
            relevant_sub_ax.axis("off")
            relevant_sub_ax.set_visible(False)

        # iterate through all relevant temporal aggregation
        for (
            relevant_temporal_resolution
        ) in self.plotting.read_instance.periodic_relevant_temporal_resolutions:
            # get subplot axis
            relevant_sub_ax = self.ax[relevant_temporal_resolution]

            # un-hide relevant resolution axis
            relevant_sub_ax.axis("on")
            relevant_sub_ax.set_visible(True)

            self.draw_violins(
                relevant_sub_ax,
                relevant_temporal_resolution,
                cut_data_labels,
                resolutions_data[relevant_temporal_resolution],
                plot_options,
            )

    def draw_violins(
        self,
        relevant_sub_ax,
        relevant_temporal_resolution,
        cut_data_labels,
        resolution_data,
        plot_options,
    ):
        """
        Draws the periodic violin of one temporal resolution: the median of each period
        and a violin per period for every data label, split in two (observations on the
        left, models on the right) when there are both.

        Parameters
        ----------
        relevant_sub_ax : object
            Axis of the temporal resolution.
        relevant_temporal_resolution : str
            Temporal resolution (hour, dayofweek, month).
        cut_data_labels : list
            Data labels to draw, in order.
        resolution_data : dict
            The periods, medians, x grid and PDFs of the resolution, from get_data.
        plot_options : list
            Options to configure plot.
        """

        periods = resolution_data["periods"]
        medians = resolution_data["medians"]
        period_x_grid = resolution_data["x_grid"]
        PDFs_sampled = resolution_data["pdfs"]

        # get number of models in data  labels
        if self.plotting.read_instance.observations_data_label in cut_data_labels:
            n_mods = len(cut_data_labels) - 1
        else:
            n_mods = len(cut_data_labels)

        # iterate through data labels and plot violins
        for data_label_ii, data_label in enumerate(cut_data_labels):
            # list to save all violins per data label
            violins = []

            # get median zorder
            median_zorder = self.plotting.read_instance.plotting_params[data_label][
                "zorder"
            ] + len(cut_data_labels)

            # get alpha and violin fill information
            if data_label == self.plotting.read_instance.observations_data_label:
                alpha = self.plot_characteristics["violin_alphas"]["alpha_obs"]
                violin_fill = self.plot_characteristics["violin_fill_obs"]
            else:
                alpha = self.plot_characteristics["violin_alphas"]["alpha_mod"]
                if (n_mods == 1) or ("individual" in plot_options):
                    violin_fill = self.plot_characteristics["violin_fill_1model"]
                else:
                    violin_fill = self.plot_characteristics["violin_fill_2+models"]

            # make plot of median
            median_plots = relevant_sub_ax.plot(
                periods,
                medians[:, data_label_ii],
                color=self.plotting.read_instance.plotting_params[data_label]["colour"],
                zorder=median_zorder,
                **self.plot_characteristics["plot"]["median"],
            )

            # make violin plot
            for period_ii in range(len(periods)):
                # get x_grid for period
                x_grid = period_x_grid[period_ii]

                # set xaxis position of each violin: the period itself (hour 0-23,
                # day of the week 0-6, month 1-12), as the medians are drawn at, so that
                # a period without data (e.g. a selection of one month) does not shift
                # the violins of the periods after it
                period_pos = periods[period_ii]

                PDF_sampled = PDFs_sampled[data_label_ii, period_ii, :]
                if not np.all(np.isnan(PDF_sampled)):
                    PDF_sampled = (
                        0.5
                        * self.plot_characteristics["violin_widths"]
                        * PDF_sampled
                        / PDF_sampled.max()
                    )

                    # make violin plot (filled or unfilled); kept on the plotting object,
                    # where the hover looks for it
                    if violin_fill:
                        self.plotting.violin_plot = relevant_sub_ax.fill_betweenx(
                            x_grid,
                            -PDF_sampled + period_pos,
                            PDF_sampled + period_pos,
                            facecolor=self.plotting.read_instance.plotting_params[
                                data_label
                            ]["colour"],
                            alpha=alpha,
                            **self.plot_characteristics["plot"]["violin"],
                        )
                    else:
                        self.plotting.violin_plot = relevant_sub_ax.fill_betweenx(
                            x_grid,
                            -PDF_sampled + period_pos,
                            PDF_sampled + period_pos,
                            facecolor="None",
                            edgecolor=self.plotting.read_instance.plotting_params[
                                data_label
                            ]["colour"],
                            **self.plot_characteristics["plot"]["violin"],
                        )

                    # if have more than 1 valid data array (both obs and model),
                    # split the violin plot across the horizontal
                    # (observations on left, model violin_plots on right)
                    if (
                        (n_mods > 0)
                        and (
                            self.plotting.read_instance.observations_data_label
                            in cut_data_labels
                        )
                        and ("individual" not in plot_options)
                    ):
                        vertices = self.plotting.violin_plot.get_paths()[0].vertices
                        m = np.mean(vertices[:, 0])
                        # observations on left
                        if (
                            data_label
                            == self.plotting.read_instance.observations_data_label
                        ):
                            vertices[:, 0] = np.clip(vertices[:, 0], -np.inf, m)
                        # models on right
                        else:
                            vertices[:, 0] = np.clip(vertices[:, 0], m, np.inf)

                    # save violin
                    violins.append(self.plotting.violin_plot)

            # add hidden poins for data limits per data label to allow for limit harmonisation
            if len(violins) > 0:
                limit_plot = relevant_sub_ax.plot(
                    [period_pos, period_pos],
                    [np.min(period_x_grid), np.max(period_x_grid)],
                    alpha=0.0,
                )
                violins.extend(limit_plot)

            # track plot elements
            if self.plotting.read_instance.mode not in ["report"]:
                self.plotting.track_plot_elements(
                    data_label,
                    "periodic-violin",
                    "violin_plot_{}".format(relevant_temporal_resolution),
                    violins,
                    bias=False,
                )
                self.plotting.track_plot_elements(
                    data_label,
                    "periodic-violin",
                    "Median_plot_{}".format(relevant_temporal_resolution),
                    median_plots,
                    bias=False,
                )
