""" Data of the periodic plots (periodic statistic and periodic violin) """
from ...statistics import calculate_statistic, get_z_statistic_info


class PeriodicPlot:
    """Periodic plot data; the matplotlib periodic class inherits it and draws"""

    def __init__(self, plotting):
        """
        Initialise the PeriodicPlot instance.

        Parameters
        ----------
        plotting : object
            The plotting instance (PlottingMatplotlib) that holds this object,
            with the read and canvas instances, the distribution object and the
            plot element tracking.
        """

        self.plotting = plotting

    def get_data(
        self,
        networkspeci,
        data_labels,
        plot_characteristics,
        plot_options,
        zstat=None,
    ):
        """
        Gets the data of the periodic plot for every relevant temporal resolution:
        for the periodic violin (no zstat), the medians and the PDFs of each period;
        for the periodic statistic, the statistic of each period. The drawing is done
        by make_periodic in PeriodicMatplotlib.

        Parameters
        ----------
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        data_labels : list
            Data arrays to plot.
        plot_characteristics : dict
            Plot characteristics.
        plot_options : list
            Options to configure plot.
        zstat : str, optional
            Statistic to plot; the periodic violin when not given.

        Returns
        -------
        cut_data_labels : list
            Data labels to draw, in order (without the observations for a bias statistic).
        minimum_bias : list or None
            Value/s of minimum bias of the statistic, where the bias lines are drawn;
            None when the statistic is not a bias statistic, or for the violin.
        resolutions_data : dict
            Per relevant temporal resolution, its periods ("periods") and, for the violin,
            {"medians", "x_grid", "pdfs"}, for the statistic {"stats"}, each indexed by the
            position of the data label in cut_data_labels.
        """

        # if 'obs' in plot_options, set data labels to just observations data label
        if "obs" in plot_options:
            data_labels = [self.plotting.read_instance.observations_data_label]

        # get zstat information
        if zstat is not None:
            (
                zstat,
                base_zstat,
                z_statistic_type,
                z_statistic_sign,
                z_statistic_period,
            ) = get_z_statistic_info(zstat=zstat)

        # get valid data labels for networkspeci
        valid_data_labels = self.plotting.canvas_instance.selected_station_data_labels[
            networkspeci
        ]

        # cut data_labels for those in valid data labels
        cut_data_labels = [
            data_label for data_label in data_labels if data_label in valid_data_labels
        ]

        # for a bias statistic, get value/s of minimum bias (where the bias lines are drawn),
        # and leave the observations out, as the statistic compares each model against them
        minimum_bias = None
        if (zstat is not None) and (z_statistic_sign == "bias"):
            if z_statistic_type == "basic":
                minimum_bias = self.plotting.read_instance.basic_stats[base_zstat][
                    "minimum_bias"
                ]
            else:
                minimum_bias = self.plotting.read_instance.modbias_stats[base_zstat][
                    "minimum_bias"
                ]
            if self.plotting.read_instance.observations_data_label in cut_data_labels:
                cut_data_labels.remove(
                    self.plotting.read_instance.observations_data_label
                )

        # iterate through all relevant temporal aggregation; the periods of each are kept
        # with its data, as calculate_statistic (group_periodic in statistics.py) sets
        # canvas_instance.unique_periods to the periods of the last resolution calculated
        resolutions_data = {}
        for (
            relevant_temporal_resolution
        ) in self.plotting.read_instance.periodic_relevant_temporal_resolutions:
            # violin plot type?
            if zstat is None:
                # calculate medians
                medians = calculate_statistic(
                    self.plotting.read_instance,
                    self.plotting.canvas_instance,
                    networkspeci,
                    "Median",
                    cut_data_labels,
                    [],
                    period=relevant_temporal_resolution,
                )

                # calculate PDF for data label
                period_x_grid, PDFs_sampled = self.plotting.distribution.get_data(
                    networkspeci,
                    data_labels,
                    plot_characteristics,
                    plot_options,
                    violin_resolution=relevant_temporal_resolution,
                )

                resolutions_data[relevant_temporal_resolution] = {
                    "periods": self.plotting.canvas_instance.unique_periods,
                    "medians": medians,
                    "x_grid": period_x_grid,
                    "pdfs": PDFs_sampled,
                }

            # periodic plot type
            else:
                # calculate statistic in each of periodic groups per data label
                if z_statistic_sign == "bias":
                    stats_calc = calculate_statistic(
                        self.plotting.read_instance,
                        self.plotting.canvas_instance,
                        networkspeci,
                        zstat,
                        [self.plotting.read_instance.observations_data_label]
                        * len(cut_data_labels),
                        cut_data_labels,
                        period=relevant_temporal_resolution,
                    )
                else:
                    stats_calc = calculate_statistic(
                        self.plotting.read_instance,
                        self.plotting.canvas_instance,
                        networkspeci,
                        zstat,
                        cut_data_labels,
                        [],
                        period=relevant_temporal_resolution,
                    )

                resolutions_data[relevant_temporal_resolution] = {
                    "periods": self.plotting.canvas_instance.unique_periods,
                    "stats": stats_calc,
                }

        return cut_data_labels, minimum_bias, resolutions_data
