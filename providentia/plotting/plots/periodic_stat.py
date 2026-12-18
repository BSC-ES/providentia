""" Data of the periodic statistic plot """
from ...statistics import calculate_statistic, get_z_statistic_info
from .periodic import PeriodicPlot


class PeriodicStatisticPlot(PeriodicPlot):
    """Periodic statistic data; the matplotlib periodic statistic class inherits it and draws"""

    def get_data(
        self,
        networkspeci,
        data_labels,
        plot_characteristics,
        plot_options,
        zstat,
    ):
        """
        Gets the statistic of each period for every relevant temporal resolution.
        The drawing is done by make_periodic in PeriodicStatisticMatplotlib.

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
        zstat : str
            Statistic to plot.

        Returns
        -------
        cut_data_labels : list
            Data labels to draw, in order (without the observations for a bias statistic).
        minimum_bias : list or None
            Value/s of minimum bias of the statistic, where the bias lines are drawn;
            None when the statistic is not a bias statistic.
        resolutions_data : dict
            Per relevant temporal resolution, its periods ("periods") and the statistic of
            each ("stats"), indexed by the position of the data label in cut_data_labels.
        """

        cut_data_labels = self.get_data_labels(networkspeci, data_labels, plot_options)

        # get zstat information
        (
            zstat,
            base_zstat,
            z_statistic_type,
            z_statistic_sign,
            z_statistic_period,
        ) = get_z_statistic_info(zstat=zstat)

        # for a bias statistic, get value/s of minimum bias (where the bias lines are drawn),
        # and leave the observations out, as the statistic compares each model against them
        minimum_bias = None
        if z_statistic_sign == "bias":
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
