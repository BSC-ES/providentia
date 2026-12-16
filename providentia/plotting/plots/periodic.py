""" Code shared by the periodic statistic and the periodic violin plots """


class PeriodicPlot:
    """Code shared by the periodic statistic and the periodic violin (PeriodicStatisticPlot and
    PeriodicViolinPlot inherit it): the data labels to draw"""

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

    def get_data_labels(self, networkspeci, data_labels, plot_options):
        """
        Data labels a periodic plot draws.

        Parameters
        ----------
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        data_labels : list
            Data arrays to plot.
        plot_options : list
            Options to configure plot.

        Returns
        -------
        list
            The data labels asked for that have data for networkspeci (only the
            observations with the "obs" option).
        """

        # if 'obs' in plot_options, set data labels to just observations data label
        if "obs" in plot_options:
            data_labels = [self.plotting.read_instance.observations_data_label]

        # get valid data labels for networkspeci
        valid_data_labels = self.plotting.canvas_instance.selected_station_data_labels[
            networkspeci
        ]

        # cut data_labels for those in valid data labels
        cut_data_labels = [
            data_label for data_label in data_labels if data_label in valid_data_labels
        ]

        return cut_data_labels
