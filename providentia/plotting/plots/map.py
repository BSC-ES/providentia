""" Data of the map plot, shared by both engines """
from ...statistics import calculate_statistic


class MapPlot:
    """Map data; each engine's map class inherits it and draws"""

    def __init__(self, plotting):
        """
        Initialise the MapPlot instance.

        Parameters
        ----------
        plotting : object
            The plotting instance (PlottingMatplotlib or PlottingPlotly) that holds this object,
            with the read and canvas instances, the plot element tracking and the marker sizes.
        """

        self.plotting = plotting

    def get_map_data(self, networkspeci, zstat, labela="", labelb="", date_range=None):
        """
        Gets the station data of the map: the statistic per station and the stations it is for.
        The drawing is done by make_map in each engine's map class (MapMatplotlib, MapPlotly).

        Parameters
        ----------
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        zstat : str
            Statistic to plot.
        labela : str, optional
            Label of first dataset.
        labelb : str, optional
            Label of second dataset (if defined then a bias plot is made).
        date_range : tuple, optional
            Start and end (inclusive) datetimes of period used for station statistics,
            by default None (all loaded period).

        Returns
        -------
        z_statistic : np.ndarray or None
            Statistic per station, None if only gridded data is plotted.
        active_map_valid_station_inds : np.ndarray or None
            Indices of the stations of z_statistic, None if only gridded data is plotted.
        """

        # a gridded forecast label has no station data, so its map shows the observations
        # (if loaded) over the grid of its lead day
        raw_per_data_label = dict(
            zip(self.plotting.read_instance.data_labels, self.plotting.read_instance.data_labels_raw)
        )
        if raw_per_data_label.get(labela, "").endswith("::gridded"):
            if self.plotting.read_instance.observations_data_label in self.plotting.read_instance.data_labels:
                labela = self.plotting.read_instance.observations_data_label
            else:
                labela = ""

        # if only model gridded data is loaded, there is no station data
        if not (labela or labelb):
            return None, None

        # calculate statistic
        z_statistic, active_map_valid_station_inds = calculate_statistic(
            self.plotting.read_instance,
            self.plotting.canvas_instance,
            networkspeci,
            zstat,
            [labela],
            [labelb],
            map=True,
            date_range=date_range,
        )

        return z_statistic, active_map_valid_station_inds
