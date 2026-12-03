""" Map plot drawn with matplotlib """
import copy

import numpy as np

from ....plots.map import MapPlot


class MapMatplotlib(MapPlot):
    """Map drawn with matplotlib, held by PlottingMatplotlib as self.map"""

    def make_map(
        self,
        relevant_axis,
        networkspeci,
        plot_characteristics,
        plot_options,
        zstat=None,
        labela="",
        labelb="",
        var=None,
        lat=None,
        lon=None,
        date_range=None,
        map_extent=None,
    ):
        """
        Renders a geospatial scatter plot of stations onto a map axis, coloured by a calculated statistical metric.

        Parameters
        ----------
        relevant_axis : object
            Axis to plot on.
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        plot_characteristics : dict
            Plot characteristics.
        plot_options : list
            Options to configure plot.
        zstat : str, optional
            Statistic to plot.
        labela : str, optional
            Label of first dataset.
        labelb : str, optional
            Label of second dataset (if defined then a bias plot is made).
        var : np.ndarray, optional
            Gridded model data, by default None (no grid).
        lat : np.ndarray, optional
            Latitudes of the gridded model data, by default None (no grid).
        lon : np.ndarray, optional
            Longitudes of the gridded model data, by default None (no grid).
        date_range : tuple, optional
            Start and end (inclusive) datetimes of period used for station statistics,
            by default None (all loaded period).
        map_extent : array-like, shape (4,), optional
            Extent the map will be shown at, used to size the markers against
            the stations that will actually be on show.
        """

        # get statistic per station (None if only model gridded data is loaded)
        z_statistic, active_map_valid_station_inds = self.get_map_data(
            networkspeci, zstat, labela=labela, labelb=labelb, date_range=date_range
        )
        plot_stations = z_statistic is not None

        # if not only model gridded data is loaded
        if plot_stations:
            # get marker size (for report and library). The size is restored
            # afterwards, as plot_characteristics is shared between every map a
            # report draws - left in place, the first map's size would be reused
            # for all the rest, whatever their own station count and extent
            original_markersize = plot_characteristics["plot"]["stations"]["s"]
            if self.plotting.read_instance.mode in ["report", "library"]:
                self.plotting.get_markersize(
                    relevant_axis,
                    "map",
                    networkspeci,
                    plot_characteristics,
                    active_map_valid_station_inds=active_map_valid_station_inds,
                    map_extent=map_extent,
                )
            # if using dashboard make z_statistic and active_map_valid_station_inds class variables
            else:
                self.plotting.canvas_instance.z_statistic = z_statistic
                self.plotting.canvas_instance.active_map_valid_station_inds = (
                    active_map_valid_station_inds
                )

        # plot model gridded data
        plot_grid = var is not None and lon is not None and lat is not None
        if plot_grid:
            grid_mesh = relevant_axis.pcolormesh(
                lon,
                lat,
                var,
                transform=self.plotting.canvas_instance.datacrs,
                **plot_characteristics["plot"]["grid"],
            )

            # save grid edges of gridded model (first gridded model is the one read),
            # from mesh cell corners (bottom, right, top, left edges), to plot model domain
            gridded_label = next(
                label
                for label, label_raw in zip(
                    self.plotting.read_instance.data_labels, self.plotting.read_instance.data_labels_raw
                )
                if label_raw.endswith("::gridded")
            )
            corners = grid_mesh.get_coordinates()
            grid_edges = np.concatenate(
                (
                    corners[0, :],
                    corners[1:, -1],
                    corners[-1, -2::-1],
                    corners[-2:0:-1, 0],
                )
            )
            self.plotting.read_instance.plotting_params[gridded_label]["grid_edge_longitude"] = grid_edges[:, 0]
            self.plotting.read_instance.plotting_params[gridded_label]["grid_edge_latitude"] = grid_edges[:, 1]

            # allow axis margins around the grid (pcolormesh sticks limits to the grid edges)
            grid_mesh.sticky_edges.x[:] = []
            grid_mesh.sticky_edges.y[:] = []
            relevant_axis.autoscale_view()

        # if not only model gridded data is loaded
        if plot_stations:
            # the stations_over_grid style (an edge, by default) only serves to separate
            # the stations from the gridded field underneath, so apply it only then.
            # copied, as plot_characteristics is shared between every map a report draws
            stations_kwargs = copy.deepcopy(plot_characteristics["plot"]["stations"])
            if plot_grid:
                stations_kwargs.update(
                    plot_characteristics["plot"].get("stations_over_grid", {})
                )

            # plot new station points on map - coloured by currently active z statisitic
            self.plotting.stations_scatter = relevant_axis.scatter(
                self.plotting.read_instance.station_longitudes[networkspeci][
                    active_map_valid_station_inds
                ],
                self.plotting.read_instance.station_latitudes[networkspeci][
                    active_map_valid_station_inds
                ],
                c=z_statistic,
                transform=self.plotting.canvas_instance.datacrs,
                **stations_kwargs,
            )
            plot_characteristics["plot"]["stations"]["s"] = original_markersize

            # track plot elements
            if self.plotting.read_instance.mode not in ["report"]:
                self.plotting.track_plot_elements(
                    self.plotting.read_instance.observations_data_label,
                    "map",
                    "plot",
                    [self.plotting.stations_scatter],
                    bias=False,
                )
