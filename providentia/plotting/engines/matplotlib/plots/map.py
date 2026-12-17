""" Map plot drawn with matplotlib """
import copy
import math

import numpy as np

from ....plot_aux import map_markers
from ....plots.map import MapPlot


class MapMatplotlib(MapPlot):
    """Map drawn with matplotlib, held by PlottingMatplotlib as self.map"""

    def __init__(self, plotting):
        """
        Initialise the MapMatplotlib instance.

        Parameters
        ----------
        plotting : object
            The plotting instance (PlottingMatplotlib) that holds this object.
        """

        super().__init__(plotting)

        # axis the plot was last drawn on and its characteristics, set by the drawing method, so that the methods
        # called on that plot afterwards do not need it passed
        self.ax = None
        self.plot_characteristics = None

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

        # keep the axis drawn on and its characteristics for the methods called on this plot afterwards
        self.ax = relevant_axis
        self.plot_characteristics = plot_characteristics

        # get statistic per station (None if only model gridded data is loaded)
        z_statistic, active_map_valid_station_inds = self.get_data(
            networkspeci, zstat, labela=labela, labelb=labelb, date_range=date_range
        )
        plot_stations = z_statistic is not None

        # if not only model gridded data is loaded
        if plot_stations:
            # get marker size (for report and library). The size is restored
            # afterwards, as plot_characteristics is shared between every map a
            # report draws - left in place, the first map's size would be reused
            # for all the rest, whatever their own station count and extent
            original_markersize = self.plot_characteristics["plot"]["stations"]["s"]
            if self.plotting.read_instance.mode in ["report", "library"]:
                self.plotting.get_markersize(
                    self.ax,
                    "map",
                    networkspeci,
                    self.plot_characteristics,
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
            grid_mesh = self.ax.pcolormesh(
                lon,
                lat,
                var,
                transform=self.plotting.canvas_instance.datacrs,
                **self.plot_characteristics["plot"]["grid"],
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
            self.ax.autoscale_view()

        # if not only model gridded data is loaded
        if plot_stations:
            # the stations_over_grid style (an edge, by default) only serves to separate
            # the stations from the gridded field underneath, so apply it only then.
            # copied, as plot_characteristics is shared between every map a report draws
            stations_kwargs = copy.deepcopy(self.plot_characteristics["plot"]["stations"])
            if plot_grid:
                stations_kwargs.update(
                    self.plot_characteristics["plot"].get("stations_over_grid", {})
                )

            # plot new station points on map - coloured by currently active z statisitic
            self.plotting.stations_scatter = self.ax.scatter(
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
            self.plot_characteristics["plot"]["stations"]["s"] = original_markersize

            # track plot elements
            if self.plotting.read_instance.mode not in ["report"]:
                self.plotting.track_plot_elements(
                    self.plotting.read_instance.observations_data_label,
                    "map",
                    "plot",
                    [self.plotting.stations_scatter],
                    bias=False,
                )

    def get_map_view(self, datacrs, longitudes, latitudes, map_extent=None):
        """
        Read from a matplotlib map axis the inputs calculate_station_marker_size() needs
        to size the markers by how densely the stations fill the visible map:
        the station positions, the visible area (in the same coordinates as
        the positions) and the size of the axis in pixels.

        Parameters
        ----------
        datacrs : cartopy.crs.CRS
            CRS the station coordinates are given in
        longitudes : numpy array
            Station longitudes
        latitudes : numpy array
            Station latitudes
        map_extent : array-like, shape (4,), optional
            Extent the map will be shown at, as [lon_min, lon_max, lat_min,
            lat_max], counted against instead of the axis's own current view

        Returns
        -------
        coords_x : numpy array
            Station x coordinates, in the same coordinates as view_x
        coords_y : numpy array
            Station y coordinates, in the same coordinates as view_y
        view_x : tuple or None
            Lowest and highest x shown (None if there are no stations)
        view_y : tuple or None
            Lowest and highest y shown (None if there are no stations)
        panel_width : float
            Width of the axis, in pixels
        panel_height : float
            Height of the axis, in pixels
        dpi : float
            Pixels per inch of the figure
        """

        longitudes = np.asarray(longitudes)
        latitudes = np.asarray(latitudes)

        if map_extent is not None and len(map_extent) == 4:
            # count against the extent the map will be shown at, in lon/lat, which
            # is how map_extent is given
            lon_min, lon_max, lat_min, lat_max = map_extent
            coords_x, coords_y = longitudes, latitudes
            view_x = (min(lon_min, lon_max), max(lon_min, lon_max))
            view_y = (min(lat_min, lat_max), max(lat_min, lat_max))
        elif longitudes.size > 0:
            # count against the axis's current view, in the axis's own projected
            # coordinates rather than lon/lat, so this holds for every projection
            projected = self.ax.projection.transform_points(datacrs, longitudes, latitudes)
            coords_x, coords_y = projected[:, 0], projected[:, 1]
            xlim, ylim = self.ax.get_xlim(), self.ax.get_ylim()
            view_x = (min(xlim), max(xlim))
            view_y = (min(ylim), max(ylim))
        else:
            coords_x, coords_y, view_x, view_y = longitudes, latitudes, None, None

        return (
            coords_x,
            coords_y,
            view_x,
            view_y,
            self.ax.bbox.width,
            self.ax.bbox.height,
            self.ax.figure.dpi,
        )

    def get_map_marker_sizes(self, datacrs, longitudes, latitudes):
        """
        Get the automatic size of the unselected and selected stations of a
        matplotlib map, from how densely the stations fill the visible map
        (self.calculate_station_marker_size() in plots/map.py, shared with every mode), the
        selected ones larger.

        Parameters
        ----------
        datacrs : cartopy.crs.CRS
            CRS the station coordinates are given in
        longitudes : numpy array
            Station longitudes
        latitudes : numpy array
            Station latitudes

        Returns
        -------
        unsel_size : float
            Size of the unselected stations, in points squared
        sel_size : float
            Size of the selected stations, in points squared
        """

        # density already carries the zoom - fewer stations left in view means
        # bigger markers - as well as how crowded the network is and how large
        # the panel is, none of which a zoom ratio on its own can see
        coords_x, coords_y, view_x, view_y, panel_width, panel_height, dpi = self.get_map_view(
            datacrs, longitudes, latitudes
        )
        unsel_size = self.calculate_station_marker_size(
            coords_x, coords_y, view_x, view_y, panel_width, panel_height, dpi
        )
        sel_size = unsel_size * map_markers["map_auto_sizing_selected_size_boost"]

        return unsel_size, sel_size

    def get_map_marker_opacities(self, any_selected):
        """
        Get the automatic opacity of the unselected and selected stations of a
        matplotlib map, from how far it is zoomed in: fainter when it shows the
        whole world, where they overplot, more solid as it is zoomed in. When
        there is a selection, the unselected stations are dimmed.

        Parameters
        ----------
        any_selected : bool
            Whether any station is selected

        Returns
        -------
        unsel_opacity : float
            Opacity of the unselected stations
        sel_opacity : float
            Opacity of the selected stations
        """

        # current view's extent, against the projection's own global
        # extent as a "fully zoomed out" reference - both in the same
        # (projected) coordinate space, so this ratio is meaningful
        # regardless of which projection is currently selected
        xlim = self.ax.get_xlim()
        ylim = self.ax.get_ylim()
        current_area = abs(xlim[1] - xlim[0]) * abs(ylim[1] - ylim[0])
        x0, x1 = self.ax.projection.x_limits
        y0, y1 = self.ax.projection.y_limits
        global_area = abs(x1 - x0) * abs(y1 - y0)

        if (current_area <= 0) or (global_area <= 0):
            zoom_factor = 1.0
        else:
            # sqrt: area shrinks with the *square* of linear zoom, and
            # marker opacity should track linear zoom, not area
            zoom_factor = math.sqrt(global_area / current_area)
        zoom_factor = np.clip(zoom_factor, 1.0, map_markers["map_auto_sizing_reference_zoom"])

        # scaled between the fully-zoomed-out and fully-zoomed-in references
        zoom_progress = (zoom_factor - 1.0) / (map_markers["map_auto_sizing_reference_zoom"] - 1.0)
        unsel_opacity = map_markers["map_auto_sizing_min_opacity"] + (
            map_markers["map_auto_sizing_max_opacity"] - map_markers["map_auto_sizing_min_opacity"]
        ) * zoom_progress
        sel_opacity = unsel_opacity
        if any_selected:
            unsel_opacity = unsel_opacity * map_markers["map_auto_sizing_unselected_opacity_dim"]

        return unsel_opacity, sel_opacity

    def set_map_extent(self, ax, map_extent):
        """
        Set map extent, done set_xlim and set_ylim rather than set_extent
        to avoid axis cutting off slightly (https://github.com/SciTools/cartopy/issues/697).

        Parameters
        ----------
        ax : matplotlib.axes._subplots.AxesSubplot
            Axis on which to set the map extent.
        map_extent : array-like, shape (4,)
            Map extent in the form [lon_min, lon_max, lat_min, lat_max].
        """

        mlon = np.mean(map_extent[:2])
        mlat = np.mean(map_extent[2:])
        xtrm_data = np.array(
            [
                [map_extent[0], mlat],
                [mlon, map_extent[2]],
                [map_extent[1], mlat],
                [mlon, map_extent[3]],
            ]
        )
        proj_to_data = self.plotting.canvas_instance.datacrs._as_mpl_transform(ax) - ax.transData
        xtrm = proj_to_data.transform(xtrm_data)
        ax.set_xlim(xtrm[:, 0].min(), xtrm[:, 0].max())
        ax.set_ylim(xtrm[:, 1].min(), xtrm[:, 1].max())

    def get_map_extent(self):
        """
        Get the map extent from the xlim and ylim of the map axis of the dashboard (see
        get_extent_from_view, which the website also uses).

        Returns
        -------
        map_extent : list of float
            Map extent in the form [lon_min, lon_max, lat_min, lat_max].
        """

        # get plot extent
        ax = self.plotting.canvas_instance.plot_axes["map"]
        coords = np.array(ax.get_extent())

        return self.get_extent_from_view(
            self.plotting.canvas_instance.plotcrs,
            self.plotting.canvas_instance.datacrs,
            coords[0:2],
            coords[2:4],
        )

    def zoom(self, event):
        """
        Zoom the dashboard's map with the mouse wheel, centred on the pointer. The canvas
        connects it to its scroll_event, and the connection id it keeps
        (canvas.zoom_map_event) owns matplotlib's widget lock while a zoom draws.

        Parameters
        ----------
        event : matplotlib.backend_bases.MouseEvent
            Scroll event providing mouse position, scroll direction, and axis info
        """

        canvas_instance = self.plotting.canvas_instance

        if event.inaxes == canvas_instance.plot_axes["map"]:
            # lock canvas drawing if can, else return
            if canvas_instance.figure.canvas.widgetlock.locked():
                if not canvas_instance.figure.canvas.widgetlock.isowner(
                    canvas_instance.zoom_map_event
                ):
                    return None
            else:
                canvas_instance.figure.canvas.widgetlock(canvas_instance.zoom_map_event)

            # get the current x and y limits
            current_xlim = canvas_instance.plot_axes["map"].get_xlim()
            current_ylim = canvas_instance.plot_axes["map"].get_ylim()

            # get position of cursor
            xdata = event.xdata
            ydata = event.ydata
            base_scale = canvas_instance.plot_characteristics["map"]["base_scale"]

            if event.button == "up":
                # deal with zoom in
                scale_factor = base_scale
            elif event.button == "down":
                # deal with zoom out
                scale_factor = 1 / base_scale
            else:
                # exceptions
                scale_factor = 1

            if event.button == "up" or event.button == "down":
                # set new limits
                canvas_instance.plot_axes["map"].set_xlim(
                    [
                        xdata - (xdata - current_xlim[0]) / scale_factor,
                        xdata + (current_xlim[1] - xdata) / scale_factor,
                    ]
                )
                canvas_instance.plot_axes["map"].set_ylim(
                    [
                        ydata - (ydata - current_ylim[0]) / scale_factor,
                        ydata + (current_ylim[1] - ydata) / scale_factor,
                    ]
                )

                # save map extent (in data coords)
                canvas_instance.read_instance.map_extent = self.get_map_extent()

                # re-derive automatic marker size/opacity for the new zoom
                # level (a no-op if automatic sizing is off)
                canvas_instance.apply_automatic_marker_style()

                # draw changes
                canvas_instance.figure.canvas.draw_idle()

                # update buttons (previous-forward) history
                canvas_instance.read_instance.navi_toolbar.push_current()
                canvas_instance.read_instance.navi_toolbar.set_history_buttons()

            # unlock canvas drawing
            if canvas_instance.figure.canvas.widgetlock.isowner(
                canvas_instance.zoom_map_event
            ):
                canvas_instance.figure.canvas.widgetlock.release(
                    canvas_instance.zoom_map_event
                )

        return None

    def get_annotation_values(self, annotation_index):
        """
        Values of the hover box of a station on the dashboard's map: its name, reference,
        longitude, latitude and statistic.

        Parameters
        ----------
        annotation_index : dict
            Dictionary containing the index of the hovered station

        Returns
        -------
        list
            Name (str), reference (str), longitude (float), latitude (float) and statistic
            (float) of the station, in the order of the lines of get_annotation
        """

        read_instance = self.plotting.read_instance
        canvas_instance = self.plotting.canvas_instance
        station_ind = canvas_instance.active_map_valid_station_inds[annotation_index["ind"][0]]
        station_location = self.plotting.stations_scatter.get_offsets()[annotation_index["ind"][0]]

        return [
            read_instance.station_names[read_instance.networkspeci][station_ind],
            read_instance.station_references[read_instance.networkspeci][station_ind],
            station_location[0],
            station_location[1],
            canvas_instance.z_statistic[annotation_index["ind"][0]],
        ]
