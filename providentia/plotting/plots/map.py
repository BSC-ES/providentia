""" Data of the map plot, shared by both engines """
import numpy as np

from ...statistics import calculate_statistic
from ..plot_aux import map_markers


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

    def get_data(self, networkspeci, zstat, labela="", labelb="", date_range=None):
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

    def get_land_polygon_resolution(self, selection):
        """
        Get resolution of land polygons to plot on map.

        Parameters
        ----------
        selection : str
            Selected temporal resolution.

        Returns
        -------
        resolution : str
            Selected land polygon resolution.
        """

        land_polygon_resolutions = {"low": "110m", "medium": "50m", "high": "10m"}
        resolution = land_polygon_resolutions[selection]

        return resolution

    def get_extent_from_view(self, plotcrs, datacrs, xlim, ylim):
        """
        Get the map extent of a view of a map, given by the limits of its axes in projected
        coordinates, from the middles of the edges of the view. It needs no axis, so that a map
        drawn by any engine can use it: the matplotlib map with the limits of its axis, and the
        website with the ranges of the plotly map on screen.

        Parameters
        ----------
        plotcrs : cartopy.crs.Projection
            Projection of the map.
        datacrs : cartopy.crs.CRS
            Coordinate reference system of the longitudes and latitudes.
        xlim : array-like, shape (2,)
            Lowest and highest x of the view, in projected coordinates.
        ylim : array-like, shape (2,)
            Lowest and highest y of the view, in projected coordinates.

        Returns
        -------
        map_extent : list of float
            Map extent in the form [lon_min, lon_max, lat_min, lat_max].
        """

        # calculate means
        mlon = np.mean(xlim)
        mlat = np.mean(ylim)

        # get coordinates
        xcoords = np.array([xlim[0], mlon, xlim[1], mlon])
        ycoords = np.array([mlat, ylim[0], mlat, ylim[1]])

        # transform coordinates to projected data
        transformed_coords = datacrs.transform_points(plotcrs, xcoords, ycoords)[:, :2]

        # keep longitudes between -180 and 180
        lon_change = False
        if (np.isnan(transformed_coords[0, 0])) or (
            transformed_coords[0, 0] == -179.99999999999932
        ):
            transformed_coords[0, 0] = -180
            lon_change = True
        if (np.isnan(transformed_coords[2, 0])) or (
            transformed_coords[2, 0] == 179.99999999999932
        ):
            transformed_coords[2, 0] = 180
            lon_change = True

        # keep latitudes between -90 and 90
        lat_change = False
        if (np.isnan(transformed_coords[1, 1])) or (
            transformed_coords[1, 1] == -89.99999999999966
        ):
            transformed_coords[1, 1] = -90
            lat_change = True
        if (np.isnan(transformed_coords[3, 1])) or (
            transformed_coords[3, 1] == 89.99999999999966
        ):
            transformed_coords[3, 1] = 90
            lat_change = True

        # recalculate means
        if lon_change or lat_change:
            # recalculate longitude means
            mlon = np.mean(np.array([transformed_coords[0, 0], transformed_coords[2, 0]]))
            transformed_coords[1, 0] = mlon
            transformed_coords[3, 0] = mlon

            # recalculate latitude means
            mlat = np.mean(np.array([transformed_coords[1, 1], transformed_coords[3, 1]]))
            transformed_coords[0, 1] = mlat
            transformed_coords[2, 1] = mlat

        # get map extent
        map_extent = [
            transformed_coords[:, 0].min(),
            transformed_coords[:, 0].max(),
            transformed_coords[:, 1].min(),
            transformed_coords[:, 1].max(),
        ]

        return map_extent

    def calculate_station_marker_size(self, coords_x, coords_y, view_x, view_y, panel_width, panel_height, dpi):
        """
        Get the marker size for a map, from how densely the stations being shown
        are packed into its panel. Shared by every mode, so the same map reads the
        same way in the dashboard, a report and the library, with matplotlib or
        plotly.

        Counting only the stations on show is what makes this respond to zoom:
        zooming in leaves fewer of them on the same panel, so the markers grow,
        without needing a separate zoom term. Panel size is carried by the panel
        area, so the report's small 2x2 panels and the library's full-width figure
        each get a size suited to them.

        A matplotlib map takes its arguments from its axis with
        get_map_view() (engines/matplotlib/plots/map.py); the plotly map works them
        out from its figure.

        Parameters
        ----------
        coords_x : numpy array
            Station x coordinates, in the same coordinates as view_x
        coords_y : numpy array
            Station y coordinates, in the same coordinates as view_y
        view_x : tuple or None
            Lowest and highest x shown in the panel (None if there are no stations)
        view_y : tuple or None
            Lowest and highest y shown in the panel (None if there are no stations)
        panel_width : float
            Width of the panel the map is drawn in, in pixels
        panel_height : float
            Height of the panel the map is drawn in, in pixels
        dpi : float
            Pixels per inch, to give the size in points (100 if not given)

        Returns
        -------
        float
            Marker size, in points squared
        """

        coords_x = np.asarray(coords_x)
        coords_y = np.asarray(coords_y)

        panel_area = panel_width * panel_height
        max_size = float(
            np.clip(
                map_markers["map_marker_max_size"]
                * panel_area
                / map_markers["map_marker_reference_area"],
                map_markers["map_marker_max_size"],
                map_markers["map_marker_absolute_max_size"],
            )
        )

        if coords_x.size == 0 or panel_area <= 0:
            return max_size

        shown = (
            (coords_x >= view_x[0])
            & (coords_x <= view_x[1])
            & (coords_y >= view_y[0])
            & (coords_y <= view_y[1])
        )
        n_points = int(np.count_nonzero(shown))

        # a lone station should always be plainly visible
        if n_points == 1:
            return max_size

        if n_points == 0:
            # nothing on show either means the map genuinely holds no stations, or
            # the axis has not been given its limits yet - a fresh axis reports
            # (0, 1) on both, which no station falls inside. Fall back to counting
            # them all across the whole panel, rather than defaulting to the
            # sparsest possible size
            n_points = int(coords_x.size)
            area = panel_area
        else:
            # measure the density over the part of the panel the stations actually
            # occupy, not the whole of it - a network gathered in one region is
            # crowded there however much empty map surrounds it, and dividing by
            # the full panel made those points come out as large as a sparse
            # global network's. Spans are taken between the 2nd and 98th
            # percentile so a single distant station cannot stretch the area and
            # hide the crowding in the rest
            span_x = float(np.ptp(np.percentile(coords_x[shown], [2, 98])))
            span_y = float(np.ptp(np.percentile(coords_y[shown], [2, 98])))
            fraction_x = np.clip(span_x / (view_x[1] - view_x[0]), 0.0, 1.0)
            fraction_y = np.clip(span_y / (view_y[1] - view_y[0]), 0.0, 1.0)

            # keep a floor on the occupied area, so a very tight cluster still
            # divides by something rather than by (near) zero
            area = max(panel_area * fraction_x * fraction_y, 16.0)

        # give each marker a fixed share of the area its own station has to
        # itself, so the spacing between points reads the same whatever the panel
        # size or station count. Replaces the exponential of density this used to
        # apply (https://github.com/BSC-ES/providentia/issues/199), which fell
        # away far too steeply once a map held a few hundred stations - a Spanish
        # or European report map bottomed out at the floor while its points were
        # still visibly well separated
        area_per_station = area / n_points

        # matplotlib marker sizes are in points squared, the axis area in pixels
        dpi = dpi if dpi else 100.0
        area_per_station *= (72.0 / dpi) ** 2

        return float(
            np.clip(
                map_markers["map_marker_area_fraction"] * area_per_station,
                map_markers["map_marker_min_size"],
                max_size,
            )
        )

    def get_hover_content(self, plot_characteristics, zstat, grid=False):
        """
        What the hover box of a station on the map says, the same for every engine: no title
        and no colour, then the station's name, reference, longitude and latitude, and the
        statistic, each with its decimals, and the value of the gridded model under the
        station when the map shows the grid. Each engine puts the values in and shows it.

        Parameters
        ----------
        plot_characteristics : dict
            Plot characteristics, with the decimals of the statistic (marker_annotate_rounding),
            which only the dashboard has, so 2 when they are not given.
        zstat : str
            Name of the statistic the map shows, as the box writes it.
        grid : bool, optional
            Whether the map shows the grid of a gridded model, by default False.

        Returns
        -------
        dict
            "title" (None), "colour" (None) and "lines" (list of dict with "label" and
            "rounding", the decimals of the value, None for a value written as it is).
        """

        rounding = plot_characteristics.get("marker_annotate_rounding", 2)
        lines = [
            {"label": "Station", "rounding": None},
            {"label": "Reference", "rounding": None},
            {"label": "Longitude", "rounding": 2},
            {"label": "Latitude", "rounding": 2},
            {"label": zstat, "rounding": rounding},
        ]
        # the value of the gridded model under the station, when the map shows it
        if grid:
            lines.append({"label": "Grid", "rounding": rounding})

        return {"title": None, "colour": None, "lines": lines}
