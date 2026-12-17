""" Map plot drawn with plotly """
import copy

import cartopy.io.shapereader as shapereader
import matplotlib
from matplotlib.colors import to_hex
import matplotlib.pyplot as plt
import numpy as np
import plotly.graph_objects as go
from scipy.spatial import cKDTree
import yaml

from providentia.auxiliar import PROVIDENTIA_ROOT, join, get_map_colours
from ....plot_aux import get_point_annotation_lines, map_markers
from ....plots.map import MapPlot
from .....statistics import generate_colourbar_detail


class MapPlotly(MapPlot):
    """Map drawn with plotly, held by PlottingPlotly as self.map"""

    def __init__(self, plotting):
        """
        Initialise the MapPlotly instance.

        Parameters
        ----------
        plotting : object
            The plotting instance (PlottingPlotly) that holds this object.
        """

        super().__init__(plotting)

        # land, coastlines and borders of the map in projected coordinates, kept for each
        # projection and resolution as projecting them takes about a second and they do not
        # change with the data
        self.projected_map_lines = {}

        # figure the plot was last drawn on and its characteristics, set by the drawing method,
        # so that the methods called on that plot afterwards do not need them passed
        self.fig = None
        self.plot_characteristics = None

    def make_map(
        self,
        fig,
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
        Renders the map on a plotly figure: cartopy projects everything into the map
        projection, and plotly draws it on plain x/y axes. The gridded model is a heatmap,
        resampled onto a regular raster in projected coordinates (any grid shape works, and
        its size does not depend on the model resolution), the stations are points on top,
        coloured by a calculated statistical metric, and the coastlines and borders are lines.

        Parameters
        ----------
        fig : plotly.graph_objects.Figure
            Figure to plot on.
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        plot_characteristics : dict
            Plot characteristics.
        plot_options : list
            Options to configure plot (not used yet in plotly).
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
            Extent of the map shown, [lon_min, lon_max, lat_min, lat_max], which the stations
            are also sized for; by default None, all the data shown.
        """

        # keep the figure drawn on and its characteristics for the methods called on this plot afterwards
        self.fig = fig
        self.plot_characteristics = plot_characteristics

        # get statistic per station (None if only model gridded data is loaded)
        z_statistic, active_map_valid_station_inds = self.get_data(
            networkspeci, zstat, labela=labela, labelb=labelb, date_range=date_range
        )

        projection = self.plotting.canvas_instance.plotcrs
        datacrs = self.plotting.canvas_instance.datacrs
        speci = networkspeci.split("|")[1]
        map_template = self.plotting.canvas_instance.plot_characteristics_templates["map"]
        # decimals of the values on hover: only the dashboard has them in its characteristics
        # (2), so the same number is used when they are not given
        rounding = self.plot_characteristics.get("marker_annotate_rounding", 2)
        plot_grid = var is not None and lon is not None and lat is not None

        # points of the data in projected coordinates, to set the limits of the map
        extent_points = []
        # values plotted, to set the limits of the colourbar
        plotted_values = []

        # gridded model, under the stations
        cell_tree = None
        if plot_grid:
            if np.ndim(lon) == 1:
                lon, lat = np.meshgrid(lon, lat)
            cells = projection.transform_points(datacrs, lon, lat)[..., :2].reshape(-1, 2)
            cell_values = np.ma.filled(
                np.ma.masked_invalid(var).astype(np.float32), np.nan
            ).ravel()
            # cells that the projection does not show have no place in it
            shown = np.isfinite(cells).all(axis=1)
            cells, cell_values = cells[shown], cell_values[shown]

            # regular raster in projected coordinates, each pixel with the value of its
            # nearest cell, so that the values on hover are the ones of the model
            cell_tree = cKDTree(cells)
            raster_shape = self.plot_characteristics["raster_shape"]
            raster_x = np.linspace(cells[:, 0].min(), cells[:, 0].max(), raster_shape[1])
            raster_y = np.linspace(cells[:, 1].min(), cells[:, 1].max(), raster_shape[0])
            pixels_x, pixels_y = np.meshgrid(raster_x, raster_y)
            distance, nearest = cell_tree.query(
                np.column_stack([pixels_x.ravel(), pixels_y.ravel()]), workers=-1
            )
            # typical distance between cells, to leave empty the pixels outside the grid
            sample = cells[:: max(1, len(cells) // 2000)]
            cell_size = np.median(cell_tree.query(sample, k=2)[0][:, 1])
            raster = np.where(distance <= cell_size, cell_values[nearest], np.nan)
            raster = raster.reshape(raster_shape).astype(np.float32)
            # longitude and latitude of each pixel, for the hover box
            pixels_lonlat = datacrs.transform_points(projection, pixels_x, pixels_y)[..., :2]

            self.fig.add_trace(
                go.Heatmap(
                    x=raster_x,
                    y=raster_y,
                    z=raster,
                    customdata=pixels_lonlat.astype(np.float32),
                    coloraxis="coloraxis",
                    opacity=self.plot_characteristics["plot"]["grid"]["alpha"],
                    hovertemplate=(
                        "Grid: %{{z:.{}f}}<br>Longitude: %{{customdata[0]:.2f}}"
                        "<br>Latitude: %{{customdata[1]:.2f}}<extra></extra>"
                    ).format(rounding),
                )
            )
            extent_points.append(cells)
            plotted_values.append(cell_values)

        resolution = self.get_land_polygon_resolution(map_template["map_resolution"])

        # ocean and land in the colours of the map (those of its colour preset, if they are
        # not set), under the grid and the stations as in the dashboard. They are shapes of
        # the figure, which plotly draws under all the data
        land_colour, ocean_colour = get_map_colours(map_template)
        # edge of the world in the projection
        boundary_x, boundary_y = projection.boundary.xy
        shapes = []
        if map_template.get("ocean_polygon", {}).get("visible", True):
            shapes.append(
                {
                    "path": "M" + "L".join(
                        "{:.0f},{:.0f}".format(x, y) for x, y in zip(boundary_x, boundary_y)
                    ) + "Z",
                    "fillcolor": ocean_colour,
                }
            )
        # projected once for each projection, as the land does not change with the data
        key = (projection.proj4_init, resolution, "land")
        if key not in self.projected_map_lines:
            land_path = ""
            # the files cannot be downloaded on machines without internet
            try:
                path = shapereader.natural_earth(
                    resolution=resolution, category="physical", name="land"
                )
                geometries = list(shapereader.Reader(path).geometries())
            except Exception as error:
                self.plotting.read_instance.logger.warning(
                    "Map land ({}) not available, not drawn: {}".format(resolution, error)
                )
                geometries = []
            for geometry in geometries:
                projected = projection.project_geometry(geometry, datacrs).simplify(
                    self.plot_characteristics["land_tolerance"]
                )
                for polygon in getattr(projected, "geoms", [projected]):
                    if polygon.is_empty:
                        continue
                    # the outline of the land and then its holes (e.g. lakes)
                    for ring in [polygon.exterior] + list(polygon.interiors):
                        land_path += "M" + "L".join(
                            "{:.0f},{:.0f}".format(x, y) for x, y in ring.coords
                        ) + "Z"
            self.projected_map_lines[key] = land_path
        if self.projected_map_lines[key]:
            shapes.append({"path": self.projected_map_lines[key], "fillcolor": land_colour})
        for shape in shapes:
            shape.update(
                {"type": "path", "xref": "x", "yref": "y", "layer": "below", "line": {"width": 0}}
            )

        # coastlines, and borders if they are shown, at the resolution of the map
        map_lines = [("physical", "coastline", 0.8)]
        if map_template.get("borders", {}).get("visible", False):
            map_lines.append(("cultural", "admin_0_boundary_lines_land", 0.4))
        for category, name, width in map_lines:
            # projected once for each projection, as they do not change with the data
            key = (projection.proj4_init, resolution, name)
            if key not in self.projected_map_lines:
                line_x, line_y = [], []
                # the files cannot be downloaded on machines without internet
                try:
                    path = shapereader.natural_earth(
                        resolution=resolution, category=category, name=name
                    )
                    geometries = list(shapereader.Reader(path).geometries())
                except Exception as error:
                    self.plotting.read_instance.logger.warning(
                        "Map {} ({}) not available, not drawn: {}".format(name, resolution, error)
                    )
                    geometries = []
                for geometry in geometries:
                    projected = projection.project_geometry(geometry, datacrs)
                    for line in getattr(projected, "geoms", [projected]):
                        # a missing value separates lines in plotly
                        line_x.extend(list(line.xy[0]) + [np.nan])
                        line_y.extend(list(line.xy[1]) + [np.nan])
                # as arrays, which plotly writes in much less space than lists
                self.projected_map_lines[key] = (
                    np.array(line_x, dtype=np.float32),
                    np.array(line_y, dtype=np.float32),
                )
            line_x, line_y = self.projected_map_lines[key]
            self.fig.add_trace(
                go.Scattergl(
                    x=line_x,
                    y=line_y,
                    mode="lines",
                    hoverinfo="skip",
                    line={"color": "black", "width": width},
                )
            )

        # edge of the world, over the grid as the coastlines
        self.fig.add_trace(
            go.Scattergl(
                x=np.array(boundary_x, dtype=np.float32),
                y=np.array(boundary_y, dtype=np.float32),
                mode="lines",
                hoverinfo="skip",
                line={"color": "black", "width": 0.8},
            )
        )

        # stations, coloured by the statistic
        station_sizing = None
        if z_statistic is not None:
            station_lon = self.plotting.read_instance.station_longitudes[networkspeci][
                active_map_valid_station_inds
            ]
            station_lat = self.plotting.read_instance.station_latitudes[networkspeci][
                active_map_valid_station_inds
            ]
            station_names = self.plotting.read_instance.station_names[networkspeci][
                active_map_valid_station_inds
            ]
            station_references = self.plotting.read_instance.station_references[networkspeci][
                active_map_valid_station_inds
            ]
            stations = projection.transform_points(datacrs, station_lon, station_lat)[:, :2]
            # stations that the projection does not show have no place in it
            shown = np.isfinite(stations).all(axis=1)

            # value of the grid under each station, added to its hover box
            station_grid = np.full(len(stations), np.nan)
            if cell_tree is not None:
                distance, nearest = cell_tree.query(stations[shown])
                station_grid[shown] = np.where(
                    distance <= cell_size, cell_values[nearest], np.nan
                )

            # hover box with the lines of the dashboard, and the grid value if there is one
            # (none for a station outside the grid)
            annotation = self.get_annotation(self.plot_characteristics, zstat, grid=plot_grid)
            hover_texts = []
            for station_ii in np.flatnonzero(shown):
                grid_value = station_grid[station_ii]
                lines = get_point_annotation_lines(
                    annotation,
                    [
                        station_names[station_ii],
                        station_references[station_ii],
                        station_lon[station_ii],
                        station_lat[station_ii],
                        z_statistic[station_ii],
                        grid_value if np.isfinite(grid_value) else None,
                    ],
                )
                hover_texts.append("<br>".join(lines))

            # an edge separates the stations from the gridded field underneath
            marker_line = {"width": 0}
            if plot_grid:
                stations_over_grid = self.plot_characteristics["plot"].get("stations_over_grid", {})
                marker_line = {
                    "color": stations_over_grid.get("edgecolor", "black"),
                    "width": 2 * stations_over_grid.get("linewidth", 0.4),
                }

            # styles of the stations as in Providentia dashboard: every station the same when
            # none is selected, otherwise the selected ones larger and the others faded
            shown_station_inds = active_map_valid_station_inds[shown]
            has_selection = hasattr(self.plotting.read_instance, "relative_selected_station_inds")
            selected = np.zeros(len(shown_station_inds), dtype=bool)
            if has_selection:
                selected = np.isin(
                    shown_station_inds, self.plotting.read_instance.relative_selected_station_inds
                )
            if self.plot_characteristics.get("marker_automatic", False):
                # sized for the range the map is shown with (see get_map_range)
                x_range, y_range = self.get_map_range(
                    projection, datacrs, map_extent, extent_points + [stations[shown]]
                )
                # what a page showing the map needs to size its stations again as it is
                # zoomed, with the same rules (get_map_view, get_map_marker_sizes and
                # get_map_marker_opacities): the settings, the world of the projection, the
                # room around the panel and which stations are selected, in their order
                station_sizing = {
                    "markers": {
                        key: map_markers[key]
                        for key in [
                            "map_marker_min_size",
                            "map_marker_max_size",
                            "map_marker_absolute_max_size",
                            "map_marker_reference_area",
                            "map_marker_area_fraction",
                            "map_auto_sizing_selected_size_boost",
                            "map_auto_sizing_min_opacity",
                            "map_auto_sizing_max_opacity",
                            "map_auto_sizing_reference_zoom",
                            "map_auto_sizing_unselected_opacity_dim",
                        ]
                    },
                    "x_limits": list(projection.x_limits),
                    "y_limits": list(projection.y_limits),
                    "margin": self.plot_characteristics["margin"],
                    "colourbar_height": self.plot_characteristics["colourbar_height"],
                    "selected": selected.tolist() if has_selection else None,
                }
                view_x, view_y, panel_width, panel_height = self.get_map_view(
                    self.plotting.figure_size, x_range, y_range
                )
                sizes = self.get_map_marker_sizes(
                    stations[shown],
                    view_x,
                    view_y,
                    panel_width,
                    panel_height,
                    has_selection,
                    selected,
                )
                opacities = self.get_map_marker_opacities(
                    projection, view_x, view_y, len(stations[shown]), has_selection, selected
                )
            else:
                zero_selected = self.plot_characteristics["marker_zero_stations_selected"]
                sizes = np.full(len(shown_station_inds), zero_selected["size"], dtype=np.float64)
                opacities = np.full(
                    len(shown_station_inds), zero_selected["opacity"], dtype=np.float64
                )
                if has_selection:
                    for style, points in [
                        ("marker_selected", selected),
                        ("marker_unselected", ~selected),
                    ]:
                        sizes[points] = self.plot_characteristics[style]["size"]
                        opacities[points] = self.plot_characteristics[style]["opacity"]

            self.fig.add_trace(
                go.Scattergl(
                    x=stations[shown, 0],
                    y=stations[shown, 1],
                    mode="markers",
                    marker={
                        "color": np.asarray(z_statistic, dtype=np.float64)[shown],
                        "coloraxis": "coloraxis",
                        "size": sizes,
                        "opacity": opacities,
                        "line": marker_line,
                    },
                    hovertext=hover_texts,
                    hoverinfo="text",
                    # index of each station among the stations read, as select_stations takes
                    # it, so that a click on the map knows the station
                    customdata=shown_station_inds,
                )
            )
            extent_points.append(stations[shown])
            plotted_values.append(np.asarray(z_statistic, dtype=np.float64)[shown])

        # axes without ticks and with the same scale, limited to the map extent or to the data
        # with a margin; the fixed style is in the layout of the plot characteristics, copied
        # as they are shared between every map drawn
        layout = copy.deepcopy(self.plot_characteristics["layout"])
        layout["shapes"] = shapes
        # room under the map, in pixels, for the colourbar and white space above it
        layout["margin"] = {
            **self.plot_characteristics["margin"],
            "b": self.plot_characteristics["colourbar_height"],
        }
        if station_sizing is not None:
            layout["meta"] = {"station_sizing": station_sizing}
        map_range = self.get_map_range(projection, datacrs, map_extent, extent_points)
        if map_range is not None:
            layout["xaxis"]["range"], layout["yaxis"]["range"] = map_range

        # horizontal colourbar under the map, with the limits, colourmap and label that the
        # statistic has in the other engines, none when the map has no value
        coloraxis = layout.pop("coloraxis")
        plotted_values = np.concatenate(plotted_values) if plotted_values else np.array([np.nan])
        if np.isfinite(plotted_values).any():
            z_vmin, z_vmax, z_label, z_colourmap, n_discrete, n_ticks = generate_colourbar_detail(
                self.plotting.read_instance,
                zstat,
                np.nanmin(plotted_values),
                np.nanmax(plotted_values),
                self.plot_characteristics,
                speci,
            )
            color_palettes = yaml.safe_load(
                open(join(PROVIDENTIA_ROOT, "settings/color_palettes.yaml"))
            )
            if z_colourmap in color_palettes:
                cmap = matplotlib.colors.LinearSegmentedColormap.from_list(
                    "providentia", color_palettes[z_colourmap], n_discrete
                )
            else:
                cmap = plt.get_cmap(z_colourmap, n_discrete)
            # one step for each colour of a discrete colourmap
            colorscale = []
            for colour_ii in range(cmap.N):
                colour = to_hex(cmap(colour_ii))
                colorscale.append([colour_ii / cmap.N, colour])
                colorscale.append([(colour_ii + 1) / cmap.N, colour])
            coloraxis.update(
                {"cmin": float(z_vmin), "cmax": float(z_vmax), "colorscale": colorscale}
            )
            coloraxis["colorbar"]["tickvals"] = np.linspace(
                z_vmin, z_vmax, n_ticks, endpoint=True
            ).tolist()
            coloraxis["colorbar"]["title"]["text"] = z_label
            layout["coloraxis"] = coloraxis
        self.fig.update_layout(**layout)

    def get_map_range(self, projection, datacrs, map_extent, extent_points):
        """
        Get the range of the axes of a plotly map, in projected coordinates: the map extent
        if one is given, through the middles of its edges as set_map_extent() does for a
        matplotlib map, or else everything drawn with a margin of 5% on each side.

        Parameters
        ----------
        projection : cartopy.crs.Projection
            Projection of the map.
        datacrs : cartopy.crs.CRS
            Coordinate reference system of the longitudes and latitudes.
        map_extent : array-like, shape (4,)
            Map extent in the form [lon_min, lon_max, lat_min, lat_max], or None.
        extent_points : list
            Points of everything drawn on the map (stations and grid cells), in projected
            coordinates, as arrays of shape (n, 2).

        Returns
        -------
        tuple or None
            Range of the x axis and of the y axis, None with no map extent and nothing drawn.
        """

        if map_extent is not None and len(map_extent) == 4:
            mlon = np.mean(map_extent[:2])
            mlat = np.mean(map_extent[2:])
            middles = projection.transform_points(
                datacrs,
                np.array([map_extent[0], mlon, map_extent[1], mlon], dtype=np.float64),
                np.array([mlat, map_extent[2], mlat, map_extent[3]], dtype=np.float64),
            )[:, :2]
            low, high = middles.min(axis=0), middles.max(axis=0)
            return [low[0], high[0]], [low[1], high[1]]

        if not extent_points:
            return None

        points = np.concatenate(extent_points)
        low, high = points.min(axis=0), points.max(axis=0)
        margin = 0.05 * (high - low)
        return [low[0] - margin[0], high[0] + margin[0]], [low[1] - margin[1], high[1] + margin[1]]

    def get_map_view(self, figure_size, x_range, y_range):
        """
        Get the part of the world a plotly map shows as it is first shown, and the panel it
        is drawn in, which the automatic size and opacity of its stations are measured on
        (the plotly counterpart of get_map_view() in engines/matplotlib/plots/map.py, for a matplotlib axis).

        Parameters
        ----------
        figure_size : tuple
            Width and height in pixels of where the figure is shown.
        x_range : list
            Range of the x axis the map is given, in projected coordinates (see get_map_range).
        y_range : list
            Range of the y axis the map is given, in projected coordinates.

        Returns
        -------
        view_x : tuple
            Lowest and highest x shown, in projected coordinates.
        view_y : tuple
            Lowest and highest y shown, in projected coordinates.
        panel_width : float
            Width of the panel the map is drawn in, in pixels.
        panel_height : float
            Height of the panel the map is drawn in, in pixels.
        """

        # panel of the map: the figure without its margins, the colourbar under it included
        width, height = figure_size
        margin = self.plot_characteristics["margin"]
        panel_width = max(width - margin.get("l", 0) - margin.get("r", 0), 1)
        panel_height = max(height - margin.get("t", 0) - self.plot_characteristics["colourbar_height"], 1)

        # range of the axes as the layout sets it, which plotly widens along one axis to fill
        # the panel, as both have the same scale
        low = np.array([x_range[0], y_range[0]])
        high = np.array([x_range[1], y_range[1]])
        span = np.maximum(high - low, 1.0)
        scale = min(panel_width / span[0], panel_height / span[1])
        centre = (low + high) / 2
        half_view = np.array([panel_width, panel_height]) / scale / 2
        view_x = (centre[0] - half_view[0], centre[0] + half_view[0])
        view_y = (centre[1] - half_view[1], centre[1] + half_view[1])

        return view_x, view_y, panel_width, panel_height

    def get_map_marker_sizes(self, 
        stations, view_x, view_y, panel_width, panel_height, has_selection, selected
    ):
        """
        Get the size of each station of a plotly map, as the automatic sizing of Providentia
        dashboard: from how densely the stations are packed into the map (MapPlot.calculate_station_marker_size()
        in plots/map.py), with the selected stations larger, for the caller to set on the figure. The map is looked at as it is first shown, as the figure is not
        made again when it is zoomed.

        Parameters
        ----------
        stations : np.ndarray
            Stations shown, in projected coordinates.
        view_x : tuple
            Lowest and highest x shown, in projected coordinates.
        view_y : tuple
            Lowest and highest y shown, in projected coordinates.
        panel_width : float
            Width of the panel the map is drawn in, in pixels.
        panel_height : float
            Height of the panel the map is drawn in, in pixels.
        has_selection : bool
            Whether stations are selected.
        selected : np.ndarray
            Whether each station shown is selected.

        Returns
        -------
        sizes : np.ndarray
            Diameter of each station, in pixels.
        """

        # plotly's pixels are CSS pixels, 96 to the inch, and the size is in points squared
        size = self.calculate_station_marker_size(
            stations[:, 0], stations[:, 1], view_x, view_y, panel_width, panel_height, 96
        )

        # a diameter in pixels from an area in points squared
        sizes = np.full(len(stations), np.sqrt(size) * 96 / 72)
        if has_selection:
            selected_size = size * map_markers["map_auto_sizing_selected_size_boost"]
            sizes[selected] = np.sqrt(selected_size) * 96 / 72

        return sizes

    def get_map_marker_opacities(self, projection, view_x, view_y, n_stations, has_selection, selected):
        """
        Get the opacity of each station of a plotly map, as the automatic sizing of Providentia
        dashboard: from how much of the world the map shows, and, when there is a selection,
        the stations not selected fainter.

        Parameters
        ----------
        projection : cartopy.crs.Projection
            Projection of the map.
        view_x : tuple
            Lowest and highest x shown, in projected coordinates.
        view_y : tuple
            Lowest and highest y shown, in projected coordinates.
        n_stations : int
            Number of stations shown.
        has_selection : bool
            Whether stations are selected.
        selected : np.ndarray
            Whether each station shown is selected.

        Returns
        -------
        opacities : np.ndarray
            Opacity of each station.
        """

        # how far the map is zoomed in from the whole world of the projection
        world_area = np.ptp(projection.x_limits) * np.ptp(projection.y_limits)
        view_area = np.ptp(view_x) * np.ptp(view_y)
        zoom_factor = np.clip(
            np.sqrt(world_area / view_area), 1.0, map_markers["map_auto_sizing_reference_zoom"]
        )
        opacity = map_markers["map_auto_sizing_min_opacity"] + (
            map_markers["map_auto_sizing_max_opacity"] - map_markers["map_auto_sizing_min_opacity"]
        ) * (zoom_factor - 1.0) / (map_markers["map_auto_sizing_reference_zoom"] - 1.0)

        opacities = np.full(n_stations, opacity)
        if has_selection:
            opacities[~selected] = opacity * map_markers["map_auto_sizing_unselected_opacity_dim"]

        return opacities
