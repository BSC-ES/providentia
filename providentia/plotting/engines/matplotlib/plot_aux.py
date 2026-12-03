""" Auxiliary plotting functions for matplotlib maps, the counterparts of those in engines/plotly/plot_aux.py """

import math

import numpy as np

from ...plot_aux import map_markers, calculate_map_marker_size


def get_map_view(ax, datacrs, longitudes, latitudes, map_extent=None):
    """
    Read from a matplotlib map axis the inputs calculate_map_marker_size() needs
    to size the markers by how densely the stations fill the visible map:
    the station positions, the visible area (in the same coordinates as
    the positions) and the size of the axis in pixels.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Map axis the stations are plotted on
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
        projected = ax.projection.transform_points(datacrs, longitudes, latitudes)
        coords_x, coords_y = projected[:, 0], projected[:, 1]
        xlim, ylim = ax.get_xlim(), ax.get_ylim()
        view_x = (min(xlim), max(xlim))
        view_y = (min(ylim), max(ylim))
    else:
        coords_x, coords_y, view_x, view_y = longitudes, latitudes, None, None

    return (
        coords_x,
        coords_y,
        view_x,
        view_y,
        ax.bbox.width,
        ax.bbox.height,
        ax.figure.dpi,
    )


def get_map_marker_sizes(ax, datacrs, longitudes, latitudes):
    """
    Get the automatic size of the unselected and selected stations of a
    matplotlib map, from how densely the stations fill the visible map
    (calculate_map_marker_size() in plot_aux.py, shared with every mode), the
    selected ones larger.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Map axis the stations are plotted on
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
    coords_x, coords_y, view_x, view_y, panel_width, panel_height, dpi = get_map_view(
        ax, datacrs, longitudes, latitudes
    )
    unsel_size = calculate_map_marker_size(
        coords_x, coords_y, view_x, view_y, panel_width, panel_height, dpi
    )
    sel_size = unsel_size * map_markers["map_auto_sizing_selected_size_boost"]

    return unsel_size, sel_size


def get_map_marker_opacities(ax, any_selected):
    """
    Get the automatic opacity of the unselected and selected stations of a
    matplotlib map, from how far it is zoomed in: fainter when it shows the
    whole world, where they overplot, more solid as it is zoomed in. When
    there is a selection, the unselected stations are dimmed.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Map axis the stations are plotted on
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
    xlim = ax.get_xlim()
    ylim = ax.get_ylim()
    current_area = abs(xlim[1] - xlim[0]) * abs(ylim[1] - ylim[0])
    x0, x1 = ax.projection.x_limits
    y0, y1 = ax.projection.y_limits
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
