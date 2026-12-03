""" Auxiliary plotting functions that need plotly, for the plotly figures of the library and the website """

import numpy as np

from .plotting.plot_aux import map_markers, calculate_map_marker_size


def get_map_view(plot_characteristics, figure_size, extent_points):
    """
    Get the part of the world a plotly map shows as it is first shown, and the panel it
    is drawn in, which the automatic size and opacity of its stations are measured on
    (the plotly counterpart of get_map_view() in engines/matplotlib/plot_aux.py, for a matplotlib axis).

    Parameters
    ----------
    plot_characteristics : dict
        Plot characteristics of the map.
    figure_size : tuple
        Width and height in pixels of where the figure is shown.
    extent_points : np.ndarray
        Points of everything drawn on the map (stations and grid cells), in projected
        coordinates, which set the range of its axes.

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
    margin = plot_characteristics["margin"]
    panel_width = max(width - margin.get("l", 0) - margin.get("r", 0), 1)
    panel_height = max(height - margin.get("t", 0) - plot_characteristics["colourbar_height"], 1)

    # range of the axes as the layout sets it, the data with a margin of 5% on each side,
    # which plotly widens along one axis to fill the panel, as both have the same scale
    low, high = extent_points.min(axis=0), extent_points.max(axis=0)
    span = np.maximum((high - low) * 1.1, 1.0)
    scale = min(panel_width / span[0], panel_height / span[1])
    centre = (low + high) / 2
    half_view = np.array([panel_width, panel_height]) / scale / 2
    view_x = (centre[0] - half_view[0], centre[0] + half_view[0])
    view_y = (centre[1] - half_view[1], centre[1] + half_view[1])

    return view_x, view_y, panel_width, panel_height


def get_map_marker_sizes(
    stations, view_x, view_y, panel_width, panel_height, has_selection, selected
):
    """
    Get the size of each station of a plotly map, as the automatic sizing of Providentia
    dashboard: from how densely the stations are packed into the map (calculate_map_marker_size()
    in plot_aux.py), with the selected stations larger, for the caller to set on the figure. The map is looked at as it is first shown, as the figure is not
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
    size = calculate_map_marker_size(
        stations[:, 0], stations[:, 1], view_x, view_y, panel_width, panel_height, 96
    )

    # a diameter in pixels from an area in points squared
    sizes = np.full(len(stations), np.sqrt(size) * 96 / 72)
    if has_selection:
        selected_size = size * map_markers["map_auto_sizing_selected_size_boost"]
        sizes[selected] = np.sqrt(selected_size) * 96 / 72

    return sizes


def get_map_marker_opacities(projection, view_x, view_y, n_stations, has_selection, selected):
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
