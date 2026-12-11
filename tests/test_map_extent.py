import cartopy.crs as ccrs
import numpy as np
import pytest

from providentia.plotting.plot_aux import get_map_extent_from_view


# projection of the map, x and y limits of the view in projected coordinates, and the map
# extent expected ([lon_min, lon_max, lat_min, lat_max])
possibilities = [
    # a view in longitude and latitude is its own extent
    (
        ccrs.PlateCarree(),
        [-10, 30], # in degrees
        [35, 60], # in degrees
        [-10, 30, 35, 60]),
    # the whole world of a projection is the whole world
    (
        ccrs.Robinson(),
        ccrs.Robinson().x_limits,
        ccrs.Robinson().y_limits,
        [-180, 180, -90, 90]),
    (
        ccrs.Mollweide(),
        ccrs.Mollweide().x_limits,
        ccrs.Mollweide().y_limits,
        [-180, 180, -90, 90]),
    # a regional view
    (
        ccrs.LambertConformal(
            central_longitude=10, 
            central_latitude=50),
        [-1500000, 1000000], # in metres
        [-1000000, 1200000], # in metres
        [-10.592, 23.860, 40.985, 60.305],
    ),
]


@pytest.mark.parametrize("projection, xlim, ylim, expected", possibilities)
def test_map_extent_from_view(projection, xlim, ylim, expected):
    map_extent = get_map_extent_from_view(
        projection, ccrs.PlateCarree(), xlim, ylim)

    np.testing.assert_allclose(map_extent, expected, atol=1e-3)
