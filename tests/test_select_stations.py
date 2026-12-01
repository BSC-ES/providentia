import copy
import warnings

import numpy as np
import providentia as prv
import pytest

from providentia.statistics import get_selected_station_count, get_station_inds


possibilities = [
    (
        prv.Providentia(
            "tests/tests_ghost.conf",
            statistic_mode="Flattened",
            statistic_aggregation="",
            tests=True,
        ),
        "flattened",
        "ghost",
    ),
    (
        prv.Providentia(
            "tests/tests_ghost.conf",
            statistic_mode="Spatial|Temporal",
            statistic_aggregation="Median",
            tests=True,
        ),
        "spatial_temporal",
        "ghost",
    ),
    (prv.Providentia("tests/tests_ghost.conf", tests=True), "temporal_spatial", "ghost"),
    (
        prv.Providentia(
            "tests/tests_nonghost.conf",
            statistic_mode="Flattened",
            statistic_aggregation="",
            tests=True,
        ),
        "flattened",
        "nonghost",
    ),
    (
        prv.Providentia(
            "tests/tests_nonghost.conf",
            statistic_mode="Spatial|Temporal",
            statistic_aggregation="Median",
            tests=True,
        ),
        "spatial_temporal",
        "nonghost",
    ),
    (
        prv.Providentia("tests/tests_nonghost.conf", tests=True),
        "temporal_spatial",
        "nonghost",
    ),
]


@pytest.fixture(autouse=True)
def suppress_warnings():
    # Hide runtime errors coming from calculating statistics with nans
    # These nans appear because sometimes we don't have data for all stations
    # In the whole period of time
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        yield


def assert_selected(inst, station_inds):
    for networkspeci in inst.networkspecies:
        np.testing.assert_array_equal(inst.station_inds[networkspeci], station_inds)


@pytest.mark.parametrize("inst, statistic_mode, network_type", possibilities)
def test_select_stations(inst, statistic_mode, network_type):
    # Setup: read, keep the stations of the plots and of the map before selecting
    inst.load()
    networkspeci = inst.networkspecies[0]
    every_station = copy.deepcopy(inst.station_inds[networkspeci])
    valid_station_inds = copy.deepcopy(inst.valid_station_inds)
    assert len(every_station) >= 2
    station = every_station[0]

    # Select one station: the plots use only it, the map keeps every station
    inst.select_stations([station])
    assert_selected(inst, [station])
    assert get_selected_station_count(inst, inst, networkspeci) == 1
    for label, inds in valid_station_inds[networkspeci].items():
        np.testing.assert_array_equal(inst.valid_station_inds[networkspeci][label], inds)

    # Filter while a station is selected: filtering out another station keeps the selection
    other_station = inst.station_references[networkspeci][every_station[1]]
    inst.filter("station_reference", remove=[other_station])
    assert_selected(inst, [station])

    # Wrong input: a station that was not read, leaves the selection as it was
    inst.select_stations([len(inst.station_references[networkspeci])])
    assert_selected(inst, [station])
    
    # Wrong input: a station that was none, leaves the selection as it was
    inst.select_stations([])
    assert_selected(inst, [station])

    # Back to every station: the plots use every valid station (without the one filtered out)
    inst.select_stations()
    assert not hasattr(inst, "relative_selected_station_inds")
    np.testing.assert_array_equal(
        inst.station_inds[networkspeci], get_station_inds(inst, inst, networkspeci, None)
    )
    assert station in inst.station_inds[networkspeci]

    # A new read clears the selection: the plots use every station of the setup
    inst.select_stations([station])
    inst.load()
    assert not hasattr(inst, "relative_selected_station_inds")
    np.testing.assert_array_equal(inst.station_inds[networkspeci], every_station)
