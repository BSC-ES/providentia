from .aux_functions import read_data
import providentia as prv
import pytest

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


@pytest.mark.parametrize("inst, statistic_mode, network_type", possibilities)
def test_statistics(inst, statistic_mode, network_type):
    # the statistic mode does not change the data that is read, so every mode has the same reference
    path = f"tests/reference/read/{network_type}/data.npy"
    inst.load()
    read_data(inst, path)


def test_calibration():
    inst = prv.Providentia("tests/tests_calibration.conf")
    path = "tests/reference/read/nonghost/calibration.npy"
    inst.load()
    read_data(inst, path)


def test_forecast():
    inst = prv.Providentia("tests/tests_forecast.conf")
    path = "tests/reference/read/nonghost/forecast.npy"
    inst.load()
    read_data(inst, path)
