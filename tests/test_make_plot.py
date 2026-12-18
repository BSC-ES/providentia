import warnings
from .aux_functions import check_annotation, plot
import providentia as prv
from providentia.dashboard.components.legend import Legend
from providentia.plotting.plot_aux import get_hex_code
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


@pytest.fixture(autouse=True)
def suppress_warnings():
    # Hide runtime errors coming from calculating statistics with nans
    # These nans appear because sometimes we don't have data for all stations
    # In the whole period of time
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        yield


@pytest.mark.parametrize("inst, statistic_mode, network_type", possibilities)
def test_make_timeseries(inst, statistic_mode, network_type):
    plot(inst, statistic_mode, network_type, "timeseries", ["annotate", "smooth"])
    plot(
        inst,
        statistic_mode,
        network_type,
        "timeseries-r2-monthly",
        ["annotate", "smooth"],
    )
    plot(
        inst,
        statistic_mode,
        network_type,
        "timeseries-r-annual",
        ["annotate", "smooth"],
    )
    plot(
        inst,
        statistic_mode,
        network_type,
        "timeseries-Mean-daily",
        ["annotate", "smooth"],
    )

    # hover box of the dashboard, with the time as its title
    annotation = check_annotation(inst, "timeseries")
    assert annotation["title"] == "Time"


@pytest.mark.parametrize("inst, statistic_mode, network_type", possibilities)
def test_make_distribution(inst, statistic_mode, network_type):
    plot(inst, statistic_mode, network_type, "distribution", ["annotate"])
    
    # hover box of the dashboard, with the species as its title
    annotation = check_annotation(inst, "distribution")
    assert annotation["title"] == inst.species[0]


@pytest.mark.parametrize("inst, statistic_mode, network_type", possibilities)
def test_make_histogram(inst, statistic_mode, network_type):
    plot(inst, statistic_mode, network_type, "histogram", ["annotate"])

    # hover box of the dashboard, with the species as its title
    annotation = check_annotation(inst, "histogram")
    assert annotation["title"] == inst.species[0]


@pytest.mark.parametrize("inst, statistic_mode, network_type", possibilities)
def test_make_statsummary(inst, statistic_mode, network_type):
    plot(inst, statistic_mode, network_type, "statsummary")
    plot(inst, statistic_mode, network_type, "statsummary", ["bias"])


@pytest.mark.parametrize("inst, statistic_mode, network_type", possibilities)
def test_make_map(inst, statistic_mode, network_type):
    plot(inst, statistic_mode, network_type, "map-Median", ["domain"])

    # hover box of the dashboard: the station, then the statistic with the decimals of the
    # plot characteristics
    plot_characteristics = inst.plotting.map.plot_characteristics
    annotation = inst.plotting.map.get_annotation(plot_characteristics, "Median")
    assert annotation["title"] is None
    assert annotation["colour"] is None
    assert annotation["lines"] == [
        {"label": "Station", "rounding": None},
        {"label": "Reference", "rounding": None},
        {"label": "Longitude", "rounding": 2},
        {"label": "Latitude", "rounding": 2},
        {"label": "Median", "rounding": plot_characteristics.get("marker_annotate_rounding", 2)},
    ]


@pytest.mark.parametrize("inst, statistic_mode, network_type", possibilities)
def test_make_taylor(inst, statistic_mode, network_type):
    plot(inst, statistic_mode, network_type, "taylor-r", ["annotate"])
    plot(inst, statistic_mode, network_type, "taylor-r2", ["annotate"])

    # hover box of the dashboard: the display label of the model hovered, in its colour, then
    # the station (only in "perstation" mode), the statistic last drawn and the standard
    # deviation with the decimals of the plot characteristics
    plot_characteristics = inst.plotting.taylor.plot_characteristics
    rounding = plot_characteristics.get("marker_annotate_rounding", 2)
    for data_label in inst.data_labels:
        if data_label == inst.observations_data_label:
            continue
        annotation = inst.plotting.taylor.get_annotation(data_label, plot_characteristics)
        assert annotation == {
            "title": Legend.get_display_label(inst, data_label),
            "colour": get_hex_code(inst.plotting_params[data_label]["colour"]),
            "lines": [
                {"label": "Station", "rounding": None},
                {"label": "Reference", "rounding": None},
                {"label": "r2", "rounding": rounding},
                {"label": "StdDev", "rounding": rounding},
            ],
        }


@pytest.mark.parametrize("inst, statistic_mode, network_type", possibilities)
def test_make_heatmap(inst, statistic_mode, network_type):
    plot(inst, statistic_mode, network_type, "heatmap-Median")


@pytest.mark.parametrize("inst, statistic_mode, network_type", possibilities)
def test_make_table(inst, statistic_mode, network_type):
    plot(inst, statistic_mode, network_type, "table-RMSE")


@pytest.mark.parametrize("inst, statistic_mode, network_type", possibilities)
def test_make_periodic(inst, statistic_mode, network_type):
    plot(inst, statistic_mode, network_type, "periodic-r")

    # hover box of the dashboard, with the temporal resolution as its title
    for resolution in inst.periodic_relevant_temporal_resolutions:
        annotation = check_annotation(inst, "periodic", resolution)
        assert annotation["title"] == {"hour": "Hour", "dayofweek": "Day", "month": "Month"}[
            resolution
        ]


@pytest.mark.parametrize("inst, statistic_mode, network_type", possibilities)
def test_make_periodic_violin(inst, statistic_mode, network_type):
    plot(inst, statistic_mode, network_type, "periodic-violin")

    # hover box of the dashboard, with the temporal resolution as its title
    for resolution in inst.periodic_relevant_temporal_resolutions:
        annotation = check_annotation(inst, "periodic-violin", resolution)
        assert annotation["title"] == {"hour": "Hour", "dayofweek": "Day", "month": "Month"}[
            resolution
        ]


@pytest.mark.parametrize("inst, statistic_mode, network_type", possibilities)
def test_make_scatter(inst, statistic_mode, network_type):
    plot(inst, statistic_mode, network_type, "scatter", ["regression"])

    # hover box of the dashboard: the display label of the model hovered, in its colour, then
    # the observations (x) and the model (y) with the decimals of the plot characteristics
    plot_characteristics = inst.plotting.scatter.plot_characteristics
    rounding = plot_characteristics.get("marker_annotate_rounding", 2)
    for data_label in inst.data_labels:
        if data_label == inst.observations_data_label:
            continue
        annotation = inst.plotting.scatter.get_annotation(data_label, plot_characteristics)
        assert annotation == {
            "title": Legend.get_display_label(inst, data_label),
            "colour": get_hex_code(inst.plotting_params[data_label]["colour"]),
            "lines": [{"label": "x", "rounding": rounding}, {"label": "y", "rounding": rounding}],
        }


# FAIRMODE target plot cannot be created for od550aero
@pytest.mark.parametrize("inst, statistic_mode, network_type", possibilities[0:3])
def test_make_fairmode_target(inst, statistic_mode, network_type):
    plot(inst, statistic_mode, network_type, "fairmode-target")

    # hover box of the dashboard: the display label of the model hovered, in its colour, then
    # the station of the point and its position on the target with the decimals of the plot
    # characteristics
    plot_characteristics = inst.plotting.fairmode_target.plot_characteristics
    rounding = plot_characteristics.get("marker_annotate_rounding", 2)
    for data_label in inst.data_labels:
        if data_label == inst.observations_data_label:
            continue
        annotation = inst.plotting.fairmode_target.get_annotation(
            data_label, plot_characteristics
        )
        assert annotation == {
            "title": Legend.get_display_label(inst, data_label),
            "colour": get_hex_code(inst.plotting_params[data_label]["colour"]),
            "lines": [
                {"label": "Station", "rounding": None},
                {"label": "Reference", "rounding": None},
                {"label": "Area type", "rounding": None},
                {"label": "Station type", "rounding": None},
                {"label": "CRMSE / β·RMSᵤ", "rounding": rounding},
                {"label": "MB / β·RMSᵤ", "rounding": rounding},
            ],
        }


# FAIRMODE statsummary plot cannot be created for od550aero
@pytest.mark.parametrize("inst, statistic_mode, network_type", possibilities[0:3])
def test_make_fairmode_statsummary(inst, statistic_mode, network_type):
    plot(inst, statistic_mode, network_type, "fairmode-statsummary")

    # hover box of the dashboard: the display label of the model hovered, in its colour, then
    # the station of the dot and its x with the decimals of the plot characteristics
    plot_characteristics = inst.plotting.fairmode_statsummary.plot_characteristics
    rounding = plot_characteristics.get("marker_annotate_rounding", 2)
    for data_label in inst.data_labels:
        if data_label == inst.observations_data_label:
            continue
        annotation = inst.plotting.fairmode_statsummary.get_annotation(
            data_label, plot_characteristics
        )
        assert annotation == {
            "title": Legend.get_display_label(inst, data_label),
            "colour": get_hex_code(inst.plotting_params[data_label]["colour"]),
            "lines": [
                {"label": "Station", "rounding": None},
                {"label": "Reference", "rounding": None},
                {"label": "Area type", "rounding": None},
                {"label": "Station type", "rounding": None},
                {"label": "x", "rounding": rounding},
            ],
        }


@pytest.mark.parametrize("inst, statistic_mode, network_type", possibilities)
def test_make_boxplot(inst, statistic_mode, network_type):
    plot(inst, statistic_mode, network_type, "boxplot")


# Contingency table cannot be created for od550aero
@pytest.mark.parametrize("inst, statistic_mode, network_type", possibilities[0:3])
def test_make_contingencytable(inst, statistic_mode, network_type):
    inst.load()
    inst.filter("station_reference", keep=["AT0034G_UVP"])
    plot(inst, statistic_mode, network_type, "contingencytable", load=False)


# Gerrity table cannot be created for od550aero
@pytest.mark.parametrize("inst, statistic_mode, network_type", possibilities[0:3])
def test_make_gerritytable(inst, statistic_mode, network_type):
    plot(inst, statistic_mode, network_type, "contingencytable", ["gerrity"])


@pytest.mark.parametrize("inst, statistic_mode, network_type", possibilities)
def test_make_metadata(inst, statistic_mode, network_type):
    plot(inst, statistic_mode, network_type, "metadata")
