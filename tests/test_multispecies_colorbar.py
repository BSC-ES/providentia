import os
import warnings
from types import SimpleNamespace

import matplotlib.pyplot as plt
import matplotlib.transforms as mtransforms
import numpy as np
import pytest
import yaml

import providentia as prv
import providentia.report as report_module
from providentia.auxiliar import CURRENT_PATH, expand_plot_characteristics
from providentia.plotting.engines.matplotlib.plots.table_heatmap import (
    TableHeatmapMatplotlib,
)
from providentia.report import Report
from providentia.statistics import generate_colourbar_detail

PROVIDENTIA_ROOT = os.path.dirname(CURRENT_PATH)


@pytest.fixture(autouse=True)
def suppress_warnings():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        yield


@pytest.mark.parametrize(
    "zstat, label_units, expected",
    [
        ("Mean", "ug m-3", "Mean [ug m-3]"),
        ("Mean_bias", "ug m-3", "Mean bias [ug m-3]"),
        ("MB", "ug m-3", "MB [ug m-3]"),
        ("RMSE", "ug m-3", "RMSE [ug m-3]"),
        ("NMB", "ug m-3", "NMB [%]"),
        ("r", "ug m-3", "r"),
        ("Mean", None, "Mean [nmol mol-1]"),
        ("Mean", "", "Mean [nmol mol-1]"),
        (None, "ug m-3", "sconco3 [ug m-3]"),
        (None, None, "sconco3"),
    ],
)
def test_generate_colourbar_detail_label_units(zstat, label_units, expected):
    read_instance = SimpleNamespace(
        measurement_units={"EBAS|sconco3": "nmol mol-1"},
    )
    plot_characteristics = {"cb_label": {"label": ""}}

    z_label = generate_colourbar_detail(
        read_instance,
        zstat,
        0,
        1,
        plot_characteristics,
        "EBAS|sconco3",
        only_label=True,
        label_units=label_units,
    )

    assert z_label == expected


def _make_library_instance(multispecies_units):
    inst = prv.Providentia(
        network="EBAS",
        species="sconco3, sconcno2",
        resolution="hourly",
        start_date="20180101",
        end_date="20180401",
        model="cams61_monarch_ph2-eu-000 (MONARCH)",
        temporal_colocation=True,
        spatial_colocation=True,
        multispecies_units=multispecies_units,
        tests=True,
    )
    inst.load()
    return inst


def test_library_multispecies_heatmap_colorbar_units():
    inst = _make_library_instance(multispecies_units="ug m-3")

    # multispecies heatmap with measurement-units stat uses multispecies_units
    fig = inst.plot("heatmap-Mean", multispecies=True, return_plot=True)
    assert fig.axes[-1].get_xlabel() == "Mean [ug m-3]"
    plt.close(fig)

    # multispecies heatmap via plot_options uses multispecies_units
    fig = inst.plot("heatmap-Mean", plot_options=["multispecies"], return_plot=True)
    assert fig.axes[-1].get_xlabel() == "Mean [ug m-3]"
    plt.close(fig)

    # multispecies bias heatmap for basic stat uses multispecies_units
    fig = inst.plot("heatmap-Mean", bias=True, multispecies=True, return_plot=True)
    assert fig.axes[-1].get_xlabel() == "Mean bias [ug m-3]"
    plt.close(fig)

    # multispecies modbias heatmap with measurement-units stat uses multispecies_units
    fig = inst.plot("heatmap-MB", multispecies=True, return_plot=True)
    assert fig.axes[-1].get_xlabel() == "MB [ug m-3]"
    plt.close(fig)

    # unitless and percentage stats keep their own units
    fig = inst.plot("heatmap-r", multispecies=True, return_plot=True)
    assert fig.axes[-1].get_xlabel() == "r"
    plt.close(fig)

    fig = inst.plot("heatmap-NMB", multispecies=True, return_plot=True)
    assert fig.axes[-1].get_xlabel() == "NMB [%]"
    plt.close(fig)

    # single-species heatmap keeps measurement units even when multispecies_units is set
    fig = inst.plot("heatmap-Mean", multispecies=False, return_plot=True)
    assert fig.axes[-1].get_xlabel() == "Mean [nmol mol-1]"
    plt.close(fig)


def test_library_multispecies_heatmap_without_unit_conversion():
    inst = _make_library_instance(multispecies_units=None)

    fig = inst.plot("heatmap-Mean", multispecies=True, return_plot=True)
    assert fig.axes[-1].get_xlabel() == "Mean [nmol mol-1]"
    plt.close(fig)


def test_dashboard_heatmap_draw_colourbar_multispecies_units():
    with open(os.path.join(PROVIDENTIA_ROOT, "settings/plot_characteristics.yaml")) as f:
        templates = expand_plot_characteristics(yaml.safe_load(f), "dashboard", engine="matplotlib")

    read_instance = SimpleNamespace(
        mode="dashboard",
        measurement_units={"EBAS|sconco3": "nmol mol-1", "EBAS|sconcno2": "nmol mol-1"},
        multispecies_units="ug m-3",
    )
    canvas_instance = SimpleNamespace(
        heatmap_slot=mtransforms.Bbox.from_bounds(0.1, 0.1, 0.7, 0.7)
    )
    plotting = SimpleNamespace(read_instance=read_instance, canvas_instance=canvas_instance)

    heatmap = TableHeatmapMatplotlib(plotting)
    fig, ax = plt.subplots()
    ax.pcolormesh(np.array([[1.0, 2.0], [3.0, 4.0]]))
    heatmap.ax = ax
    heatmap.plot_characteristics = templates["heatmap"]

    # multispecies active -> uses multispecies_units for measurement-units stats
    heatmap.draw_colourbar(
        "Mean", bias=False, networkspeci="EBAS|sconco3", plot_options=["multispecies"]
    )
    cb_ax = next(child for child in ax.child_axes if child.get_label() == "heatmap_cb")
    assert cb_ax.get_ylabel() == "Mean [ug m-3]"

    heatmap.draw_colourbar(
        "Mean", bias=True, networkspeci="EBAS|sconco3", plot_options=["multispecies"]
    )
    cb_ax = next(child for child in ax.child_axes if child.get_label() == "heatmap_cb")
    assert cb_ax.get_ylabel() == "Mean bias [ug m-3]"

    # unitless stat keeps empty units
    heatmap.draw_colourbar(
        "r", bias=True, networkspeci="EBAS|sconco3", plot_options=["multispecies"]
    )
    cb_ax = next(child for child in ax.child_axes if child.get_label() == "heatmap_cb")
    assert cb_ax.get_ylabel() == "r"

    # single-species heatmap keeps measurement_units even when multispecies_units is set
    heatmap.draw_colourbar("Mean", bias=False, networkspeci="EBAS|sconco3", plot_options=[])
    cb_ax = next(child for child in ax.child_axes if child.get_label() == "heatmap_cb")
    assert cb_ax.get_ylabel() == "Mean [nmol mol-1]"

    plt.close(fig)


def test_report_multispecies_heatmap_colorbar_units(tmp_path, monkeypatch):
    captured = {}
    orig_generate_colourbar = report_module.generate_colourbar

    def spy_generate_colourbar(read_inst, axs, cb_axs, zstat, pc, networkspeci, **kwargs):
        result = orig_generate_colourbar(read_inst, axs, cb_axs, zstat, pc, networkspeci, **kwargs)
        for page_dict in read_inst.plot_dictionary.values():
            if page_dict.get("cb_ax") in cb_axs:
                captured[page_dict["plot_type"]] = page_dict["cb_ax"].get_xlabel()
        return result

    monkeypatch.setattr(report_module, "generate_colourbar", spy_generate_colourbar)

    report = Report(
        conf="tests/tests_ghost.conf",
        plots="heatmap-Mean_multispecies,heatmap-Mean_bias_multispecies,heatmap-Mean,heatmap-r_multispecies",
        multispecies_units="ug m-3",
        report=True,
        compression=False,
    )
    report.sub_opts["LOCAL"]["report_filename"] = str(tmp_path / "multispecies_cb.pdf")
    report.run()

    assert captured["heatmap-Mean_multispecies"] == "Mean [ug m-3]"
    assert captured["heatmap-Mean_bias_multispecies"] == "Mean bias [ug m-3]"
    assert captured["heatmap-Mean"] == "Mean [nmol mol-1]"
    assert captured["heatmap-r_multispecies"] == "r"
