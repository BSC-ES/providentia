""" Data of the scatter plot """
import numpy as np

from ...dashboard.components.legend import Legend
from ..plot_aux import get_deterministic_subsample, get_hex_code


class ScatterPlot:
    """Scatter data; the matplotlib scatter class inherits it and draws"""

    def __init__(self, plotting):
        """
        Initialise the ScatterPlot instance.

        Parameters
        ----------
        plotting : object
            The plotting instance (PlottingMatplotlib) that holds this object,
            with the read and canvas instances and the plot element tracking.
        """

        self.plotting = plotting

    def get_data(self, networkspeci, data_labels, plot_characteristics, plot_options):
        """
        Gets the data of the scatter plot: per model, the (observations, model) pairs
        where both have a value, capped at max_points. They are also kept on the canvas
        as scatter_plotted_pairs, so that the regression fits what is drawn.
        The drawing is done by make_scatter in ScatterMatplotlib.

        Parameters
        ----------
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        data_labels : list
            Data arrays to plot.
        plot_characteristics : dict
            Plot characteristics.
        plot_options : list
            Options to configure plot.

        Returns
        -------
        pairs : dict
            Per model data label, the (observations, model) arrays to draw, in the order
            of data_labels.
        """

        # if 'obs' in plot_options, set data labels to just observations data label
        if "obs" in plot_options:
            data_labels = [self.plotting.read_instance.observations_data_label]

        # get valid data labels for networkspeci
        valid_data_labels = self.plotting.canvas_instance.selected_station_data_labels[
            networkspeci
        ]

        # cut data_labels for those in valid data labels
        cut_data_labels = [
            data_label for data_label in data_labels if data_label in valid_data_labels
        ]

        # observations data (flattened), undropped - each model has its own
        # missing timestamps, so pairing is worked out per model below
        observations_data_raw = self.plotting.canvas_instance.selected_station_data[
            networkspeci
        ]["flat"][
            valid_data_labels.index(self.plotting.read_instance.observations_data_label), 0, :
        ]

        # (observations, model) pairs actually plotted, reused by
        # linear_regression() so its fit matches what is drawn
        self.plotting.canvas_instance.scatter_plotted_pairs = {}

        # iterate through data labels
        pairs = {}
        for data_label in cut_data_labels:
            # continue for observations data label
            if data_label == self.plotting.read_instance.observations_data_label:
                continue

            # get model data (flattened)
            model_data_raw = self.plotting.canvas_instance.selected_station_data[networkspeci][
                "flat"
            ][valid_data_labels.index(data_label), 0, :]

            # only pairs where both observations and this model have a
            # value
            valid = ~np.isnan(observations_data_raw) & ~np.isnan(model_data_raw)
            observations_data = observations_data_raw[valid]
            model_data = model_data_raw[valid]

            # cap points drawn - deterministic, so a redraw is stable
            if (
                "max_points" in plot_characteristics
                and observations_data.size > plot_characteristics["max_points"]
            ):
                inds_subset = get_deterministic_subsample(
                    observations_data.size, plot_characteristics["max_points"]
                )
                observations_data = observations_data[inds_subset]
                model_data = model_data[inds_subset]

            self.plotting.canvas_instance.scatter_plotted_pairs[(networkspeci, data_label)] = (
                observations_data,
                model_data,
            )
            pairs[data_label] = (observations_data, model_data)

        return pairs

    def get_hover_content(self, data_label, plot_characteristics):
        """
        What the hover box of a point of the scatter says, the same for every engine: the
        display label of its data label as title, in its colour, then the observations (x)
        and the model (y), each with its decimals. Each engine puts the values in and shows it.

        Parameters
        ----------
        data_label : str
            Data label of the point hovered.
        plot_characteristics : dict
            Plot characteristics, with the decimals of the values (marker_annotate_rounding),
            which only the dashboard has, so 2 when they are not given.

        Returns
        -------
        dict
            "title" (str), "colour" (str, a hex code) and "lines" (list of dict with "label"
            and "rounding", the decimals of the value).
        """

        read_instance = self.plotting.read_instance
        rounding = plot_characteristics.get("marker_annotate_rounding", 2)

        return {
            "title": Legend.get_display_label(read_instance, data_label),
            "colour": get_hex_code(read_instance.plotting_params[data_label]["colour"]),
            "lines": [
                {"label": "x", "rounding": rounding},
                {"label": "y", "rounding": rounding},
            ],
        }
