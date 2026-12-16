""" Data shared by the distribution and the histogram, which both draw the density of values """
import numpy as np

from ...dashboard.components.legend import Legend
from ...statistics import calculate_statistic, get_selected_station_count
from ...warnings_prv import show_message
from ..plot_aux import get_hex_code


class DensityPlot:
    """Code shared by the distribution and the histogram (DistributionPlot and HistogramPlot inherit
    it): the data labels to draw, the "Station statistic" values and the hover box"""

    def __init__(self, plotting):
        """
        Initialise the DensityPlot instance.

        Parameters
        ----------
        plotting : object
            The plotting instance (PlottingMatplotlib or PlottingPlotly) that holds this object,
            with the read and canvas instances and the plot element tracking.
        """

        self.plotting = plotting

    def get_data_labels(self, networkspeci, data_labels, plot_options):
        """
        Data labels a distribution or histogram draws, and whether it is a bias plot.

        Parameters
        ----------
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        data_labels : list
            Data arrays to plot.
        plot_options : list
            Options to configure plot.

        Returns
        -------
        tuple
            The data labels asked for that have data for networkspeci (only the
            observations with the "obs" option), every data label with data for
            networkspeci, in the order of its data, and whether "bias" is in
            plot_options.
        """

        # determine if 'bias' in plot_options
        if "bias" in plot_options:
            bias = True
        else:
            bias = False

        # if 'obs' in plot_options, set data labels to just observations label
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

        return cut_data_labels, valid_data_labels, bias

    def _resolve_station_statistic(
        self, plot_type, plot_characteristics, station_statistic, networkspeci
    ):
        """
        Works out what a "Station statistic" distribution/histogram can show:
        it needs at least 2 stations to have any spread across stations at
        all, since a single station's value has nothing to compare it to.

        Where there are fewer, the dashboard falls back to the concentration
        plot, with "Station statistic" reset to "None" both in
        plot_characteristics and on the combobox itself, so that it does not
        go on showing a statistic that is not actually being plotted. Report
        and library do not make the plot at all, as they do for anything else
        they cannot draw as asked for - the statistic is part of the plot
        type name there, so drawing the raw values instead would leave a page
        or figure that does not match the name it was asked for.

        The count is taken from the stations actually behind the data being
        plotted (see get_selected_station_count()) - the dashboard's map
        selection, or every valid station for a report summary page or a
        library plot, but a report station page is drawn for one station at a
        time and has no spread across stations to show.

        Parameters
        ----------
        plot_type : str
            "distribution" or "histogram".
        plot_characteristics : dict
            Plot characteristics - mutated in place to reset
            "station_statistic" where the dashboard falls back.
        station_statistic : str
            Name of the statistic the user asked for.
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).

        Returns
        -------
        str
            "statistic" to draw the statistic's own per-station values,
            "concentration" to fall back to the raw values, or "skip" to not
            make the plot at all.
        """

        n_selected_stations = get_selected_station_count(
            self.plotting.read_instance, self.plotting.canvas_instance, networkspeci
        )
        if n_selected_stations >= 2:
            return "statistic"

        # report and library ask for the statistic by name, so there is
        # nothing to fall back to - the plot is simply not made
        if self.plotting.read_instance.mode in ["report", "library"]:
            msg = (
                "Cannot make {}-{} because a station statistic needs at least 2 "
                "stations. Not making plot."
            ).format(plot_type, station_statistic)
            show_message(self.plotting.read_instance, msg)
            return "skip"

        msg = (
            "The station statistic distribution needs at least 2 selected "
            "stations to be made. Resetting to the concentration distribution."
        ).format(
            station_statistic,
            n_selected_stations,
            "station is" if n_selected_stations == 1 else "stations are",
        )
        show_message(self.plotting.read_instance, msg)

        plot_characteristics["station_statistic"] = "None"
        if hasattr(self.plotting.canvas_instance, "sync_station_statistic_combobox"):
            self.plotting.canvas_instance.sync_station_statistic_combobox(plot_type, "None")

        return "concentration"

    def _station_statistic_label_data(
        self, networkspeci, data_labels, station_statistic
    ):
        """
        Per-data_label arrays of a statistic's own value at each of the
        current selection's stations - the source data behind "Station
        statistic" mode on the distribution and histogram plots, which show
        the spread of a statistic across stations rather than the spread of
        the raw values themselves. Mirrors TaylorPlot.get_data()'s own "perstation"
        computation, just pooled into one distribution per model rather
        than kept as individual points on a diagram.

        A statistic drawn from model_bias_stats (e.g. MB, RMSE, r) already
        compares a model against the observations, so there is no separate
        "observations" version of it - it is left out of the returned dict
        entirely rather than plotted as a meaningless self-comparison.

        Parameters
        ----------
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        data_labels : list
            Data labels to compute the statistic for.
        station_statistic : str
            Name of the statistic (from basic_stats or model_bias_stats).

        Returns
        -------
        dict
            data_label -> 1D array of per-station values (NaNs dropped).
        """

        is_modbias = station_statistic in self.plotting.read_instance.modbias_stats
        observations_label = self.plotting.read_instance.observations_data_label

        label_data = {}
        for data_label in data_labels:
            if is_modbias and data_label == observations_label:
                continue
            if is_modbias:
                arr = calculate_statistic(
                    self.plotting.read_instance,
                    self.plotting.canvas_instance,
                    networkspeci,
                    station_statistic,
                    [observations_label],
                    [data_label],
                    per_station=True,
                )
            else:
                arr = calculate_statistic(
                    self.plotting.read_instance,
                    self.plotting.canvas_instance,
                    networkspeci,
                    station_statistic,
                    [data_label],
                    [],
                    per_station=True,
                )
            if arr.size == 0:
                label_data[data_label] = np.array([], dtype=np.float32)
                continue
            arr = arr[0]
            label_data[data_label] = arr[~np.isnan(arr)]

        return label_data

    def get_station_statistic_values(
        self, networkspeci, cut_data_labels, station_statistic, bias
    ):
        """
        A statistic's own value at each station of the current selection, per
        data label, for a "Station statistic" distribution or histogram (see
        _station_statistic_label_data()), with the observations' values a bias
        plot needs even when they are not drawn.

        Parameters
        ----------
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        cut_data_labels : list
            Data labels to plot (already cut to those valid for networkspeci).
        station_statistic : str
            Name of the statistic (from basic_stats or model_bias_stats).
        bias : bool
            Whether "bias" is active in plot_options.

        Returns
        -------
        tuple
            The values per data label (dict), the data labels to plot that have
            values, and whether it is a bias plot, which a statistic from
            model_bias_stats (e.g. MB, r) never is, as it has no "bias" version
            of its own.
        """

        observations_label = self.plotting.read_instance.observations_data_label

        # a modbias stat (e.g. MB, r) has no "bias" version of its own
        if station_statistic in self.plotting.read_instance.modbias_stats:
            bias = False

        label_data = self._station_statistic_label_data(
            networkspeci, cut_data_labels, station_statistic
        )

        # "bias" needs observations' own values even if not among the labels
        if bias and (observations_label not in label_data):
            label_data.update(
                self._station_statistic_label_data(
                    networkspeci, [observations_label], station_statistic
                )
            )

        cut_data_labels = [dl for dl in cut_data_labels if dl in label_data]

        return label_data, cut_data_labels, bias

    def get_annotation(self, data_labels, plot_characteristics, zstat=None):
        """
        What the hover box of the distribution or the histogram says, the same for every
        engine: what the x axis holds as its title (the statistic of a "distribution-<stat>"
        or "histogram-<stat>" plot or of the "Station statistic", as get_data takes them,
        otherwise the species), then one line per data label, with its display label in its
        colour. Each engine puts the values in and shows it.

        Parameters
        ----------
        data_labels : list
            Data labels shown in the box, in its order.
        plot_characteristics : dict
            Plot characteristics, with the "Station statistic" (station_statistic) and the
            decimals of the values (marker_annotate_rounding), which only the dashboard has,
            so 2 when they are not given.
        zstat : str, optional
            Statistic of a "distribution-<stat>" or "histogram-<stat>" plot, see get_data.

        Returns
        -------
        dict
            "title" (str), "lines" (list of dict with "label" and "colour", a hex code) and
            "rounding" (int).
        """

        read_instance = self.plotting.read_instance

        # the x axis holds the statistic's own values, not the species
        station_statistic = zstat or plot_characteristics.get("station_statistic")
        if station_statistic not in (None, "", "None"):
            stats_dict = {**read_instance.basic_stats, **read_instance.modbias_stats}
            title = stats_dict[station_statistic]["label"]
        else:
            title = read_instance.species[0]

        return {
            "title": title,
            "lines": [
                {
                    "label": Legend.get_display_label(read_instance, data_label),
                    "colour": get_hex_code(read_instance.plotting_params[data_label]["colour"]),
                }
                for data_label in data_labels
            ],
            "rounding": plot_characteristics.get("marker_annotate_rounding", 2),
        }
