""" Data of the histogram """
import numpy as np
import pandas as pd

from ...read_aux import drop_nans
from ...statistics import boxplot_inner_fences
from ...warnings_prv import show_message


class HistogramPlot:
    """Histogram data; the matplotlib histogram class inherits it and draws"""

    def __init__(self, plotting):
        """
        Initialise the HistogramPlot instance.

        Parameters
        ----------
        plotting : object
            The plotting instance (PlottingMatplotlib) that holds this object,
            with the read and canvas instances and the plot element tracking.
        """

        self.plotting = plotting

    def get_data(
        self,
        networkspeci,
        data_labels,
        plot_characteristics,
        plot_options,
        data_range_min=None,
        data_range_max=None,
        n_bins=None,
        zstat=None,
        station_statistic_range=None,
    ):
        """
        Gets the data of the histogram: the bin edges, shared by every data label,
        and each data label's density in them (minus the observations' density for
        a bias plot). The drawing is done by make_histogram in HistogramMatplotlib.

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
        data_range_min : float, optional
            Lower edge of the first bin.
        data_range_max : float, optional
            Upper edge of the last bin.
        n_bins : int, optional
            Number of bins, worked out across every subsection of a report so
            that its pages share one set of bins. Worked out from the data
            being drawn when not given.
        zstat : str, optional
            Statistic parsed from a "histogram-<stat>" plot type (report/library modes), plotting the
            distribution of that statistic's own per-station value rather than of the raw values - see
            plot_characteristics["station_statistic"], which this takes priority over (the dashboard's
            equivalent, set from the "Station statistic" menu control).
        station_statistic_range : tuple of float, optional
            Minimum and maximum of the statistic's own per-station values,
            gathered by a report across its subsections so that their pages
            share one range and one set of bins (see
            get_station_statistic_range() in report.py, which `n_bins` is
            gathered alongside). Worked out from the values being drawn when
            not given.

        Returns
        -------
        tuple or None
            None when the histogram cannot be made. Otherwise (bin_edges, densities,
            bias): the bin edges, a dict of data label -> density in each bin, in the
            order to draw them (None when a bias plot has no valid observations, so
            only the bias line can be drawn), and whether it is a bias plot.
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

        observations_label = self.plotting.read_instance.observations_data_label

        # "Station statistic" plots a statistic's own per-station values
        station_statistic = zstat or plot_characteristics.get("station_statistic")
        station_statistic_active = station_statistic not in (None, "", "None")
        if station_statistic_active:
            station_statistic_action = self.plotting._resolve_station_statistic(
                "histogram", plot_characteristics, station_statistic, networkspeci
            )
            if station_statistic_action == "skip":
                return None
            # too few stations selected for the dashboard, which has been
            # reset to "None" above - fall through to the raw-value histogram
            station_statistic_active = station_statistic_action == "statistic"

        shared_stat_range = False

        if station_statistic_active:
            # a modbias stat (e.g. MB, r) has no "bias" version of its own
            if station_statistic in self.plotting.read_instance.modbias_stats:
                bias = False

            label_data = self.plotting._station_statistic_label_data(
                networkspeci, cut_data_labels, station_statistic
            )

            # "bias" needs observations' own values even if not among the labels
            if bias and (observations_label not in label_data):
                label_data.update(
                    self.plotting._station_statistic_label_data(
                        networkspeci, [observations_label], station_statistic
                    )
                )

            cut_data_labels = [dl for dl in cut_data_labels if dl in label_data]

            # a StdDev or a percentage bias lives on a different scale to the
            # concentrations the range passed for the raw values is measured
            # in, so the statistic's own is taken where a report has gathered
            # one - along with the bin count gathered with it - and both are
            # resolved below from the values drawn where it has not
            if station_statistic_range is not None:
                data_range_min, data_range_max = station_statistic_range
                shared_stat_range = True
            else:
                data_range_min = None
                data_range_max = None
                n_bins = None
        else:
            # set data ranges for bin edges if not set explicitly
            if data_range_min is None:
                data_range_min = self.plotting.canvas_instance.selected_station_data_min[
                    networkspeci
                ]

            if data_range_max is None:
                data_range_max = self.plotting.canvas_instance.selected_station_data_max[
                    networkspeci
                ]

            if data_range_max <= data_range_min:
                msg = "The histogram cannot be created because the data has no range."
                show_message(self.plotting.read_instance, msg)
                return None

            # gather the data of every label first, as the bins are worked out
            # across all of them together - bins that differed per label would put
            # the labels on axes that cannot be read against one another
            label_data = {}
            for data_label in cut_data_labels:
                label_data[data_label] = drop_nans(
                    self.plotting.canvas_instance.selected_station_data[networkspeci]["flat"][
                        valid_data_labels.index(data_label), 0, :
                    ]
                )

            # the observations are needed for a bias plot whether or not they are
            # being drawn themselves
            if bias and observations_label not in label_data:
                if observations_label in valid_data_labels:
                    label_data[observations_label] = drop_nans(
                        self.plotting.canvas_instance.selected_station_data[networkspeci]["flat"][
                            valid_data_labels.index(observations_label), 0, :
                        ]
                    )

        pooled_data = np.concatenate(
            [data for data in label_data.values() if data.size > 0]
            or [np.array([], dtype=np.float32)]
        )
        if pooled_data.size == 0:
            msg = "The histogram cannot be created because there are no valid values."
            show_message(self.plotting.read_instance, msg)
            return None

        if station_statistic_active and (not shared_stat_range):
            data_range_min = float(np.nanmin(pooled_data))
            data_range_max = float(np.nanmax(pooled_data))
            if data_range_max <= data_range_min:
                msg = "The histogram cannot be created because the data has no range."
                show_message(self.plotting.read_instance, msg)
                return None

        # the resolution the species is reported to, used to square the bins up
        # with the values that can actually be reported - see DistributionPlot.get_data(),
        # which floors its bandwidth against the same number. Not meaningful
        # for a statistic's own values, which are not reported at that
        # resolution themselves
        if station_statistic_active:
            min_resolution = None
        else:
            minimum_resolution = self.plotting.read_instance.parameter_dictionary[
                networkspeci.split("|")[1]
            ]["minimum_resolution"]
            min_resolution = None if pd.isnull(minimum_resolution) else minimum_resolution

        # every page of a report drawn over the same data range shares one set
        # of bins, worked out for the first of them: bins that followed each
        # subsection's own data would put every page on its own axis, and the
        # counts on those pages are meant to be read against one another. Keyed
        # by that range, so the summary and per-station pages - which the report
        # deliberately ranges differently - keep their own bins
        shared_bins = getattr(self.plotting.read_instance, "histogram_bin_edges", None)
        if shared_bins is None:
            shared_bins = {}
            self.plotting.read_instance.histogram_bin_edges = shared_bins
        shared_key = (networkspeci, round(data_range_min, 6), round(data_range_max, 6))

        if (self.plotting.read_instance.mode == "report") and (shared_key in shared_bins):
            bin_edges = shared_bins[shared_key]
        else:
            # a report has already settled the range and the count across all
            # of its subsections, so neither is worked out again here
            if (n_bins is None) and (not shared_stat_range):
                # the upper end of the axis is held back to where the data
                # actually is, rather than out at its most extreme value: a
                # species with a long right tail (most of them) would otherwise
                # draw its whole distribution into the leftmost bins with an
                # empty axis stretching away to the right. The cut is the upper
                # inner Tukey fence, the same measure the violin plot uses to
                # bound its distributions, and setting "range" to "full" in the
                # plot characteristics keeps every value on the axis
                #
                # a statistic's own values are held back at both ends
                # instead: the stations that stand apart on one are as often
                # at the bottom as the top (the handful a model correlates
                # poorly with drag an "r" axis down), and left on the axis
                # they squeeze every other station into a few bins and run
                # the bin count up against "max_bins"
                if plot_characteristics.get("range", "tukey") == "tukey":
                    lower_inner_fence, upper_inner_fence = boxplot_inner_fences(
                        pooled_data
                    )
                    if data_range_min < upper_inner_fence < data_range_max:
                        data_range_max = upper_inner_fence
                    if station_statistic_active and (
                        data_range_min < lower_inner_fence < data_range_max
                    ):
                        data_range_min = lower_inner_fence

            bin_edges = self.get_bin_edges(
                pooled_data,
                data_range_min,
                data_range_max,
                plot_characteristics,
                min_resolution=min_resolution,
                n_bins=n_bins,
            )
            shared_bins[shared_key] = bin_edges

        # for a bias plot, the observations are not drawn themselves: the bias
        # is the difference between the model's histogram and the observations',
        # bin by bin, as it is on the distribution plot
        if bias:
            if observations_label in cut_data_labels:
                cut_data_labels.remove(observations_label)

            observations_data = label_data.get(
                observations_label, np.array([], dtype=np.float32)
            )
            if observations_data.size == 0:
                msg = "The histogram bias cannot be calculated because there are no valid observational values."
                show_message(self.plotting.read_instance, msg)
                # no densities, but make_histogram still draws the bias line
                return bin_edges, None, bias
            observations_density, _ = np.histogram(
                observations_data, bins=bin_edges, density=True
            )

        # get the density of each data label
        densities = {}
        for data_label in cut_data_labels:
            data = label_data[data_label]
            if data.size == 0:
                msg = "The histogram will not include {} as it has no valid values.".format(
                    data_label
                )
                show_message(self.plotting.read_instance, msg)
                continue

            # one value has no spread across stations to show, as it does not
            # on the distribution (see _get_station_statistic_data())
            if station_statistic_active and (data.size == 1):
                msg = (
                    "The histogram cannot be made for {} because only one station "
                    "has a valid {} value in the current selection."
                ).format(data_label, station_statistic)
                show_message(self.plotting.read_instance, msg)
                continue

            density, _ = np.histogram(data, bins=bin_edges, density=True)
            if bias:
                density = density - observations_density
            densities[data_label] = density

        return bin_edges, densities, bias

    def get_bin_edges(
        self,
        data,
        data_range_min,
        data_range_max,
        plot_characteristics,
        min_resolution=None,
        n_bins=None,
    ):
        """
        Work out the bin edges to draw a histogram with, shared by every data
        label so that the observations and each model can be read against one
        another.

        The number of bins is worked out from the data rather than fixed, as a
        count that suits one species suits another badly: the spread of a
        species, its reporting resolution and how much data is loaded all move
        it. Taken as the larger of the Freedman-Diaconis and Sturges rules
        (numpy's "auto"), which is driven by the interquartile range and so is
        not thrown by the long right tail concentrations tend to have, while
        keeping enough bins to see the shape of a short record. The count is
        held between "min_bins" and "max_bins" so that the plot stays readable
        in a dashboard panel, and setting "bins" to a number in the plot
        characteristics overrides the lot.

        A count worked out that way is then squared up with the resolution the
        species is reported to. Measurements arrive rounded to that resolution,
        so a bin width that is not a whole number of those steps catches two
        reportable values in some bins and one in others, combing the plot with
        regular notches that say nothing about the data (the same rounding the
        distribution plot floors its bandwidth against). The width is taken to
        the nearest whole number of steps and the edges offset by half a step,
        leaving the reported values at bin centres. A count asked for by hand is
        used as it stands instead, as squaring up can only land on a handful of
        counts and would leave the dashboard's bin slider stuck between them.

        Parameters
        ----------
        data : np.ndarray
            All of the data being plotted, pooled across data labels
        data_range_min : float
            Lower edge of the first bin
        data_range_max : float
            Upper edge of the last bin
        plot_characteristics : dict
            Plot characteristics
        min_resolution : float, optional
            Resolution the species is reported to
        n_bins : int, optional
            Number of bins to use, in place of working one out

        Returns
        -------
        np.ndarray
            Bin edges
        """

        # a count set by hand (the dashboard's bin slider, or "bins" in the
        # plot characteristics) is taken as asked for, skipping the squaring up
        # below. That can only land on the counts a whole number of reporting
        # steps allows - a handful across the whole range - so applying it to
        # the slider snapped most counts back to the one before and left the
        # slider unable to move. A count worked out from the data (including a
        # report's shared one, passed in as n_bins) is squared up as ever
        manual_bins = isinstance(plot_characteristics.get("bins"), int)

        if n_bins is None:
            n_bins = plot_characteristics.get("bins", "auto")

        if not isinstance(n_bins, int):
            n_bins = (
                len(
                    np.histogram_bin_edges(
                        data, bins=n_bins, range=(data_range_min, data_range_max)
                    )
                )
                - 1
            )

        min_bins = plot_characteristics["min_bins"]
        max_bins = plot_characteristics["max_bins"]
        n_bins = int(np.clip(n_bins, min_bins, max_bins))

        # nothing to square up against for a species with no reported
        # resolution, so the range is simply divided into the bins asked for
        if (min_resolution is None) or (min_resolution <= 0):
            return np.linspace(data_range_min, data_range_max, n_bins + 1)

        start = data_range_min - (min_resolution / 2.0)
        span = (data_range_max + (min_resolution / 2.0)) - start

        # a count asked for by hand keeps the count, and takes the widest whole
        # number of reporting steps that still covers the data - which at the
        # count the automatic rule arrived at gives exactly the bins below, so
        # that taking manual control of a histogram leaves it as it was drawn
        if manual_bins:
            steps = max(1, int(np.round((span / n_bins) / min_resolution)))
            bin_width = steps * min_resolution
            # too narrow to reach the end of the data (a count far finer than
            # the reporting resolution), so an even split is all that is left
            if (start + (n_bins * bin_width)) < data_range_max:
                bin_width = span / n_bins
            return start + (np.arange(n_bins + 1) * bin_width)

        # widen the bins to a whole number of reporting steps, then take
        # whatever count that leaves - and keep widening if it leaves more
        # bins than the plot can show
        steps = max(1, int(np.round(((data_range_max - data_range_min) / n_bins) / min_resolution)))
        n_bins = int(np.ceil(span / (steps * min_resolution)))
        while (n_bins > max_bins) and (steps < span / min_resolution):
            steps += 1
            n_bins = int(np.ceil(span / (steps * min_resolution)))

        # too few bins to see anything, so the reporting resolution is finer
        # than this plot needs and an even split reads better
        if n_bins < min_bins:
            return np.linspace(data_range_min, data_range_max, min_bins + 1)

        return start + (np.arange(n_bins + 1) * (steps * min_resolution))
