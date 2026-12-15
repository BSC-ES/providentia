""" Data of the distribution plot, shared by both engines and by the periodic-violin plot """
import numpy as np
import pandas as pd
from scipy.signal import convolve
from scipy.signal.windows import gaussian
from scipy.sparse import coo_matrix

from ...dashboard.components.legend import Legend
from ...read_aux import drop_nans
from ...statistics import boxplot_inner_fences, group_periodic
from ...warnings_prv import show_message
from ..plot_aux import get_hex_code


class DistributionPlot:
    """Distribution data; each engine's distribution class inherits it and draws"""

    def __init__(self, plotting):
        """
        Initialise the DistributionPlot instance.

        Parameters
        ----------
        plotting : object
            The plotting instance (PlottingMatplotlib or PlottingPlotly) that holds this object,
            with the read and canvas instances, the plot element tracking and the station
            statistic helpers.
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
        violin_resolution=None,
        zstat=None,
        station_statistic_range=None,
    ):
        """
        Computes probability density functions using Fast Fourier Transform-based Kernel Density Estimation.
        The drawing is done by make_distribution in each engine's distribution class (DistributionMatplotlib, DistributionPlotly).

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
            Minimum data range of distribution plot grid.
        data_range_max : float, optional
            Maximum data range of distribution plot grid.
        violin_resolution : int, optional
            If are calculating distribution for violin plot, this is set to temporal resolution of groupings.
        zstat : str, optional
            Statistic parsed from a "distribution-<stat>" plot type (report/library modes), plotting the
            distribution of that statistic's own per-station value rather than of the raw values - see
            plot_characteristics["station_statistic"], which this takes priority over (the dashboard's
            equivalent, set from the "Station statistic" menu control).
        station_statistic_range : tuple of float, optional
            Minimum and maximum of the statistic's own per-station values,
            gathered by a report across its subsections so that their pages
            share one range (see get_station_statistic_range() in report.py).
            Worked out from the values being drawn when not given.

        Returns
        -------
        Without violin_resolution, None if the plot is not made, otherwise:
        x_grid : np.ndarray
            The grid of x-values the PDFs are calculated on.
        PDFs_sampled : dict
            The sampled PDF per data label (model minus observations if bias), empty if none could be calculated.
        bias : bool
            Indicates if the PDFs are biases, so a bias line is drawn.

        With violin_resolution:
        period_x_grid : list
            The grid of x-values used for periodic distribution calculations.
        PDFs_sampled : np.ndarray
            The sampled PDF values for each data label and period.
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

        # "Station statistic" plots a statistic's own per-station values -
        # not offered alongside periodic-violin
        station_statistic = zstat or plot_characteristics.get("station_statistic")
        if (station_statistic not in (None, "", "None")) and (
            violin_resolution is None
        ):
            station_statistic_action = self.plotting._resolve_station_statistic(
                "distribution", plot_characteristics, station_statistic, networkspeci
            )
            if station_statistic_action == "skip":
                return None
            if station_statistic_action == "statistic":
                return self._get_station_statistic_data(
                    networkspeci,
                    cut_data_labels,
                    plot_characteristics,
                    bias,
                    station_statistic,
                    # the statistic's own range, not the one passed for the raw
                    # values below, which is on another scale
                    data_range_min=(
                        station_statistic_range[0] if station_statistic_range else None
                    ),
                    data_range_max=(
                        station_statistic_range[1] if station_statistic_range else None
                    ),
                )
            # too few stations selected for the dashboard, which has been
            # reset to "None" above - fall through to the raw-value
            # distribution below

        # set data ranges for distribution plot grid if not set explicitly
        if data_range_min is None:
            data_range_min = self.plotting.canvas_instance.selected_station_data_min[
                networkspeci
            ]

        if data_range_max is None:
            data_range_max = self.plotting.canvas_instance.selected_station_data_max[
                networkspeci
            ]

        # look up the species' instrument reporting resolution once, used to
        # size the KDE grid and to floor the KDE bandwidth so it can never
        # smooth less than that resolution (see kde_fft()'s min_bandwidth -
        # below it, rounded observations produce ringing on the curve)
        minimum_resolution = self.plotting.read_instance.parameter_dictionary[
            networkspeci.split("|")[1]
        ]["minimum_resolution"]
        min_bandwidth = None if pd.isnull(minimum_resolution) else minimum_resolution

        # set xgrid for calculating distribution
        # if calculating for period n_samples is set to pdf_min_samples
        # otherwise it is inferred from data (if above minimum value)
        if violin_resolution is not None:
            n_samples = plot_characteristics["pdf_min_samples"]
        else:
            minmax_diff = data_range_max - data_range_min
            if min_bandwidth is None:
                n_samples = plot_characteristics["pdf_min_samples"]
            else:
                n_samples = int(
                    np.around(minmax_diff / (min_bandwidth / 100.0), 0)
                )
                if n_samples < plot_characteristics["pdf_min_samples"]:
                    n_samples = plot_characteristics["pdf_min_samples"]

        # round n_samples to next next power of 2 (for fft optimisation)
        n_samples = 2 ** np.ceil(np.log2(n_samples))
        # set x_grid
        x_grid = np.linspace(data_range_min, data_range_max, int(n_samples))

        # remove observations from cut_data_labels if bias plot
        if bias:
            if self.plotting.read_instance.observations_data_label in cut_data_labels:
                cut_data_labels.remove(self.plotting.read_instance.observations_data_label)

        # setup PDFs to return, an array if violin plot
        if violin_resolution is None:
            PDFs_sampled = {}
        else:
            PDFs_sampled = np.full(
                (
                    len(cut_data_labels),
                    len(self.plotting.canvas_instance.periodic_xticks[violin_resolution]),
                    int(n_samples),
                ),
                np.nan,
                dtype=np.float32,
            )

        # iterate through data labels
        for data_label_ii, data_label in enumerate(cut_data_labels):
            PDF_sampled_calculated = False

            # setup bias plot
            if bias:
                # calculate obs PDF on first pass
                if data_label_ii == 0:
                    kde_data_obs = drop_nans(
                        self.plotting.canvas_instance.selected_station_data[networkspeci][
                            "flat"
                        ][
                            valid_data_labels.index(
                                self.plotting.read_instance.observations_data_label
                            ),
                            0,
                            :,
                        ]
                    )

                    # filter out data outside data range bounds
                    # kde_data_obs = kde_data_obs[(kde_data_obs > data_range_min) & (kde_data_obs < data_range_max)]

                    # check if all values are equal in the dataframe
                    # (the bias line is still drawn)
                    if kde_data_obs.size == 0:
                        msg = "The distribution kernel density cannot be calculated because there are no valid observational values."
                        show_message(self.plotting.read_instance, msg)
                        return x_grid, PDFs_sampled, bias
                    elif np.all(kde_data_obs == kde_data_obs[0]):
                        msg = "The distribution kernel density cannot be calculated because all observational values are equal."
                        show_message(self.plotting.read_instance, msg)
                        return x_grid, PDFs_sampled, bias
                    else:
                        PDF_obs_sampled = self.kde_fft(
                            kde_data_obs, xgrid=x_grid, min_bandwidth=min_bandwidth
                        )

                        if isinstance(PDF_obs_sampled, str):
                            msg = PDF_obs_sampled
                            msg += f"The distribution plot will be created and not include data for this label ({data_label}). "
                            show_message(self.plotting.read_instance, msg)
                            continue

                # calculate model PDF
                kde_data_model = drop_nans(
                    self.plotting.canvas_instance.selected_station_data[networkspeci]["flat"][
                        valid_data_labels.index(data_label), 0, :
                    ]
                )

                # filter out data outside data range bounds
                # kde_data_model = kde_data_model[(kde_data_model > data_range_min) & (kde_data_model < data_range_max)]

                # check if all values are equal in the dataframe
                if kde_data_model.size == 0:
                    msg = "The distribution kernel density cannot be calculated because there are no valid values for {} model.".format(
                        data_label
                    )
                    show_message(self.plotting.read_instance, msg)
                    continue
                elif np.all(kde_data_model == kde_data_model[0]):
                    msg = "The distribution kernel density cannot be calculated because all values for {} model are equal.".format(
                        data_label
                    )
                    show_message(self.plotting.read_instance, msg)
                    continue
                # calculate PDF
                PDF_model_sampled = self.kde_fft(
                    kde_data_model, xgrid=x_grid, min_bandwidth=min_bandwidth
                )
                if isinstance(PDF_model_sampled, str):
                    msg = PDF_model_sampled
                    msg += f"The distribution plot will be created and not include data for this label ({data_label}). "
                    show_message(self.plotting.read_instance, msg)
                    continue

                # calculate difference
                PDF_sampled = PDF_model_sampled - PDF_obs_sampled
                PDF_sampled_calculated = True

            # setup standard plot
            else:
                # if first data label and calculating distributions for violin plot,
                # calculate the x_grid / data ranges per period
                # use min for min data range and upper inner Tukey fence for max data range
                if (violin_resolution is not None) & (data_label_ii == 0):
                    period_data_range_min = []
                    period_data_range_max = []
                    period_x_grid = []

                    # get grouped data per period
                    grouped_data = group_periodic(
                        self.plotting.read_instance,
                        self.plotting.canvas_instance,
                        networkspeci,
                        violin_resolution,
                        False,
                        self.plotting.read_instance.statistic_mode,
                        "",
                        self.plotting.canvas_instance.selected_station_data[networkspeci][
                            "per_station"
                        ],
                    )

                    # iterate through periods
                    for group in grouped_data:
                        lower_inner_fence, upper_inner_fence = boxplot_inner_fences(
                            group
                        )
                        min_data = np.nanmin(group)
                        period_data_range_min.append(min_data)
                        period_data_range_max.append(upper_inner_fence)
                        period_x_grid.append(
                            np.linspace(min_data, upper_inner_fence, int(n_samples))
                        )

                # get data (flattened and drop NaNs)
                if violin_resolution is not None:
                    kde_data_grouped = [
                        drop_nans(group[valid_data_labels.index(data_label)].flatten())
                        for group in grouped_data
                    ]
                else:
                    kde_data_grouped = [
                        drop_nans(
                            self.plotting.canvas_instance.selected_station_data[networkspeci][
                                "flat"
                            ][valid_data_labels.index(data_label), 0, :]
                        )
                    ]

                # iterate through kde data groups
                for period_ii, kde_data in enumerate(kde_data_grouped):
                    # get relevant data ranges / x_grid, for violin period distribution calculation
                    if violin_resolution is not None:
                        data_range_min = period_data_range_min[period_ii]
                        data_range_max = period_data_range_max[period_ii]
                        x_grid = period_x_grid[period_ii]

                    # filter out data outside data range bounds
                    # kde_data = kde_data[(kde_data > data_range_min) & (kde_data < data_range_max)]

                    # check if all values are equal in the dataframe
                    if kde_data.size == 0:
                        if violin_resolution is None:
                            msg = "The distribution kernel density cannot be calculated because there are no valid values for {}.".format(
                                data_label
                            )
                            show_message(self.plotting.read_instance, msg)
                        continue
                    elif np.all(kde_data == kde_data[0]):
                        if violin_resolution is None:
                            msg = "The distribution kernel density cannot be calculated because all {} values are equal.".format(
                                data_label
                            )
                            show_message(self.plotting.read_instance, msg)
                        continue
                    else:
                        PDF_sampled = self.kde_fft(
                            kde_data, xgrid=x_grid, min_bandwidth=min_bandwidth
                        )
                        if isinstance(PDF_sampled, str):
                            msg = PDF_sampled
                            msg += f"The distribution plot will be created and not include data for this label ({data_label}). "
                            show_message(self.plotting.read_instance, msg)
                            continue

                        # save PDF for violin plot
                        if violin_resolution is not None:
                            PDFs_sampled[data_label_ii, period_ii, :] = PDF_sampled
                        else:
                            PDF_sampled_calculated = True

            # save PDF (if not making PDF for violin plot)
            if PDF_sampled_calculated:
                PDFs_sampled[data_label] = PDF_sampled

        # if have made PDFs for violin plot then return it
        if violin_resolution is not None:
            return period_x_grid, PDFs_sampled

        return x_grid, PDFs_sampled, bias

    @staticmethod
    def kde_fft(
        xin,
        gridsize=1024,
        extents=None,
        weights=None,
        adjust=1.0,
        bw="scott",
        xgrid=None,
        min_bandwidth=None,
    ):
        """
        A fft-based Gaussian kernel density estimate (KDE)
        for computing the KDE on a regular grid

        Note that this is a different use case than scipy's original
        scipy.stats.kde.gaussian_kde

        Parameters
        ----------
        xin : ndarray, shape (n,)
            1D array of data samples.
        gridsize : int, optional
            Size of the output grid (default is 1024).
        extents : tuple of float, optional
            Tuple of (xmin, xmax) specifying the range of the output grid.
            Defaults to the extent of the input data.
        weights : ndarray, shape (n,), optional
            Weights for each sample. If None, all samples are weighted equally.
        adjust : float, optional
            Adjustment factor for bandwidth. Bandwidth becomes `bw * adjust`.
        bw : {'scott', 'silverman'}, optional
            Method used to calculate bandwidth (default is 'scott').
        xgrid : ndarray, shape (n,), optional
            If provided, this grid will be used for KDE evaluation. Overrides `gridsize` and `extents`.
        min_bandwidth : float, optional
            Floor for the kernel's standard deviation, in the same units as xin
            (e.g. a species' instrument reporting resolution). Below it, the KDE
            reproduces the comb of rounded observations rather than smoothing
            over it, seen as ringing on the curve. None leaves the automatic
            bandwidth unmodified

        Returns
        -------
        grid_points : ndarray, shape (gridsize,)
            Grid points where the KDE is evaluated. Returned only if `xgrid` is None.
        kde : ndarray, shape (gridsize,)
            KDE evaluated at `grid_points` or `xgrid`.
        """
        # variable check
        x = np.squeeze(np.asarray(xin))

        # default extents are the extent of the data
        if xgrid is not None:
            xmin, xmax = xgrid.min(), xgrid.max()
            x = x[(x <= xmax) & (x >= xmin)]
        elif extents is None:
            xmin, xmax = x.min(), x.max()
        else:
            xmin, xmax = map(float, extents)
            x = x[(x <= xmax) & (x >= xmin)]

        n = x.size

        # apply weights
        if weights is None:
            # Default: Weight all points equally
            weights = np.ones(n)
        else:
            weights = np.squeeze(np.asarray(weights))
            if weights.size != x.size:
                error = "Input weights must be an array of the same size as xin. "
                return error

        # make grid and discretize the data and round it to the next power of 2
        # to optimize with the fft usage
        # ensure minimum gridsize of 1024 points
        if xgrid is None:
            if gridsize is None:
                gridsize = np.max((len(x), 1024.0))
            gridsize = 2 ** np.ceil(np.log2(gridsize))  # round to next power of 2
            nx = int(gridsize)
        else:
            nx = len(xgrid)

        # make the sparse histogram
        dx = (xmax - xmin) / (nx - 1)

        # basically, this is just doing what np.digitize does with one less copy
        xyi = x - xmin
        xyi /= dx
        xyi = np.floor(xyi, xyi)
        xyi = np.vstack((xyi, np.zeros(n, dtype=int)))

        # next, make a histogram of x
        # exploit a sparse coo_matrix avoiding np.histogram due to excessive
        # memory usage with many points
        try:
            grid = coo_matrix((weights, xyi), shape=(nx, 1)).toarray()
        except ValueError:
            error = "Too many zeros. "
            return error

        # Kernel Preliminary Calculations
        std_x = np.std(xyi[0])

        # Scaling factor for bandwidth
        if bw == "scott":
            bw_factor = (n ** (-1.0 / 5.0)) * adjust
        elif bw == "silverman":
            bw_factor = ((n * 3 / 4.0) ** (-1.0 / 5)) * adjust

        # kernel standard deviation, in grid cells
        kernel_std = bw_factor * std_x

        # floor the kernel width at min_bandwidth, converted from data units to
        # grid cells - a large enough sample count otherwise shrinks the automatic
        # bandwidth below the data's own reporting resolution
        if min_bandwidth is not None and min_bandwidth > 0:
            kernel_std = max(kernel_std, min_bandwidth / dx)

        # make the gaussian kernel
        # first, determine the bandwidth using defined bandwidth estimator rule
        kern_nx = int(np.round(kernel_std * 2 * np.pi))

        # If bandwidth is 0, skip plot for current data label
        if kern_nx == 0:
            error = "The kernel bandwidth is 0.  "
            error += "To change the bandwith, we recommend increasing the number of "
            error += "pdf_min_samples in the plot characteristics settings files. "
            return error

        # Then evaluate the gaussian function on the kernel grid
        kernel = np.reshape(gaussian(kern_nx, kernel_std), (kern_nx, 1))

        # convolve the histogram with the gaussian kernel
        # use symmetric padding to correct for data boundaries in the kde
        npad = np.min((nx, 2 * kern_nx))
        grid = np.vstack([grid[npad:0:-1], grid, grid[nx : nx - npad : -1]])
        grid = convolve(grid, kernel, mode="same")[npad : npad + nx]

        # normalization factor to divide result by so that units are in the same
        # units as scipy.stats.kde.gaussian_kde's output. Uses kernel_std (the
        # actual, possibly min_bandwidth-floored kernel width) rather than
        # bw_factor * std_x directly, so normalization stays consistent with
        # whichever kernel was actually used above.
        norm_factor = 2 * np.pi * kernel_std**2
        norm_factor = n * dx * np.sqrt(norm_factor)

        # normalize the result
        grid /= norm_factor

        # return grid points and estimated densities
        if xgrid is None:
            return np.linspace(xmin, xmax, nx), np.squeeze(grid)
        else:
            return np.squeeze(grid)

    def _get_station_statistic_data(
        self,
        networkspeci,
        cut_data_labels,
        plot_characteristics,
        bias,
        station_statistic,
        data_range_min=None,
        data_range_max=None,
    ):
        """
        "Station statistic" mode for get_data() - gets the KDE of
        a statistic's own per-station value across the current selection,
        one curve per data label, in place of the KDE of the raw values
        (see _station_statistic_label_data()).

        Parameters
        ----------
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        cut_data_labels : list
            Data labels to plot (already cut to those valid for networkspeci).
        plot_characteristics : dict
            Plot characteristics.
        bias : bool
            Whether "bias" is active in plot_options - ignored for a
            model-vs-observations statistic (see
            _station_statistic_label_data()).
        station_statistic : str
            Name of the statistic (from basic_stats or model_bias_stats).
        data_range_min, data_range_max : float, optional
            Range to calculate the distribution over, given by a report so
            that its subsections share one (see get_station_statistic_range()
            in report.py). Taken from the statistic's own values when not given.

        Returns
        -------
        tuple or None
            (x_grid, PDFs per data label, bias), as get_data(),
            or None if the distribution cannot be calculated.
        """

        observations_label = self.plotting.read_instance.observations_data_label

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

        pooled_data = np.concatenate(
            [data for data in label_data.values() if data.size > 0]
            or [np.array([], dtype=np.float32)]
        )
        if pooled_data.size == 0:
            msg = "The distribution kernel density cannot be calculated because there are no valid values."
            show_message(self.plotting.read_instance, msg)
            return None

        if (data_range_min is None) or (data_range_max is None):
            data_range_min = float(np.nanmin(pooled_data))
            data_range_max = float(np.nanmax(pooled_data))
        if data_range_max == data_range_min:
            if pooled_data.size == 1:
                msg = (
                    "The distribution kernel density cannot be calculated because only one "
                    "station has a valid {} value in the current selection."
                ).format(station_statistic)
            else:
                msg = "The distribution kernel density cannot be calculated because all values are equal."
            show_message(self.plotting.read_instance, msg)
            return None

        # pad the grid so a model's kernel near the pooled min/max isn't clipped
        pad = 0.05 * (data_range_max - data_range_min)
        data_range_min -= pad
        data_range_max += pad

        # no natural reporting resolution to size the grid against for a
        # statistic's own values (unlike the raw data - see get_data()),
        # so the minimum sample count is used as it stands
        n_samples = plot_characteristics["pdf_min_samples"]
        n_samples = 2 ** np.ceil(np.log2(n_samples))
        x_grid = np.linspace(data_range_min, data_range_max, int(n_samples))

        PDFs_sampled = {}

        if bias:
            obs_data = label_data.get(
                observations_label, np.array([], dtype=np.float32)
            )
            if (obs_data.size == 0) or np.all(obs_data == obs_data[0]):
                msg = "The distribution kernel density bias cannot be calculated because there are no valid observational values."
                show_message(self.plotting.read_instance, msg)
                # the bias line is still drawn
                return x_grid, PDFs_sampled, bias
            PDF_obs_sampled = self.kde_fft(obs_data, xgrid=x_grid)
            if isinstance(PDF_obs_sampled, str):
                show_message(self.plotting.read_instance, PDF_obs_sampled)
                return x_grid, PDFs_sampled, bias
            if observations_label in cut_data_labels:
                cut_data_labels = [
                    dl for dl in cut_data_labels if dl != observations_label
                ]

        for data_label in cut_data_labels:
            kde_data = label_data[data_label]
            if kde_data.size == 0:
                msg = "The distribution plot will not include {} as it has no valid values.".format(
                    data_label
                )
                show_message(self.plotting.read_instance, msg)
                continue
            if np.all(kde_data == kde_data[0]):
                if kde_data.size == 1:
                    msg = (
                        "The distribution kernel density cannot be calculated for {} because "
                        "only one station has a valid {} value in the current "
                        "selection."
                    ).format(data_label, station_statistic)
                else:
                    msg = "The distribution kernel density cannot be calculated because all {} values are equal.".format(
                        data_label
                    )
                show_message(self.plotting.read_instance, msg)
                continue

            PDF_sampled = self.kde_fft(kde_data, xgrid=x_grid)
            if isinstance(PDF_sampled, str):
                show_message(self.plotting.read_instance, PDF_sampled)
                continue

            if bias:
                PDF_sampled = PDF_sampled - PDF_obs_sampled

            PDFs_sampled[data_label] = PDF_sampled

        return x_grid, PDFs_sampled, bias

    def get_annotation(self, data_labels, plot_characteristics, zstat=None):
        """
        What the hover box of the distribution says, the same for every engine: what the x
        axis holds as its title (the statistic of a "distribution-<stat>" plot or of the
        "Station statistic", as get_data takes them, otherwise the species), then one line
        per data label, with its display label in its colour. Each engine puts the values in
        and shows it.

        Parameters
        ----------
        data_labels : list
            Data labels shown in the box, in its order.
        plot_characteristics : dict
            Plot characteristics, with the "Station statistic" (station_statistic) and the
            decimals of the values (marker_annotate_rounding), which only the dashboard has,
            so 2 when they are not given.
        zstat : str, optional
            Statistic of a "distribution-<stat>" plot, see get_data.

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
