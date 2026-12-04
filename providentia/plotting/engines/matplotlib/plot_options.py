""" Functions for applying plot options (annotate, log, etc.) to matplotlib axes """

import copy

from matplotlib.offsetbox import AnchoredOffsetbox, TextArea, VPacker
import numpy as np

from ....statistics import calculate_statistic, get_z_statistic_info, exceedance_lim
from ....warnings_prv import show_message
from ....dashboard.components.legend import Legend
from ...plot_aux import create_statistical_timeseries


def format_plot_options(
    read_instance,
    canvas_instance,
    relevant_axs,
    relevant_data_labels,
    networkspeci,
    base_plot_type,
    plot_type,
    plot_options,
    map_extent=False,
    chunk_stat=None,
    chunk_resolution=None,
):
    """
    Function that handles formatting of a plot axis,
    based on given plot options.

    Parameters
    ----------
    read_instance : object
        Instance of class Dashboard or Report containing data and configuration.
    canvas_instance : object
        Instance of class Canvas or Report providing plot characteristics and layout.
    relevant_axs : list, dict or object
        Axes to apply formatting to. Can be a single axis, a list of axes,
        or a dictionary of sub-axes for periodic plots.
    relevant_data_labels : list
        Data labels corresponding to plotted data for each axis.
    networkspeci : str
        Current networkspeci identifier.
    base_plot_type : str
        Base plot type without statistical information.
    plot_type : str
        Specific plot type with optional statistical information.
    plot_options : list
        List of plot options to apply, such as 'logx', 'logy', 'domain', 'annotate',
        'regression', 'smooth', 'threshold'.
    map_extent : list, optional
        Spatial bounds for map plots [lon_min, lon_max, lat_min, lat_max].
    chunk_stat : str, optional
        Chunk statistic to use for smoothing or other statistical plot enhancements.
    chunk_resolution : str, optional
        Chunk resolution (e.g., 'day', 'month') for statistical calculations.
    """

    # transform axis dict or str to list
    if not isinstance(relevant_axs, list):
        # if changes only apply to one axis, put it in list
        if not isinstance(relevant_axs, dict):
            relevant_axs = [relevant_axs]
        # transform dictionaries into lists
        else:
            relevant_axs = [
                relevant_axs[relevant_temporal_resolution]
                for relevant_temporal_resolution in read_instance.periodic_relevant_temporal_resolutions
            ]
            relevant_data_labels = copy.deepcopy(relevant_data_labels) * len(
                read_instance.periodic_relevant_temporal_resolutions
            )

    # get zstat info (if any)
    (
        zstat,
        base_zstat,
        z_statistic_type,
        z_statistic_sign,
        z_statistic_period,
    ) = get_z_statistic_info(plot_type=plot_type)

    for relevant_ax_ii, relevant_ax in enumerate(relevant_axs):
        # log axes?
        if "logx" in plot_options:
            log_valid = log_validity(relevant_ax, "logx")
            if log_valid:
                log_axes(
                    relevant_ax, "logx", canvas_instance.plot_characteristics[plot_type]
                )
            else:
                msg = "It is not possible to log the x-axis "
                msg += "in {0} with negative values.".format(plot_type)
                show_message(read_instance, msg)

        if "logy" in plot_options:
            log_valid = log_validity(relevant_ax, "logy")
            if log_valid:
                log_axes(
                    relevant_ax, "logy", canvas_instance.plot_characteristics[plot_type]
                )
            else:
                msg = "It is not possible to log the y-axis "
                msg += "in {0} with negative values.".format(plot_type)
                show_message(read_instance, msg)

        # domain
        if "domain" in plot_options:
            if len(read_instance.data_labels) == 1:
                if (
                    read_instance.data_labels[0]
                    == read_instance.observations_data_label
                ):
                    msg = "'domain' plot option cannot be made as have no models."
                    show_message(read_instance, msg)
                    return
            model_domain(
                canvas_instance,
                relevant_ax,
                relevant_data_labels[relevant_ax_ii],
                map_extent,
            )

        # annotation
        if "annotate" in plot_options:
            if base_plot_type not in ["heatmap"]:
                annotation(
                    read_instance,
                    canvas_instance,
                    relevant_ax,
                    networkspeci,
                    relevant_data_labels[relevant_ax_ii],
                    base_plot_type,
                    canvas_instance.plot_characteristics[plot_type],
                    plot_options,
                    plot_z_statistic_sign=z_statistic_sign,
                )
                # annotate on first axis
                if base_plot_type in ["periodic", "periodic-violin"]:
                    break

        # regression line
        if "regression" in plot_options:
            linear_regression(
                read_instance,
                canvas_instance,
                relevant_ax,
                networkspeci,
                relevant_data_labels[relevant_ax_ii],
                base_plot_type,
                canvas_instance.plot_characteristics[plot_type],
                plot_options,
            )

        # smooth line
        if "smooth" in plot_options:
            smooth(
                read_instance,
                canvas_instance,
                relevant_ax,
                networkspeci,
                relevant_data_labels[relevant_ax_ii],
                base_plot_type,
                canvas_instance.plot_characteristics[plot_type],
                plot_options,
                chunk_stat,
                chunk_resolution,
            )

        # threshold line
        if "threshold" in plot_options:
            threshold(
                read_instance,
                canvas_instance,
                relevant_ax,
                networkspeci,
                base_plot_type,
                canvas_instance.plot_characteristics[plot_type],
            )


def get_no_margin_lim(ax, lim):
    """
    Get true limits of a plot area without including axis margins.

    Parameters
    ----------
    ax : object
        Matplotlib axis object to get limits from.
    lim : str
        'xlim' or 'ylim' specifying which axis to compute.

    Returns
    -------
    lower_lim : float
        Lower limit of the axis without margin.
    upper_lim : float
        Upper limit of the axis without margin.
    """

    # xlim
    if lim == "xlim":
        xlim = ax.get_xlim()
        xwidth = xlim[1] - xlim[0]
        lower_lim = xlim[0] + (0.5 * ax.margins()[0]) / (0.5 + ax.margins()[0]) * xwidth
        upper_lim = xlim[1] - (0.5 * ax.margins()[0]) / (0.5 + ax.margins()[0]) * xwidth

    # ylim
    if lim == "ylim":
        ylim = ax.get_ylim()
        ywidth = ylim[1] - ylim[0]
        lower_lim = ylim[0] + (0.5 * ax.margins()[1]) / (0.5 + ax.margins()[1]) * ywidth
        upper_lim = ylim[1] - (0.5 * ax.margins()[1]) / (0.5 + ax.margins()[1]) * ywidth

    return lower_lim, upper_lim


def get_data_lims(ax, lim, plot_options):
    """
    Get x or y limits of a plot axis based on the data actually plotted.

    Parameters
    ----------
    ax : object
        Matplotlib axis object.
    lim : str
        'xlim' or 'ylim' specifying which axis to get limits for.
    plot_options : list
        Options for the plot.

    Returns
    -------
    lower_lim : float
        Minimum value along the axis.
    upper_lim : float
        Maximum value along the axis.
    """

    # get min and max values for axis
    lines = []
    for i, line in enumerate(ax.lines):
        if lim == "xlim":
            line_data = line.get_xdata()
        elif lim == "ylim":
            line_data = line.get_ydata()
        if (list(line_data) == [0, 1]) or (
            list(line_data) == [0, 0.5] or (list(line_data) == [[1.0], [1.0]])
        ):
            continue
        lines.extend(line_data)

    # if log of an axis is active, remove values <= 0 to ensure limits are obtained correctly
    if (("logx" in plot_options) and (lim == "xlim")) or (
        ("logy" in plot_options) and (lim == "ylim")
    ):
        lines = np.array(lines)
        above_zero = lines > 0
        lines = lines[above_zero]

    # get min/max across line artists
    if len(lines) == 0:
        return np.nan, np.nan
    else:
        lower_lim = np.nanmin(lines)
        upper_lim = np.nanmax(lines)
        return lower_lim, upper_lim


def log_validity(ax, log_ax):
    """
    Determine if a log scale is valid for the given axis
    (i.e., no data ≤ 0 on that axis).

    Parameters
    ----------
    ax : object
        Matplotlib axis object.
    log_ax : str
        'logx' or 'logy', specifying which axis to check.

    Returns
    -------
    bool
        True if log scale is valid, False otherwise.
    """

    if log_ax == "logx":
        lower_lim, _ = get_data_lims(ax, "xlim", ["logx"])
    elif log_ax == "logy":
        lower_lim, _ = get_data_lims(ax, "ylim", ["logy"])

    if lower_lim < 0:
        validity = False
    else:
        validity = True

    return validity


def log_axes(relevant_axis, log_ax, plot_characteristics, undo=False):
    """
    Log or un-log a plot axis.

    Parameters
    ----------
    relevant_axis : object
        Axis to apply the log scale on.
    log_ax : str
        Which axis to log. Options are 'logx' or 'logy'.
    plot_characteristics : dict
        Plot characteristics.
    undo : bool, optional
        If True, sets the axis scale back to linear. Default is False.
    """

    axis_scale = "linear" if undo else "log"
    if log_ax == "logx":
        relevant_axis.set_xscale(axis_scale)
    if log_ax == "logy":
        relevant_axis.set_yscale(axis_scale)


def linear_regression(
    read_instance,
    canvas_instance,
    relevant_axis,
    networkspeci,
    data_labels,
    base_plot_type,
    plot_characteristics,
    plot_options,
):
    """
    Add linear regression to plot.

    Parameters
    ----------
    read_instance : object
        Instance of class Dashboard or Report.
    canvas_instance : object
        Instance of class Canvas or Report.
    relevant_axis : object
        Axis to plot on.
    networkspeci : str
        Current networkspeci (e.g. EBAS|sconco3).
    data_labels : list
        Data arrays to plot.
    base_plot_type : str
        Plot type, without statistical information.
    plot_characteristics : dict
        Plot characteristics.
    plot_options : list
        Options to configure plots.
    """

    # get valid data labels for networkspeci
    valid_data_labels = canvas_instance.selected_station_data_labels[networkspeci]

    # cut data_labels for those in valid data labels
    cut_data_labels = [
        data_label for data_label in data_labels if data_label in valid_data_labels
    ]

    # fit each model's line on exactly the pairs make_scatter() drew
    plotted_pairs = getattr(canvas_instance, "scatter_plotted_pairs", {})

    # iterate through model data, making regression line to observations
    for data_label in cut_data_labels:
        if data_label != read_instance.observations_data_label:
            pair = plotted_pairs.get((networkspeci, data_label))
            # nothing plotted for this model (no valid data, or the scatter
            # hasn't been drawn yet) - so no line to fit either
            if (pair is None) or (pair[0].size < 2):
                continue
            observations_data, model_data = pair

            m, b = np.polyfit(observations_data, model_data, deg=1)
            regression_line = relevant_axis.plot(
                observations_data,
                m * observations_data + b,
                color=read_instance.plotting_params[data_label]["colour"],
                zorder=read_instance.plotting_params[data_label]["zorder"]
                + len(cut_data_labels),
                **plot_characteristics["regression"],
            )

            # track plot elements
            if read_instance.mode not in ["report"]:
                canvas_instance.plotting.track_plot_elements(
                    data_label,
                    base_plot_type,
                    "regression",
                    regression_line,
                    bias=False,
                )


def smooth(
    read_instance,
    canvas_instance,
    relevant_axis,
    networkspeci,
    data_labels,
    base_plot_type,
    plot_characteristics,
    plot_options,
    chunk_stat=None,
    chunk_resolution=None,
):
    """
    Add smooth line to plot.

    Parameters
    ----------
    read_instance : object
        Instance of class Dashboard or Report.
    canvas_instance : object
        Instance of class Canvas or Report.
    relevant_axis : object
        Axis to plot on.
    networkspeci : str
        Current networkspeci (e.g. EBAS|sconco3).
    data_labels : list
        Data arrays to plot.
    base_plot_type : str
        Plot type, without statistical information.
    plot_characteristics : dict
        Plot characteristics.
    plot_options : list
        Options to configure plots.
    chunk_stat : str, optional
        Chunk statistic for timeseries smoothing (default is None).
    chunk_resolution : str, optional
        Chunk resolution for timeseries smoothing (default is None).
    """

    # get valid data labels for networkspeci
    valid_data_labels = canvas_instance.selected_station_data_labels[networkspeci]

    # cut data_labels for those in valid data labels
    cut_data_labels = [
        data_label for data_label in data_labels if data_label in valid_data_labels
    ]

    # bias plot?
    if "bias" in plot_options:
        bias = True
    else:
        bias = False

    # get chunking stat and resolution in dashboard
    if read_instance.mode not in ["report", "library"]:
        chunk_stat = canvas_instance.timeseries_chunk_stat.currentText()
        chunk_resolution = canvas_instance.timeseries_chunk_resolution.currentText()
        chunk_stat = None if chunk_stat == "None" else chunk_stat
        chunk_resolution = None if chunk_resolution == "None" else chunk_resolution

    # chunk timeseries
    if (chunk_stat is not None) and (chunk_resolution is not None):
        timeseries_data = create_statistical_timeseries(
            read_instance,
            canvas_instance,
            chunk_stat,
            chunk_resolution,
            networkspeci,
            cut_data_labels,
            bias,
        )
    # normal timeseries
    else:
        timeseries_data = canvas_instance.selected_station_data[networkspeci][
            "timeseries"
        ]

    # iterate through plotted data arrays making smooth line
    for data_label in cut_data_labels:
        # bias plot?
        if "bias" in plot_options:
            # skip to next data label if making bias, and data label == observations
            if data_label == read_instance.observations_data_label:
                continue

            # chunk bias timeseries
            if (chunk_stat is not None) and (chunk_resolution is not None):
                ts = timeseries_data[data_label]
            # normal bias timeseries
            else:
                ts_obs = canvas_instance.selected_station_data[networkspeci][
                    "timeseries"
                ][read_instance.observations_data_label]
                ts_model = canvas_instance.selected_station_data[networkspeci][
                    "timeseries"
                ][data_label]
                ts = ts_model - ts_obs

        # normal plot?
        else:
            ts = timeseries_data[data_label]

        # make smooth line
        min_points_percentage = (
            plot_characteristics["smooth"]["min_points_percentage"] / 100
        )
        min_periods = int(
            round(
                plot_characteristics["smooth"]["window"] * (min_points_percentage / 2)
            )
        )
        smooth_line_data = ts.rolling(
            plot_characteristics["smooth"]["window"],
            min_periods=min_periods,
            center=True,
            closed="both",
        ).mean()

        smooth_line = relevant_axis.plot(
            smooth_line_data,
            color=read_instance.plotting_params[data_label]["colour"],
            zorder=read_instance.plotting_params[data_label]["zorder"]
            + len(cut_data_labels),
            **plot_characteristics["smooth"]["format"],
        )

        # track plot elements
        if read_instance.mode not in ["report"]:
            canvas_instance.plotting.track_plot_elements(
                data_label, base_plot_type, "smooth", smooth_line, bias=bias
            )


def threshold(
    read_instance,
    canvas_instance,
    relevant_axis,
    networkspeci,
    base_plot_type,
    plot_characteristics,
):
    """
    Add threshold line(s) to a plot.

    Parameters
    ----------
    read_instance : object
        Instance of class Dashboard or Report.
    canvas_instance : object
        Instance of class Canvas or Report.
    relevant_axis : object
        Axis to plot on.
    networkspeci : str
        Current networkspeci (e.g. EBAS|sconco3).
    base_plot_type : str
        Plot type, without statistical information.
    plot_characteristics : dict
        Plot characteristics.
    """

    # get exceendance value
    threshold = exceedance_lim(read_instance, networkspeci)

    # draw vertical line
    if base_plot_type in [
        "timeseries",
        "scatter",
        "periodic",
        "periodic-violin",
        "boxplot",
    ]:
        threshold_line = relevant_axis.axhline(
            y=threshold, **plot_characteristics["threshold_line"]
        )

    # draw horizontal line
    if base_plot_type in ["distribution", "histogram", "scatter"]:
        threshold_line = relevant_axis.axvline(
            x=threshold, **plot_characteristics["threshold_line"]
        )

    # track plot elements
    if read_instance.mode not in ["report"]:
        canvas_instance.plotting.track_plot_elements(
            "ALL", base_plot_type, "threshold", [threshold_line], bias=False
        )


def annotation(
    read_instance,
    canvas_instance,
    relevant_axis,
    networkspeci,
    data_labels,
    base_plot_type,
    plot_characteristics,
    plot_options,
    plot_z_statistic_sign="absolute",
):
    """
    Add statistical annotations to a plot.

    Parameters
    ----------
    read_instance : object
        Instance of class Dashboard or Report.
    canvas_instance : object
        Instance of class Canvas or Report.
    relevant_axis : object
        Axis to plot on.
    networkspeci : str
        Current networkspeci (e.g. EBAS|sconco3).
    data_labels : list
        Data arrays to plot.
    base_plot_type : str
        Plot type, without statistical information.
    plot_characteristics : dict
        Plot characteristics.
    plot_options : list
        Options to configure plots.
    plot_z_statistic_sign : str, optional
        Sign of plotted z statistic, either 'absolute' or 'bias' (default is 'absolute').
    """

    # initialise list of strs to annotate
    str_to_annotate = []

    # add annotation text
    if base_plot_type == "fairmode-target":
        bias = False
        if canvas_instance.plotting.fairmode_target.annotate_text is not None:
            str_to_annotate = canvas_instance.plotting.fairmode_target.annotate_text
            colours = canvas_instance.plotting.fairmode_target.annotate_colour
    else:
        # get stats wished to be annotated
        stats = plot_characteristics["annotate_stats"]

        # if no stats defined, then return
        if len(stats) == 0:
            msg = "No annotation statistics are defined for {} in plot_characteristics.yaml.".format(
                base_plot_type
            )
            show_message(read_instance, msg=msg)
            return

        # initialise colours of annotations
        colours = []

        # get valid data labels for networkspeci
        valid_data_labels = canvas_instance.selected_station_data_labels[networkspeci]

        # cut data_labels for those in valid data labels
        cut_data_labels = [
            data_label for data_label in data_labels if data_label in valid_data_labels
        ]

        # bias plot? Then do not plot obs annotation label
        if "bias" in plot_options:
            bias = True
            if read_instance.observations_data_label in cut_data_labels:
                cut_data_labels.remove(read_instance.observations_data_label)
        else:
            bias = False

        # making plot for a bias stat? Then do not plot obs annotation label
        if plot_z_statistic_sign == "bias":
            if read_instance.observations_data_label in cut_data_labels:
                cut_data_labels.remove(read_instance.observations_data_label)

        # avoid plotting stats for observations data for scatter plots
        if base_plot_type == "scatter":
            if read_instance.observations_data_label in cut_data_labels:
                cut_data_labels.remove(read_instance.observations_data_label)

        # generate annotation str to plot

        # show number of stations if defined
        if plot_characteristics["annotate_text"]["n_stations"]:
            colours.append("black")
            str_to_annotate.append(
                "Stations: " + str(len(canvas_instance.station_inds[networkspeci]))
            )

        # generate annotation line by line (one line per data label, for all stats)
        for data_label_ii, data_label in enumerate(cut_data_labels):
            # get colour for data label
            colours.append(read_instance.plotting_params[data_label]["colour"])

            # iterate through stats to calculate
            stats_annotate = []
            for zstat in stats:
                # get zstat information
                (
                    zstat,
                    base_zstat,
                    z_statistic_type,
                    z_statistic_sign,
                    z_statistic_period,
                ) = get_z_statistic_info(zstat=zstat)

                # calculate stats
                if (
                    (bias)
                    or (plot_z_statistic_sign == "bias")
                    or (z_statistic_sign == "bias")
                ):
                    if data_label != read_instance.observations_data_label:
                        stat_calc = calculate_statistic(
                            read_instance,
                            canvas_instance,
                            networkspeci,
                            zstat,
                            [read_instance.observations_data_label],
                            [data_label],
                        )
                    # skip bias stats for observations
                    else:
                        continue
                else:
                    stat_calc = calculate_statistic(
                        read_instance,
                        canvas_instance,
                        networkspeci,
                        zstat,
                        [data_label],
                        [],
                    )

                # format annotation line
                stats_annotate.append(
                    "{0}: {1:.{2}f}".format(
                        zstat,
                        stat_calc[0],
                        plot_characteristics["annotate_text"]["round_decimal_places"],
                    )
                )

            # append annotation line
            if plot_characteristics["annotate_text"]["mod_labels"]:
                str_to_append = (
                    Legend.get_display_label(read_instance, data_label)
                    + " | "
                    + ", ".join(stats_annotate)
                )
            else:
                str_to_append = ", ".join(stats_annotate)
            str_to_annotate.append(str_to_append)

            if plot_characteristics["annotate_text"]["color"] != "":
                colours = [plot_characteristics["annotate_text"]["color"]] * len(
                    cut_data_labels
                )

    if len(str_to_annotate) != 0:
        # add annotation to plot
        lines = [
            TextArea(
                line,
                textprops=dict(
                    color=colour, size=plot_characteristics["annotate_text"]["fontsize"]
                ),
            )
            for line, colour in zip(str_to_annotate, colours)
        ]
        bbox = AnchoredOffsetbox(
            child=VPacker(
                children=lines,
                align="left",
                pad=0,
                sep=plot_characteristics["annotate_text"]["sep"],
            ),
            bbox_transform=relevant_axis.transAxes,
            **plot_characteristics["annotate_offset"],
        )
        # set zorder for plots that have the annotation box on top of the plot
        if base_plot_type != "fairmode-target":
            bbox.zorder = plot_characteristics["annotate_bbox"]["zorder"]
        bbox.patch.set(**plot_characteristics["annotate_bbox"])
        relevant_axis.add_artist(bbox)

        # track plot elements
        if read_instance.mode not in ["report"]:
            canvas_instance.plotting.track_plot_elements(
                "ALL", base_plot_type, "annotate", [bbox], bias=bias
            )
    else:
        msg = "{} could not be annotated".format(base_plot_type)
        show_message(read_instance, msg)


def model_domain(canvas_instance, relevant_axis, data_labels, map_extent):
    """
    Plot model domain extents on a map.

    Parameters
    ----------
    canvas_instance : object
        Instance of class Canvas or Report.
    relevant_axis : object
        Axis to plot on.
    data_labels : list
        Data arrays to plot.
    map_extent : list
        List of map extent bounds [lonmin, lonmax, latmin, latmax].
    """

    # get model domain polygons
    grid_edge_polygons = canvas_instance.plotting.make_model_domain_polygons(
        data_labels=data_labels
    )

    # plot grid edge polygons on map
    for grid_edge_polygon in grid_edge_polygons:
        relevant_axis.add_patch(grid_edge_polygon)

    # if map extent is not set then re-set automatic limits based now domain is plotted.
    if not map_extent:
        relevant_axis.relim(visible_only=True)
        relevant_axis.autoscale(tight=False)


def add_bias_line(relevant_axis, bias_line, y):
    """
    Draws the horizontal line of a bias plot across the x axis.

    Parameters
    ----------
    relevant_axis : object
        Axis to plot on.
    bias_line : dict
        Plot characteristics of the bias line.
    y : float
        Position of the line in the y axis.

    Returns
    -------
    bias_line : matplotlib.lines.Line2D
        The line drawn, for the caller to track.
    """

    # y is given apart from the plot characteristics, as a timeseries of a chunk statistic
    # puts the line at the minimum bias of that statistic instead
    bias_line_chars = {k: v for k, v in bias_line.items() if k != "y"}
    return relevant_axis.axhline(y=y, **bias_line_chars)
