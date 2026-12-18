""" Taylor diagram drawn with matplotlib """
from matplotlib.projections import PolarAxes
import mpl_toolkits.axisartist.floating_axes as fa
import mpl_toolkits.axisartist.grid_finder as gf
import numpy as np

from ....plots.taylor import TaylorPlot
from .....dashboard.components.legend import Legend


class TaylorMatplotlib(TaylorPlot):
    """Taylor diagram drawn with matplotlib, held by PlottingMatplotlib as self.taylor"""

    def __init__(self, plotting):
        """
        Initialise the TaylorMatplotlib instance.

        Parameters
        ----------
        plotting : object
            The plotting instance (PlottingMatplotlib) that holds this object.
        """

        super().__init__(plotting)

        # axis the plot was last drawn on, its characteristics and the correlation statistic
        # drawn (zstat), set by the drawing method, so that the methods called on that plot
        # afterwards do not need them passed
        self.ax = None
        self.plot_characteristics = None
        self.zstat = None

    def make_taylor(
        self,
        relevant_axis,
        networkspeci,
        data_labels,
        plot_characteristics,
        plot_options,
        zstat,
        stddev_max=None,
    ):
        """
        Renders a Taylor diagram to evaluate model performance based on correlation, root-mean-square error, and standard deviation.

        Parameters
        ----------
        relevant_axis : object
            Axis to plot on.
        networkspeci : str
            Current networkspeci (e.g. EBAS|sconco3).
        data_labels : list
            Data arrays to plot.
        plot_characteristics : dict
            Plot characteristics.
        plot_options : list
            Options to configure plot.
        zstat : str
            Statistic.
        stddev_max : float, optional
            Maximum standard deviation.

        Returns
        -------
        bool
            Returns True upon successful completion of the plot.
        """

        # keep the axis drawn on, its characteristics and the statistic for the methods called on
        # this plot afterwards
        self.ax = relevant_axis
        self.plot_characteristics = plot_characteristics
        self.zstat = zstat

        # the dashboard creates the polar axis with the layout; report and library create it here.
        # It is kept on the plotting object, which the dashboard and remove_axis_objects read
        if self.plotting.read_instance.mode in ["report", "library"]:
            self.plotting.taylor_polar_relevant_axis = self.ax.get_aux_axes(
                PolarAxes.PolarTransform(apply_theta_transforms=False)
            )

        # get the standard deviation and correlation of each data label
        stats_df, perstation_data, stddev_max = self.get_data(
            networkspeci,
            data_labels,
            self.plot_characteristics,
            plot_options,
            zstat,
            stddev_max=stddev_max,
        )

        # get labels
        rlabel = stats_df.columns[1]
        xylabel = stats_df.columns[0]

        # check if we need to extend the axis to negative correlations
        extend = False
        if np.nanmin(stats_df[rlabel]) < 0:
            extend = True

        # set the axis extremes, position and labels
        tmin, tmax, smin, smax = self.set_up_axis(stddev_max, extend, rlabel, xylabel)

        # add contours around observations standard deviation
        obs_index = self.plotting.canvas_instance.selected_station_data_labels[
            networkspeci
        ].index(self.plotting.read_instance.observations_data_label)
        reference_stddev = stats_df[xylabel].iloc[obs_index]
        self.draw_contours(reference_stddev, smin, smax, tmax)

        # add models
        perstation_active = "perstation" in plot_options
        for data_label, stddev, corr_stat in zip(
            stats_df.index, stats_df[xylabel], stats_df[rlabel]
        ):
            if data_label == self.plotting.read_instance.observations_data_label:
                continue

            # "perstation" replaces the aggregate point with a per-station cloud;
            # the points are kept on the plotting object, where the hover looks for them
            if perstation_active:
                if data_label not in perstation_data:
                    continue
                station_stddev, station_corr = perstation_data[data_label]
                self.plotting.taylor_plot = self.plotting.taylor_polar_relevant_axis.plot(
                    np.arccos(station_corr),
                    station_stddev,
                    **self.plot_characteristics["perstation_plot"],
                    mfc=self.plotting.read_instance.plotting_params[data_label]["colour"],
                    mec=self.plotting.read_instance.plotting_params[data_label]["colour"],
                    label=Legend.get_display_label(self.plotting.read_instance, data_label),
                )
            else:
                self.plotting.taylor_plot = self.plotting.taylor_polar_relevant_axis.plot(
                    np.arccos(corr_stat),
                    stddev,
                    **self.plot_characteristics["plot"],
                    mfc=self.plotting.read_instance.plotting_params[data_label]["colour"],
                    mec=self.plotting.read_instance.plotting_params[data_label]["colour"],
                    label=Legend.get_display_label(self.plotting.read_instance, data_label),
                )

            # track plot elements
            if self.plotting.read_instance.mode not in ["report"]:
                self.plotting.track_plot_elements(
                    data_label, "taylor", "plot", self.plotting.taylor_plot, bias=False
                )

        # point the slider at whichever markersize is actually on screen
        if self.plotting.read_instance.mode not in ["report", "library"]:
            active_markersize = (
                self.plot_characteristics["perstation_plot"]["markersize"]
                if perstation_active
                else self.plot_characteristics["plot"]["markersize"]
            )
            self.plotting.canvas_instance.sync_taylor_markersize_slider(active_markersize)

        return True

    def set_up_axis(self, stddev_max, extend, rlabel, xylabel):
        """
        Sets up the axis of the Taylor diagram: its extremes, its position in the dashboard
        (smaller when extended to negative correlations), and the directions, ticks and labels
        of its four sides.

        Parameters
        ----------
        stddev_max : float
            Maximum standard deviation.
        extend : bool
            Whether the axis is extended to negative correlations.
        rlabel : str
            Label of the correlation axis (the statistic).
        xylabel : str
            Label of the standard deviation axis.

        Returns
        -------
        tuple
            The axis extremes (tmin, tmax, smin, smax): angle and standard deviation.
        """

        # update axis extremes and labels
        tmin, tmax, smin, smax, gl1, tf1 = self.get_grid_helper_info(
            stddev_max, self.plot_characteristics, extend
        )
        self.ax.get_grid_helper().update_grid_finder(
            extreme_finder=fa.ExtremeFinderFixed((tmin, tmax, smin, smax)),
            grid_locator1=gl1,
            tick_formatter1=tf1,
        )

        # update axis position and size in dashboard
        if self.plotting.read_instance.mode not in ["report", "library"]:
            # find Taylor plot position in layout
            for plot_position in range(2, 6):
                plot_type = getattr(
                    self.plotting.read_instance, "position_{}".format(plot_position)
                )
                if plot_type == "taylor":
                    break

            # changing the extend reduces the size of the plot and changes its start position
            if extend:
                if plot_position == 2:
                    new_position = (0.60, 0.42, 0.288, 0.594)
                elif plot_position == 3:
                    new_position = (0.03, 0, 0.256, 0.56)
                elif plot_position == 4:
                    new_position = (0.37, 0, 0.256, 0.56)
                elif plot_position == 5:
                    new_position = (0.70, 0, 0.256, 0.56)
            else:
                if plot_position == 2:
                    new_position = (0.64, 0.57, 0.16, 0.33)
                elif plot_position == 3:
                    new_position = (0.08, 0.08, 0.16, 0.35)
                elif plot_position == 4:
                    new_position = (0.41, 0.08, 0.16, 0.35)
                elif plot_position == 5:
                    new_position = (0.69, 0.08, 0.16, 0.35)
            self.ax.set_position(new_position)

        # clear axis, add grid and adjust limits
        # as suggested by the Matpotlib devs in https://github.com/matplotlib/matplotlib/issues/25426
        self.ax.clear()
        self.ax.grid(**self.plot_characteristics["grid"])
        self.ax.adjust_axes_lim()

        # adjust top axis (curve)
        self.ax.axis["top"].set_axis_direction("bottom")
        self.ax.axis["top"].toggle(ticklabels=True, label=True)
        self.ax.axis["top"].major_ticklabels.set_axis_direction("top")
        self.ax.axis["top"].major_ticklabels.set(
            **self.plot_characteristics["rtick_params"]
        )
        self.ax.axis["top"].label.set_text(rlabel)
        self.ax.axis["top"].label.set_fontsize(
            self.plot_characteristics["rlabel"]["fontsize"]
        )
        self.ax.axis["top"].label.set_axis_direction("top")

        # adjust right axis (y axis)
        self.ax.axis["right"].set_axis_direction("top")
        self.ax.axis["right"].toggle(ticklabels=True)
        self.ax.axis["right"].major_ticklabels.set_axis_direction(
            "bottom" if extend else "left"
        )
        self.ax.axis["right"].major_ticklabels.set(
            **self.plot_characteristics["xytick_params"]
        )

        # adjust left axis (x axis)
        self.ax.axis["left"].set_axis_direction("bottom")
        self.ax.axis["left"].major_ticklabels.set(
            **self.plot_characteristics["xytick_params"]
        )

        # hide bottom axis ticks and tick labels
        self.ax.axis["bottom"].major_ticklabels.set_visible(False)
        self.ax.axis["bottom"].major_ticks.set_visible(False)

        # show label
        if extend:
            self.ax.axis["bottom"].label.set_text(xylabel)
            self.ax.axis["bottom"].label.set_pad(10)
            self.ax.axis["bottom"].label.set_fontsize(
                self.plot_characteristics["xylabel"]["fontsize"]
            )
        else:
            self.ax.axis["left"].label.set_text(xylabel)
            self.ax.axis["left"].label.set_fontsize(
                self.plot_characteristics["xylabel"]["fontsize"]
            )

        return tmin, tmax, smin, smax

    def draw_contours(self, reference_stddev, smin, smax, tmax):
        """
        Draws the root-mean-square difference contours around the observations' standard
        deviation, with their labels, and the reference circle of the observations'
        standard deviation.

        Parameters
        ----------
        reference_stddev : float
            Standard deviation of the observations.
        smin : float
            Minimum standard deviation of the axis.
        smax : float
            Maximum standard deviation of the axis.
        tmax : float
            Maximum angle of the axis.
        """

        num_levels = self.plot_characteristics["contours"]["levels"]["number"]
        rs, ts = np.meshgrid(np.linspace(smin, smax), np.linspace(0, tmax))
        rms = np.sqrt(
            reference_stddev**2 + rs**2 - 2 * reference_stddev * rs * np.cos(ts)
        )
        contours = self.plotting.taylor_polar_relevant_axis.contour(
            ts,
            rs,
            rms,
            num_levels,
            **self.plot_characteristics["contours"]["style"]["general"],
        )

        # add contour labels
        self.plotting.taylor_polar_relevant_axis.clabel(
            contours, contours.levels, inline=True, fmt="%.2f", fontsize=6
        )

        # add reference contour of observational standard deviation
        ref_x = np.linspace(0, tmax)
        ref_y = np.zeros_like(ref_x) + reference_stddev
        self.plotting.taylor_polar_relevant_axis.plot(
            ref_x, ref_y, **self.plot_characteristics["contours"]["style"]["obs"]
        )

    def get_grid_helper(self, reference_stddev, plot_characteristics, extend=False):
        """
        Create a Taylor diagram grid helper.

        Parameters
        ----------
        reference_stddev : float
            Reference standard deviation used to set the axis limits.
        plot_characteristics : dict
            Dictionary containing plot characteristics.
        extend : bool, optional
            If True, the diagram includes negative correlations,
            otherwise, only positive correlations are shown (default is False).

        Returns
        -------
        ghelper : mpl_toolkits.axisartist.grid_finder.GridHelperCurveLinear
            Grid helper object for the Taylor diagram.
        """

        # get axis extremes
        tmin, tmax, smin, smax, gl1, tf1 = self.get_grid_helper_info(
            reference_stddev, plot_characteristics, extend
        )

        # get grid helper
        ghelper = fa.GridHelperCurveLinear(
            PolarAxes.PolarTransform(apply_theta_transforms=False),
            extremes=(tmin, tmax, smin, smax),
            grid_locator1=gl1,
            tick_formatter1=tf1,
        )

        return ghelper

    def get_grid_helper_info(self, reference_stddev, plot_characteristics, extend=False):
        """
        Compute Taylor diagram axis extremes and labels.

        Parameters
        ----------
        reference_stddev : float
            Reference standard deviation used to set the limits.
        plot_characteristics : dict
            Dictionary containing plot characteristics.
        extend : bool, optional
            If True, the diagram shows negative correlations; otherwise, only positive correlations are shown (default is False).

        Returns
        -------
        tmin : float
            Minimum angle (radians) for the polar plot.
        tmax : float
            Maximum angle (radians) for the polar plot.
        smin : float
            Minimum standard deviation for the plot axis.
        smax : float
            Maximum standard deviation for the plot axis.
        gl1 : matplotlib.ticker.FixedLocator
            Locator for correlation labels.
        tf1 : matplotlib.ticker.DictFormatter
            Formatter for correlation labels.
        """

        tmin = 0

        # diagram extended to negative correlations
        if extend:
            tmax = np.pi
        # diagram limited to positive correlations
        else:
            tmax = np.pi / 2

        # get standard deviation axis extent
        srange = plot_characteristics["srange"]
        smin = srange[0] * reference_stddev
        smax = srange[1] * reference_stddev

        # correlation labels
        if extend:
            rlocs = np.array(plot_characteristics["rlocs"]["all"])
            rlocs = np.concatenate((-rlocs[:0:-1], rlocs))
        else:
            rlocs = np.array(plot_characteristics["rlocs"]["positive"])

        # convert correlation values into polar angles
        tlocs = np.arccos(rlocs)
        gl1 = gf.FixedLocator(tlocs)
        tf1 = gf.DictFormatter(dict(zip(tlocs, map(str, rlocs))))

        return tmin, tmax, smin, smax, gl1, tf1

    def get_annotation_values(self, annotation_index, data_label):
        """
        Values of the hover box of the dashboard's Taylor diagram at the hovered point of a
        data label, read from its line drawn: the station's name and reference in
        "perstation" mode (None otherwise, as a point pools every selected station), the
        correlation statistic (the cosine of the angle drawn) and the standard deviation.

        Parameters
        ----------
        annotation_index : dict
            Dictionary containing the index of the hovered point
        data_label : str
            Data label of the point hovered

        Returns
        -------
        list or None
            Station name (str or None), station reference (str or None), correlation
            statistic (float) and standard deviation (float), in the order of the lines of
            get_annotation, or None when the data label is cleared from the plot
        """

        canvas_instance = self.plotting.canvas_instance
        plot_elements = canvas_instance.plot_elements["taylor"]
        active_elements = plot_elements[plot_elements["active"]]

        # do not annotate if plot is cleared
        if data_label not in active_elements:
            return None

        line = active_elements[data_label]["plot"][0]
        point_ind = annotation_index["ind"][0]

        # in "perstation" mode each point is one station, so it is named
        station_name, station_reference = None, None
        perstation_stations = getattr(canvas_instance, "taylor_perstation_stations", {})
        if data_label in perstation_stations:
            station_names, station_references = perstation_stations[data_label]
            if point_ind < len(station_names):
                station_name = station_names[point_ind]
                station_reference = station_references[point_ind]

        return [
            station_name,
            station_reference,
            np.cos(line.get_xdata()[point_ind]),
            line.get_ydata()[point_ind],
        ]
