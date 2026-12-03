""" LassoSelector: selection curve of an arbitrary shape, to select the stations on the map """

import copy

from matplotlib.lines import Line2D
from matplotlib.path import Path
from matplotlib.widgets import _SelectorWidget
import numpy as np

from ...plotting.engines.matplotlib.plots.map import MapMatplotlib


class LassoSelector(_SelectorWidget):
    """
    Selection curve of an arbitrary shape.
    For the selector to remain responsive you must keep a reference to it.
    The selected path can be used in conjunction with `~.Path.contains_point`
    to select data points from an image.
    In contrast to `Lasso`, `LassoSelector` is written with an interface
    similar to `RectangleSelector` and `SpanSelector`, and will continue to
    interact with the Axes until disconnected.
    Example usage::
        ax = plt.subplot()
        ax.plot(x, y)
        lasso = LassoSelector(ax, canvas_instance)
    Parameters
    ----------
    ax : matplotlib.axes.Axes
        The parent Axes for the widget.
    canvas_instance : object
        Canvas instance. Whenever the lasso is released, on_select() selects
        the stations within the path it drew.
    useblit : bool, default: True
        Whether to use blitting for faster drawing (if supported by the
        backend). See the tutorial :doc:`/tutorials/advanced/blitting`
        for details.
    props : dict, optional
        Properties with which the line is drawn, see `matplotlib.lines.Line2D`
        for valid properties. Default values are defined in ``mpl.rcParams``.
    button : `.MouseButton` or list of `.MouseButton`, optional
        The mouse buttons used for rectangle selection.  Default is ``None``,
        which corresponds to all buttons.
    """

    def __init__(self, ax, canvas_instance, useblit=True, props=None, button=None):
        """
        Initialise class

        Parameters
        ----------
        ax : matplotlib.axes.Axes
            Axes
        canvas_instance : object
            Canvas instance, whose stations on_select() selects when a
            selection is completed
        useblit : bool
            Whether to use blitting for faster drawing
        props : dict
            Line2D properties for the selection outline (e.g., color, linewidth).
        button : int or list of int
            Mouse button(s) used to start the selection.
        """

        self.canvas_instance = canvas_instance
        super().__init__(ax, self.on_select, useblit=useblit, button=button)
        self.verts = None
        props = {
            **(props if props is not None else {}),
            # Note that self.useblit may be != useblit, if the canvas doesn't
            # support blitting.
            "animated": self.useblit,
            "visible": False,
        }
        line = Line2D([], [], **props)
        self.ax.add_line(line)
        self._selection_artist = line

        return None

    def _press(self, event):
        """
        Handle mouse press event to start a new selection

        Parameters
        ----------
        event : matplotlib.backend_bases.MouseEvent
            Mouse event containing the click position
        """

        self.verts = [self._get_data(event)]
        self._selection_artist.set_visible(True)

        return None

    def _onmove(self, event):
        """
        Handle mouse movement during selection

        Parameters
        ----------
        event : matplotlib.backend_bases.MouseEvent
            Mouse move event used to update the selection path
        """

        if self.verts is None:
            return
        self.verts.append(self._get_data(event))
        self._selection_artist.set_data(list(zip(*self.verts)))

        self.update()

        return None

    def _release(self, event):
        """
        Handle mouse release event and finalise the selection

        Parameters
        ----------
        event : matplotlib.backend_bases.MouseEvent
            Mouse release event marking the end of the selection
        """

        if self.verts is not None:
            self.verts.append(self._get_data(event))
            self.onselect(self.verts)
        self._selection_artist.set_data([[], []])
        self._selection_artist.set_visible(False)
        self.verts = None

        return None

    def on_select(self, verts):
        """
        Function that handles station selection upon lasso selection with left click.

        Operation:
        Select all stations within lasso boundaries.
        If a click is made rather than using lasso, then select nearest station within tolerance.

        If no station is found with left click, all stations are unselected.

        Parameters
        ----------
        verts : array
            Path vertices
        """

        # check if have any plotted stations on map, if not, return
        if len(self.canvas_instance.active_map_valid_station_inds) == 0:
            return

        # set mouse cursor
        self.canvas_instance.read_instance.busy_cursor.set("on_select")

        # unselect all/intersect/extent checkboxes
        self.canvas_instance.unselect_map_checkboxes()

        # make copy of current full array absolute abd relative selected stations indices, before selecting new ones
        self.canvas_instance.previous_absolute_selected_station_inds = copy.deepcopy(
            self.canvas_instance.absolute_selected_station_inds
        )
        self.canvas_instance.previous_relative_selected_station_inds = copy.deepcopy(
            self.canvas_instance.relative_selected_station_inds
        )

        # get coordinates of drawn lasso
        lasso_path = Path(verts)
        lasso_path_vertices = lasso_path.vertices

        # transform lasso coordinates from projected to standard geographic coordinates
        lasso_path.vertices = self.canvas_instance.datacrs.transform_points(
            self.canvas_instance.plotcrs, lasso_path_vertices[:, 0], lasso_path_vertices[:, 1]
        )[:, :2]

        # get absolute selected indices of stations on map (the station coordinates contained within lasso)
        self.canvas_instance.absolute_selected_station_inds = np.nonzero(
            lasso_path.contains_points(self.canvas_instance.map_points_coordinates)
        )[0]

        # if have no valid selected indices, add a small tolerance (variable by visible map extent) to try get a match
        if len(self.canvas_instance.absolute_selected_station_inds) == 0:
            # take first selected point coordinates and get matches of stations within tolerance
            self.canvas_instance.read_instance.map_extent = MapMatplotlib.get_map_extent(self.canvas_instance)
            tolerance = (
                np.average(
                    [
                        self.canvas_instance.read_instance.map_extent[1]
                        - self.canvas_instance.read_instance.map_extent[0],
                        self.canvas_instance.read_instance.map_extent[3]
                        - self.canvas_instance.read_instance.map_extent[2],
                    ]
                )
                / 100.0
            )
            point_coordinates = lasso_path.vertices[0:1, :]
            sub_abs_vals = np.abs(
                self.canvas_instance.map_points_coordinates[None, :, :] - point_coordinates[:, None, :]
            )
            self.canvas_instance.absolute_selected_station_inds = np.arange(
                len(self.canvas_instance.active_map_valid_station_inds)
            )[np.all(np.any(sub_abs_vals <= tolerance, axis=0), axis=1)]
            # if more than 1 point selected, limit this to be just nearest point
            if len(self.canvas_instance.absolute_selected_station_inds) > 1:
                self.canvas_instance.absolute_selected_station_inds = np.array(
                    [
                        self.canvas_instance.absolute_selected_station_inds[
                            np.argmin(
                                np.sum(
                                    sub_abs_vals[
                                        0, self.canvas_instance.absolute_selected_station_inds, :
                                    ],
                                    axis=1,
                                )
                            )
                        ]
                    ],
                    dtype=np.int32,
                )

        # get absolute non-selected station inds
        self.canvas_instance.absolute_non_selected_station_inds = np.nonzero(
            ~np.in1d(
                range(len(self.canvas_instance.active_map_valid_station_inds)),
                self.canvas_instance.absolute_selected_station_inds,
            )
        )[0]

        # get selected station indices with respect to all available stations
        self.canvas_instance.relative_selected_station_inds = (
            self.canvas_instance.map_selected_station_inds_to_all_available_inds(
                self.canvas_instance.absolute_selected_station_inds
            )
        )

        # hide lasso after selection
        self.set_visible(False)

        # if selected stations have changed from previous selected, update station selection and associated plots
        if not np.array_equal(
            self.canvas_instance.previous_relative_selected_station_inds,
            self.canvas_instance.relative_selected_station_inds,
        ):
            self.canvas_instance.update_map_station_selection()
            self.canvas_instance.update_associated_dashboard_plots()

            # draw changes
            self.canvas_instance.figure.canvas.draw_idle()

        # restore mouse cursor to normal
        self.canvas_instance.read_instance.busy_cursor.unset("on_select")

        return None
