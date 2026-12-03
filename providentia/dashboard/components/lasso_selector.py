""" LassoSelector: selection curve of an arbitrary shape, to select the stations on the map """

from matplotlib.lines import Line2D
from matplotlib.widgets import _SelectorWidget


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
        def onselect(verts):
            print(verts)
        lasso = LassoSelector(ax, onselect)
    Parameters
    ----------
    ax : matplotlib.axes.Axes
        The parent Axes for the widget.
    onselect : function
        Whenever the lasso is released, the *onselect* function is called and
        passed the vertices of the selected path.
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

    def __init__(self, ax, onselect, useblit=True, props=None, button=None):
        """
        Initialise class

        Parameters
        ----------
        ax : matplotlib.axes.Axes
            Axes
        onselect : callable
            Callback function called when a selection is completed.
            It receives the list of polygon vertices.
        useblit : bool
            Whether to use blitting for faster drawing
        props : dict
            Line2D properties for the selection outline (e.g., color, linewidth).
        button : int or list of int
            Mouse button(s) used to start the selection.
        """

        super().__init__(ax, onselect, useblit=useblit, button=button)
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
