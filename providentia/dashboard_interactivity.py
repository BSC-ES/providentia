""" Functions and classes that allow interactivity of dashboard plots """

from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.text import Text
from matplotlib.widgets import _SelectorWidget
import numpy as np
from PyQt5 import QtCore, QtGui
from PyQt5.QtWidgets import QApplication

from .dashboard.components.legend_inline_editor import LegendInlineEditor
from .dashboard.components.legend_editor_commit_filter import LegendEditorCommitFilter
from .dashboard.components.cursor import set_cursor, unset_cursor
from .plot_aux import get_hex_code, get_map_extent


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


# opacity the legend editor draws its text at - Qt rasterises the same font
# at the same size about 15% heavier than matplotlib's Agg, and heavier again
# on macOS. Lower this if the text reads heavier than the label
_EDITOR_INK_MATCH = 0.78

# Qt font families registered from matplotlib's own font files, keyed by
# file path - see _qt_font_matching(). Registering the same file twice is
# harmless but pointless, and the lookup happens on every legend rename.
_REGISTERED_FONT_FAMILIES = {}


def _qt_font_matching(font_properties):
    """
    A QFont backed by the very font file matplotlib resolved for these
    properties, so the two lay text out the same way.

    Naming a family and hoping Qt picks the same face isn't enough: Qt
    resolves family names through its own substitution table and readily
    lands on a different face with the same name, or a fallback with
    similar overall proportions but different individual glyph widths.
    Calibrating the total string width papers over that, but the caret
    sits at a *character* offset - so the per-glyph disagreement still
    accumulates left to right, which is the drift this fixes. Loading
    matplotlib's actual file removes the disagreement at source.

    Parameters
    ----------
    font_properties : matplotlib.font_manager.FontProperties
        The properties matplotlib is rendering the text with.

    Returns
    -------
    QtGui.QFont
        Font using the same face, at its default size - the caller sets
        the size.
    """

    try:
        font_path = font_manager.findfont(font_properties)
    except Exception:
        font_path = None

    family = _REGISTERED_FONT_FAMILIES.get(font_path) if font_path else None
    if font_path and family is None:
        try:
            font_id = QtGui.QFontDatabase.addApplicationFont(font_path)
            families = QtGui.QFontDatabase.applicationFontFamilies(font_id)
            family = families[0] if families else None
        except Exception:
            family = None
        _REGISTERED_FONT_FAMILIES[font_path] = family

    if family is None:
        # nothing loadable - fall back to the declared family name, which
        # is the best guess available and what this did before
        declared = font_properties.get_family()
        family = declared[0] if declared else ""

    return QtGui.QFont(family)


def _calibrate_editor_font(
    editor_font,
    text,
    renderer,
    font_properties,
    dpi_ratio,
    nominal_size,
    min_size,
    max_size,
    logical_dpi_y,
):
    """
    Set `editor_font`'s size and letter spacing so Qt's caret lands
    where matplotlib actually drew each character, and return the pixel
    size chosen.

    Two things have to be right. The obvious one is the size, fitted here
    by matching Qt's width for this exact string to matplotlib's, with
    whatever is left over spread across the characters as letter spacing.

    The subtler one is hinting. By default Qt grid-fits glyphs to whole
    pixels when it renders, so each character's *drawn* advance is rounded
    even though QFontMetricsF reports the true fractional value - and the
    caret is placed using the rounded ones. Fractions of a pixel per
    character accumulate into a caret that is visibly right of where it
    should be by the end of a long label, while every measurement taken
    of it still says the two agree to within a pixel. matplotlib does no
    such rounding, so the editor is switched to unhinted outline
    rendering to match it.

    Parameters
    ----------
    editor_font : QtGui.QFont
        Font to configure, already using matplotlib's own font file (see
        _qt_font_matching()).
    text : str
        The label being edited, used as the calibration sample.
    renderer : matplotlib.backend_bases.RendererBase
        Renderer to measure matplotlib's own text with.
    font_properties : matplotlib.font_manager.FontProperties
        The properties matplotlib draws the label with.
    dpi_ratio : float
        The canvas' device pixel ratio - matplotlib measures in device
        pixels, the widget is laid out in logical ones.
    nominal_size : int
        Starting estimate for the pixel size.
    min_size, max_size : int
        Bounds the size is kept within, in logical pixels.
    logical_dpi_y : float
        The widget's logical vertical DPI, for converting the wanted
        pixel height into the fractional point size Qt takes.

    Returns
    -------
    float
        The size set on the font, in logical pixels.
    """

    # unhinted, outline-rendered: keeps Qt's drawn advances fractional,
    # the way matplotlib's are
    editor_font.setHintingPreference(QtGui.QFont.PreferNoHinting)
    # grayscale antialiasing, as matplotlib's Agg uses. Left alone Qt takes
    # the platform's subpixel smoothing, which on macOS thickens stems
    editor_font.setStyleStrategy(QtGui.QFont.NoSubpixelAntialias)

    # sized in fractional points, not whole pixels - setPixelSize only takes
    # an integer, so matching the width meant rounding up and pulling the
    # extra back out with letter spacing, leaving the glyphs drawn too large
    logical_dpi = max(logical_dpi_y, 1.0)

    def set_size(logical_pixels):
        editor_font.setPointSizeF(max(logical_pixels, 1.0) * 72.0 / logical_dpi)

    target_pixels = min(max(float(nominal_size), min_size), max_size)
    set_size(target_pixels)
    if not text:
        return target_pixels

    try:
        target_width = (
            renderer.get_text_width_height_descent(text, font_properties, False)[0]
            / max(dpi_ratio, 0.1)
        )
    except Exception:
        return target_pixels
    if target_width <= 0:
        return target_pixels

    qt_width = QtGui.QFontMetricsF(editor_font).horizontalAdvance(text)
    if qt_width > 0:
        # self-correcting: absorbs any mismatch in the dpi/pixel-ratio
        # assumption behind nominal_size, and bounded so a bad measurement
        # can't run away into an editor big enough to cover the window
        target_pixels = min(
            max(target_pixels * target_width / qt_width, min_size), max_size
        )
        set_size(target_pixels)

    # only the sub-pixel remainder is left to letter spacing now, rather
    # than a whole pixel of over-size per character
    qt_width = QtGui.QFontMetricsF(editor_font).horizontalAdvance(text)
    if qt_width > 0:
        spacing = (target_width - qt_width) / len(text)
        limit = target_pixels * 0.4
        editor_font.setLetterSpacing(
            QtGui.QFont.AbsoluteSpacing, min(max(spacing, -limit), limit)
        )

    return target_pixels


def _editor_ink_offset(editor):
    """
    Where `editor` actually puts the first pixel of its text, relative to
    its own top-left corner.

    A QLineEdit does not draw its text at its origin: it keeps an internal
    horizontal margin (measured here at 3px, and style- and
    platform-dependent), and centres the line vertically by font metrics
    rather than by ink. Positioning the widget by its corner therefore put
    the text a few pixels right of, and slightly below, the label it was
    standing in for. Rather than assume any of those constants, the widget
    is rendered once offscreen and its ink located directly, so the caller
    can line that ink up with matplotlib's.

    Parameters
    ----------
    editor : QtWidgets.QLineEdit
        The editor, already carrying its final font, text and size.

    Returns
    -------
    tuple of (float, float) or None
        (x, y) of the first inked pixel within the widget, or None if
        nothing could be measured.
    """

    try:
        image = QtGui.QImage(editor.size(), QtGui.QImage.Format_ARGB32)
        image.fill(QtCore.Qt.transparent)
        editor.render(image)
        buffer = image.bits()
        buffer.setsize(image.byteCount())
        pixels = np.frombuffer(buffer, np.uint8).reshape(
            image.height(), image.width(), 4
        )
        inked = pixels[..., 3] > 40
        if not inked.any():
            return None
        rows = np.where(inked.any(axis=1))[0]
        columns = np.where(inked.any(axis=0))[0]
        return float(columns.min()), float(rows.min())
    except Exception:
        return None


def zoom_map_func(canvas_instance, event):
    """
    Handle scroll-wheel zooming on the map axis

    Parameters
    ----------
    canvas_instance : object
        Canvas instance
    event : matplotlib.backend_bases.MouseEvent
        Scroll event providing mouse position, scroll direction, and axis info
    """

    if event.inaxes == canvas_instance.plot_axes["map"]:
        # lock canvas drawing if can, else return
        if canvas_instance.figure.canvas.widgetlock.locked():
            if not canvas_instance.figure.canvas.widgetlock.isowner(
                canvas_instance.zoom_map_event
            ):
                return None
        else:
            canvas_instance.figure.canvas.widgetlock(canvas_instance.zoom_map_event)

        # get the current x and y limits
        current_xlim = canvas_instance.plot_axes["map"].get_xlim()
        current_ylim = canvas_instance.plot_axes["map"].get_ylim()

        # get position of cursor
        xdata = event.xdata
        ydata = event.ydata
        base_scale = canvas_instance.plot_characteristics["map"]["base_scale"]

        if event.button == "up":
            # deal with zoom in
            scale_factor = base_scale
        elif event.button == "down":
            # deal with zoom out
            scale_factor = 1 / base_scale
        else:
            # exceptions
            scale_factor = 1

        if event.button == "up" or event.button == "down":
            # set new limits
            canvas_instance.plot_axes["map"].set_xlim(
                [
                    xdata - (xdata - current_xlim[0]) / scale_factor,
                    xdata + (current_xlim[1] - xdata) / scale_factor,
                ]
            )
            canvas_instance.plot_axes["map"].set_ylim(
                [
                    ydata - (ydata - current_ylim[0]) / scale_factor,
                    ydata + (current_ylim[1] - ydata) / scale_factor,
                ]
            )

            # save map extent (in data coords)
            canvas_instance.read_instance.map_extent = get_map_extent(canvas_instance)

            # re-derive automatic marker size/opacity for the new zoom
            # level (a no-op if automatic sizing is off)
            canvas_instance.apply_automatic_marker_style()

            # draw changes
            canvas_instance.figure.canvas.draw_idle()

            # update buttons (previous-forward) history
            canvas_instance.read_instance.navi_toolbar.push_current()
            canvas_instance.read_instance.navi_toolbar.set_history_buttons()

        # unlock canvas drawing
        if canvas_instance.figure.canvas.widgetlock.isowner(
            canvas_instance.zoom_map_event
        ):
            canvas_instance.figure.canvas.widgetlock.release(
                canvas_instance.zoom_map_event
            )

    return None


def picker_block_func(canvas_instance, event):
    """
    Enable or disable legend picking depending on where the click occurs

    Parameters
    ----------
    canvas_instance : object
        Canvas instance
    event : matplotlib.backend_bases.MouseEvent
        Mouse event used to determine which axis was clicked
    """

    if event.inaxes == canvas_instance.plot_axes["legend"]:
        # unblock legend picker in legend
        canvas_instance.lock_legend_pick = False

    else:
        # block legend picker
        canvas_instance.lock_legend_pick = True

    return None


def legend_picker_func(canvas_instance, event):
    """
    Handle clicks on legend items to toggle visibility of plotted data

    Parameters
    ----------
    canvas_instance : object
        Canvas instance
    event : matplotlib.backend_bases.PickEvent
        Pick event providing the clicked legend artist
    """

    # pick_event fires for any pickable artist in the figure, not just the
    # legend (the map's station scatter has its own picker), so ignore
    # anything that isn't a legend text
    if not isinstance(event.artist, Text):
        return None

    # get legend label information - gid carries the real data label
    # regardless of what's actually displayed (see get_display_label() in
    # plotting.py), falling back to the displayed text itself if for any
    # reason gid isn't set
    legend_label = event.artist
    data_label = legend_label.get_gid() or legend_label.get_text()

    # double-click renames the legend/display text for this data label,
    # instead of toggling its visibility
    if event.mouseevent.dblclick:
        # matplotlib fires a normal (non-double) pick_event for the *first*
        # click of a double-click too, which would otherwise have already
        # queued a toggle below - cancel it so double-clicking to rename
        # doesn't also hide that data label's plots until clicked again
        pending_timer = getattr(canvas_instance, "_pending_legend_toggle_timer", None)
        if pending_timer is not None:
            pending_timer.stop()
            canvas_instance._pending_legend_toggle_timer = None
        rename_legend_label(canvas_instance, legend_label, data_label)
        return None

    # defer the single-click toggle by the system's double-click interval, in
    # case a second click arrives and this turns out to be the first half of a
    # double-click - stopped above if so
    timer = QtCore.QTimer()
    timer.setSingleShot(True)
    timer.timeout.connect(
        lambda: _toggle_legend_visibility(canvas_instance, legend_label, data_label)
    )
    canvas_instance._pending_legend_toggle_timer = timer
    timer.start(QApplication.instance().doubleClickInterval())

    return None


def _toggle_legend_visibility(canvas_instance, legend_label, data_label):
    """
    Show/hide a data label's plotted elements - the actual single-click
    legend behaviour, called after legend_picker_func()'s short debounce
    confirms the click wasn't the first half of a double-click.

    Parameters
    ----------
    canvas_instance : object
        Canvas instance
    legend_label : matplotlib.text.Text
        The clicked legend text artist.
    data_label : str
        The data label's real identifier (from legend_label's gid - see
        legend_picker_func()).
    """

    if not canvas_instance.lock_legend_pick:
        if canvas_instance.plot_elements:
            # lock legend pick
            canvas_instance.lock_legend_pick = True

            # the legend drops the ' (gridded)' suffix when only the gridded version is
            # loaded (the square handle already marks it), so map the text back to the data label
            if data_label not in canvas_instance.read_instance.data_labels:
                gridded_label = "{} (gridded)".format(data_label)
                if gridded_label in canvas_instance.read_instance.data_labels:
                    data_label = gridded_label

            if data_label not in canvas_instance.plot_elements["data_labels_active"]:
                visible = True
                # put observations label always first in pop-ups on hover
                if data_label == canvas_instance.read_instance.observations_data_label:
                    canvas_instance.plot_elements["data_labels_active"].insert(
                        0, data_label
                    )
                # put model labels in the same order as in the legend
                else:
                    canvas_instance.plot_elements["data_labels_active"].insert(
                        list(canvas_instance.read_instance.experiments.values()).index(
                            data_label
                        )
                        + 1,
                        data_label,
                    )
            else:
                visible = False
                canvas_instance.plot_elements["data_labels_active"].remove(data_label)

            # iterate through plot types stored in plot_elements (if have selected stations)
            if len(canvas_instance.relative_selected_station_inds) > 0:
                for plot_type in canvas_instance.plot_elements:
                    if plot_type not in [
                        "data_labels_active",
                        "metadata",
                        "map",
                        "heatmap",
                        "table",
                        "statsummary",
                        "boxplot",
                    ]:
                        # get active (absolute / bias)
                        active = canvas_instance.plot_elements[plot_type]["active"]

                        # change visibility of plot elements (if data label in plot elements dictionary)
                        if (
                            data_label
                            in canvas_instance.plot_elements[plot_type][active]
                        ):
                            for element_type in canvas_instance.plot_elements[
                                plot_type
                            ][active][data_label]:
                                for plot_element in canvas_instance.plot_elements[
                                    plot_type
                                ][active][data_label][element_type]:
                                    if visible:
                                        plot_element.set_visible(True)
                                    else:
                                        plot_element.set_visible(False)
                        
                        # remake plot if data label is not within active
                        # example of when this happens:
                        # 1. User picks label to remove and plots update
                        # 2. User changes plot type in one position
                        # 3. User picks label to add back and plots update
                        # 4. New plot from change in step 2 does not have data label in active
                        elif visible:
                            canvas_instance.update_associated_active_dashboard_plot(
                                plot_type
                            )

                    # plots that are entirely remade on legend interaction
                    # (only if still on the dashboard)
                    elif (plot_type in ["statsummary", "heatmap", "table"]) and (
                        plot_type in canvas_instance.read_instance.dashboard_plots
                    ):
                        canvas_instance.update_associated_active_dashboard_plot(
                            plot_type
                        )

                # the boxplot's categories - position, spacing and tick
                # labels alike - depend on which data labels are currently
                # shown, so it is redrawn from scratch here rather than
                # having the hidden one's box merely toggled invisible in
                # place, which left its own tick and label behind (see
                # make_boxplot() in plotting.py)
                if "boxplot" in canvas_instance.read_instance.dashboard_plots:
                    canvas_instance.update_associated_active_dashboard_plot("boxplot")

            # change font weight of label
            legend_label._fontproperties = canvas_instance.legend.get_texts()[
                0
            ]._fontproperties.copy()
            if visible:
                legend_label.set_fontweight("bold")
            else:
                legend_label.set_fontweight("regular")

            # draw changes
            canvas_instance.figure.canvas.draw_idle()

            # unlock legend pick
            canvas_instance.lock_legend_pick = False

    return None


def rename_legend_label(canvas_instance, legend_label, data_label):
    """
    Edit a data label's display name in place, overlaying a QLineEdit on top of
    the double-clicked legend text - Enter or clicking away commits, Escape
    cancels. The new name is shown in the legend and any other plot drawing data
    labels as text (see get_display_label() in plot_aux.py), but data_label
    itself, the real identifier used for data selection and style lookups, is
    never touched. The override is cleared by emptying the field, and by the
    next data load.

    Parameters
    ----------
    canvas_instance : object
        Canvas instance
    legend_label : matplotlib.text.Text
        The double-clicked legend text artist, used to position the editor
        directly over it.
    data_label : str
        The data label's real identifier (from legend_label's gid - see
        legend_picker_func()).
    """

    read_instance = canvas_instance.read_instance
    current_display = read_instance.legend_label_overrides.get(data_label, data_label)

    # the QLineEdit captures keystrokes, cursor and selection, and draws the
    # text itself while the matplotlib label is hidden - see the note on
    # editor.setFont() below for why Qt draws both rather than matplotlib
    figure_canvas = canvas_instance.figure.canvas
    renderer = figure_canvas.get_renderer()
    bbox = legend_label.get_window_extent(renderer)
    dpi_ratio = figure_canvas.devicePixelRatioF()
    fig_height = canvas_instance.figure.bbox.height
    figure_dpi = canvas_instance.figure.dpi
    # the legend's Text is anchored left/baseline, so its position is exactly
    # the pen origin matplotlib drew from - a better reference than the ink
    # bounding box, which shifts with whichever letters the label contains
    # and put the editor slightly down and to the right of the label
    pen_x, baseline_y = legend_label.get_transform().transform(
        legend_label.get_position()
    )
    x = pen_x / dpi_ratio
    mpl_baseline_from_top = (fig_height - baseline_y) / dpi_ratio

    # match the concrete font matplotlib resolves to, then scale its point
    # size so Qt's rendered width of this exact string agrees with
    # matplotlib's - the caret is positioned from Qt's own glyph advances, so
    # a narrower font lands it short of where the visible text ends
    font_properties = legend_label.get_fontproperties()
    editor_font = _qt_font_matching(font_properties)
    editor_font.setBold(font_properties.get_weight() in ("bold", "heavy", 700, 800, 900))
    editor_font.setItalic(font_properties.get_style() in ("italic", "oblique"))

    # size the editor's font by matching its rendered width to matplotlib's
    # for this exact string. As _qt_font_matching() has Qt using the same
    # font file, the two agree on each glyph rather than merely the total,
    # which is what the caret position depends on
    mpl_width = bbox.width / dpi_ratio
    declared_size = font_properties.get_size()
    # a legend label is always ordinary UI-sized text, so anything outside
    # this range is a bad measurement - dpi and device pixel ratio can both
    # be stale right after the window moves to a differently scaled screen
    MIN_EDITOR_PIXELS, MAX_EDITOR_PIXELS = 6, 40

    nominal_size = int(round(declared_size * figure_dpi / 72.0 / max(dpi_ratio, 0.1)))
    nominal_size = min(max(nominal_size, MIN_EDITOR_PIXELS), MAX_EDITOR_PIXELS)
    pixel_size = _calibrate_editor_font(
        editor_font,
        current_display,
        renderer,
        font_properties,
        dpi_ratio,
        nominal_size,
        MIN_EDITOR_PIXELS,
        MAX_EDITOR_PIXELS,
        float(figure_canvas.logicalDpiY()),
    )

    original_text = legend_label.get_text()

    editor = LegendInlineEditor(figure_canvas)
    editor.setText(current_display)
    editor.setFont(editor_font)
    editor.setFrame(False)
    editor.setTextMargins(0, 0, 0, 0)
    # the editor draws its own text, in the legend's colour, and the
    # matplotlib label is hidden while it does. Qt drawing both the text and
    # the caret is the only way the two cannot disagree - the caret sits
    # between the letters by construction rather than by calibration. The
    # size comes from _calibrate_editor_font(), fitted to the width
    # matplotlib measures for this exact string
    editor.setFont(editor_font)

    # height comes after the match, since that is what settles the final
    # font size. Bounded by that size rather than by any measured bbox -
    # deriving it from a measurement that may itself be wrong is no
    # protection, which is how the runaway editor came back once before.
    widget_height = QtGui.QFontMetricsF(editor_font).height()
    widget_height = min(max(widget_height, MIN_EDITOR_PIXELS), pixel_size * 3)

    editor_colour = QtGui.QColor(get_hex_code(legend_label.get_color()))
    editor.setStyleSheet(
        "QLineEdit {"
        "  border: none; background: transparent; padding: 0;"
        f"  color: rgba({editor_colour.red()}, {editor_colour.green()}, "
        f"{editor_colour.blue()}, {_EDITOR_INK_MATCH});"
        "}"
    )

    def editor_width_for(text):
        """
        Get the width the editor needs to hold the given text. Qt will not put
        the caret past the right-hand edge of the widget, so a fixed width also
        caps how far into the text the caret can be placed - sizing from the
        text itself, with room for a few more characters, removes that limit.

        Parameters
        ----------
        text : str
            Text the editor has to hold

        Returns
        -------
        int
            Width in pixels
        """

        metrics = QtGui.QFontMetricsF(editor_font)
        return int(round(metrics.horizontalAdvance(text or " ") + metrics.height() * 2))

    # Qt centres the text line vertically in the widget, so its baseline
    # sits this far below the widget's top - line the two baselines up
    # rather than guessing from box centres.
    editor_metrics = QtGui.QFontMetricsF(editor_font)
    qt_baseline_from_top = (
        widget_height + editor_metrics.ascent() - editor_metrics.descent()
    ) / 2

    # keep the editor wholly inside the canvas whatever the measurements
    # said - the last line of defence against a stale bbox or pixel ratio
    # putting it somewhere absurd
    canvas_width = max(figure_canvas.width(), 1)
    canvas_height = max(figure_canvas.height(), 1)
    editor_x = int(round(min(max(x, 0), canvas_width - 1)))
    editor_y = int(round(mpl_baseline_from_top - qt_baseline_from_top))
    editor_y = int(min(max(editor_y, 0), canvas_height - 1))
    editor_width = min(editor_width_for(current_display), canvas_width - editor_x)
    editor.setGeometry(editor_x, editor_y, editor_width, int(round(widget_height)))

    # with the size settled, line the editor's own ink up horizontally with
    # the ink matplotlib drew, absorbing the widget's internal text margin
    ink_offset = _editor_ink_offset(editor)
    if ink_offset is not None:
        ink_dx, _ = ink_offset
        target_ink_x = bbox.x0 / dpi_ratio
        editor_x = int(round(min(max(target_ink_x - ink_dx, 0), canvas_width - 1)))
        editor_width = min(editor_width_for(current_display), canvas_width - editor_x)
        editor.setGeometry(editor_x, editor_y, editor_width, int(round(widget_height)))

    # vertically it is the baselines that are lined up, not the ink. A text's
    # extent in matplotlib is reported from the font's metrics rather than
    # from the glyphs the string actually holds, so its top sits at the
    # ascender line whether or not anything reaches it - matching it to ink
    # lifted a name of short letters ("cams") by the height of the ascenders
    # it does not have. The caret's own box gives Qt's line position, and is
    # the same whatever the letters, so the two agree for any name
    caret = editor.cursorRect()
    qt_baseline_from_top = caret.top() + QtGui.QFontMetricsF(editor_font).ascent()
    editor_y = int(
        round(
            min(max(mpl_baseline_from_top - qt_baseline_from_top, 0), canvas_height - 1)
        )
    )
    editor.move(editor.x(), editor_y)
    editor.show()
    editor.setFocus()
    # not selectAll() - an active selection has no blinking caret, and as the
    # selection highlight is styled transparent above, a full selection left
    # nothing visible until an arrow key collapsed it back to a caret
    editor.end(False)

    # keep a reference so PyQt doesn't garbage-collect the Python wrapper
    # out from under a still-alive (Qt-parented) widget before it's used
    canvas_instance._legend_inline_editor = editor

    # the label is hidden for the edit and the canvas redrawn once without
    # it, so the editor's text is the only rendering of the name on screen -
    # nothing to keep in step per keystroke, and no redraw while typing
    legend_label.set_visible(False)
    figure_canvas.draw()

    def sync_preview(new_text):
        # only the widget's width needs maintaining, so the caret can
        # always reach the end of what has been typed (editor_width_for())
        editor.resize(
            min(editor_width_for(new_text), canvas_width - editor_x), editor.height()
        )

    editor.textChanged.connect(sync_preview)

    # editingFinished fires on Enter, but clicking elsewhere on the canvas is
    # handled by matplotlib's own pick machinery rather than Qt
    # click-to-focus, so the editor doesn't reliably lose focus - hence the
    # commit_filter below. This guard keeps those paths from running twice
    handled = {"done": False}

    def cleanup():
        editor.textChanged.disconnect(sync_preview)
        # whichever way the edit ends, the hidden artist has to come back
        # - update_legend() rebuilds the legend on commit, but nothing
        # does on cancel
        legend_label.set_visible(True)
        QApplication.instance().removeEventFilter(commit_filter)
        editor.deleteLater()

    def commit():
        if handled["done"]:
            return
        handled["done"] = True
        cleanup()

        # Providentia logo busy cursor, same as every other action in the
        # app that takes a perceptible moment - see set_cursor()/
        # unset_cursor() in dashboard/components/cursor.py
        read_instance.cursor_function = set_cursor(
            read_instance.cursor_function, "rename_legend_label"
        )
        # force the cursor change to paint before the work below restores it,
        # as the set+unset can otherwise happen within one event loop pass.
        # ExcludeUserInputEvents so this pump cannot process a fresh click
        QtCore.QCoreApplication.processEvents(QtCore.QEventLoop.ExcludeUserInputEvents)

        new_text = editor.text().strip()
        if (not new_text) or (new_text == data_label):
            read_instance.legend_label_overrides.pop(data_label, None)
        else:
            read_instance.legend_label_overrides[data_label] = new_text

        # update_legend() rebuilds the legend from scratch (new Text
        # objects), so the live-edited legend_label above is discarded
        # rather than needing to be reset here
        canvas_instance.update_legend()

        # a rename doesn't touch any underlying data or selection, and
        # statsummary's table and the boxplot's category labels are the only
        # other places a display label appears - the broader
        # update_associated_dashboard_plots() re-fetches station data
        # and redraws every active plot, which felt slow. The boxplot redraw
        # also re-decides whether its labels now fit (see
        # fit_xticklabels()), as a new name can be shorter or longer
        # than the one it last measured
        for plot_type in ("statsummary", "table", "boxplot", "heatmap"):
            if plot_type in read_instance.dashboard_plots:
                canvas_instance.update_associated_active_dashboard_plot(plot_type)

        # draw(), not draw_idle(): a deferred repaint lands after the
        # cursor below has been restored, leaving the slow part of the
        # rename showing the plain pointer instead of the Providentia one
        canvas_instance.figure.canvas.draw()

        unset_cursor(read_instance.cursor_function, "rename_legend_label")

    def cancel():
        if handled["done"]:
            return
        handled["done"] = True
        cleanup()
        # nothing rebuilds the legend on cancel, so put the original text
        # back rather than leaving whatever was last typed on screen
        legend_label.set_text(original_text)
        canvas_instance.figure.canvas.draw_idle()

    editor.editingFinished.connect(commit)
    editor.escapePressed.connect(cancel)

    commit_filter = LegendEditorCommitFilter(editor, commit)
    QApplication.instance().installEventFilter(commit_filter)

    return None
