""" Legend: the dashboard's legend, whose labels hide and show their data or are renamed in place """

import copy
from functools import partial

from matplotlib import font_manager
from matplotlib.text import Text
import numpy as np
from PyQt5 import QtCore, QtGui, QtWidgets
from PyQt5.QtWidgets import QApplication

from ...plotting.plot_aux import get_hex_code


class LegendInlineEditor(QtWidgets.QLineEdit):
    """
    Small QLineEdit overlaid directly on top of a matplotlib legend label
    for in-place renaming (see Legend.rename_label()), instead of a
    separate pop-up dialog.

    QLineEdit already emits editingFinished on both Enter and losing focus,
    which covers "commit"; it has no equivalent for "cancel", so this adds
    an escapePressed signal for that.
    """

    escapePressed = QtCore.pyqtSignal()

    def keyPressEvent(self, event):
        """
        Emit escapePressed on the Escape key, otherwise behave as normal.

        Parameters
        ----------
        event : QKeyEvent
            The key press event.
        """

        if event.key() == QtCore.Qt.Key_Escape:
            self.escapePressed.emit()
        else:
            super(LegendInlineEditor, self).keyPressEvent(event)


class LegendEditorCommitFilter(QtCore.QObject):
    """
    Installed application-wide for the lifetime of a LegendInlineEditor -
    a click landing anywhere other than the editor itself commits the
    rename, the same as pressing Enter. Needed because the editor sits
    over a matplotlib canvas: clicking elsewhere on that canvas is handled
    by matplotlib's own pick/event machinery rather than normal Qt
    click-to-focus, so the editor doesn't reliably lose focus (and
    therefore never emits editingFinished) just from clicking away.
    """

    def __init__(self, editor, on_outside_press):
        """Initialise class

        Parameters
        ----------
        editor : LegendInlineEditor
            The editor this filter is guarding - a press delivered to any
            other widget counts as "outside".
        on_outside_press : callable
            Called (no arguments) the first time a press outside the
            editor is observed.
        """

        super(LegendEditorCommitFilter, self).__init__(editor)
        self.editor = editor
        self.on_outside_press = on_outside_press

    def eventFilter(self, obj, event):
        """
        Watch every mouse press/double-click application-wide, triggering the
        commit callback for anything not delivered to the editor itself.

        Parameters
        ----------
        obj : QtCore.QObject
            Object the event was delivered to
        event : QtCore.QEvent
            Event being filtered

        Returns
        -------
        bool
            Always False, as this only observes and never consumes the event
        """

        if event.type() in (QtCore.QEvent.MouseButtonPress, QtCore.QEvent.MouseButtonDblClick):
            if obj is not self.editor:
                self.on_outside_press()
        return False


class Legend:
    """
    The dashboard's legend: drawn by update(), a click on a label hides or
    shows that label's data, a double-click renames it in place.
    """

    def __init__(self, canvas_instance):
        """
        Initialise the legend, not drawn yet

        Parameters
        ----------
        canvas_instance : object
            Canvas instance
        """

        self.canvas_instance = canvas_instance

        # the matplotlib legend, made by update()
        self.matplotlib_legend = None

        # Qt font families registered from matplotlib's own font files, keyed
        # by file path - see _qt_font_matching(). Registering the same file
        # twice is harmless but pointless, and the lookup happens on every
        # legend rename.
        self.registered_font_families = {}

    @staticmethod
    def get_display_label(read_instance, data_label):
        """
        Get the text to actually show for a data label (legend, statsummary),
        applying any per-session rename set via double-clicking a legend entry
        (see pick() and rename_label()).

        data_label itself - the real identifier used for data selection,
        colour/style lookups, and everywhere else a data label is matched by
        value - is never touched by this; only what gets drawn as text. That's
        also why this doesn't affect the model pop-up menu, which shows
        data_label directly rather than going through this function.

        Parameters
        ----------
        read_instance : object
            Instance of class Dashboard (or Report/Library, where this is
            always a no-op - legend_label_overrides is dashboard-only, reset on
            every data load, and never set outside the live dashboard session).
        data_label : str
            The data label's real identifier.

        Returns
        -------
        str
            data_label, or its override if one is set.
        """

        return getattr(read_instance, "legend_label_overrides", {}).get(
            data_label, data_label
        )

    def update(self):
        """
        Draw the legend, its labels pickable to hide/show or rename their data
        """

        # create legend element handles
        legend_plot_characteristics = self.canvas_instance.plotting.make_legend_handles(
            copy.deepcopy(self.canvas_instance.plot_characteristics["legend"]),
            map_grid_lead_days=self.canvas_instance.get_map_grid_lead_days(),
        )

        # plot legend
        self.matplotlib_legend = self.canvas_instance.plot_axes["legend"].legend(
            **legend_plot_characteristics["plot"],
            prop=legend_plot_characteristics["prop"],
        )

        # setup element picker in legend, and clip legend text to axis bounds.
        # gid carries the real data label through, independent of the display
        # text - matplotlib doesn't preserve a gid set on the handles passed
        # into legend(), so it is redone here on the legend's own text
        for legend_label, data_label in zip(
            self.matplotlib_legend.texts, legend_plot_characteristics["data_labels_ordered"]
        ):
            legend_label.set_gid(data_label)
            legend_label.set_picker(True)

            # a label whose data has been clicked off is drawn in regular
            # weight rather than bold (see toggle_visibility()), and
            # this builds the legend afresh - so without putting that back,
            # anything hidden returns looking as though it were showing,
            # which a rename did every time it rebuilt the legend
            active_labels = self.canvas_instance.plot_elements.get("data_labels_active")
            if (active_labels is not None) and (data_label not in active_labels):
                legend_label.set_fontweight("regular")

        return None

    def pick(self, event):
        """
        Handle clicks on legend items to toggle visibility of plotted data

        Parameters
        ----------
        event : matplotlib.backend_bases.PickEvent
            Pick event providing the clicked legend artist
        """

        # pick_event fires for any pickable artist in the figure, not just the
        # legend (the map's station scatter has its own picker), so ignore
        # anything that isn't a legend text
        if not isinstance(event.artist, Text):
            return None

        # get legend label information - gid carries the real data label
        # regardless of what's actually displayed (see get_display_label()),
        # falling back to the displayed text itself if for any reason gid
        # isn't set
        legend_label = event.artist
        data_label = legend_label.get_gid() or legend_label.get_text()

        # double-click renames the legend/display text for this data label,
        # instead of toggling its visibility
        if event.mouseevent.dblclick:
            # matplotlib fires a normal (non-double) pick_event for the *first*
            # click of a double-click too, which would otherwise have already
            # queued a toggle below - cancel it so double-clicking to rename
            # doesn't also hide that data label's plots until clicked again
            pending_timer = getattr(
                self.canvas_instance, "_pending_legend_toggle_timer", None
            )
            if pending_timer is not None:
                pending_timer.stop()
                self.canvas_instance._pending_legend_toggle_timer = None
            self.rename_label(legend_label, data_label)
            return None

        # defer the single-click toggle by the system's double-click interval, in
        # case a second click arrives and this turns out to be the first half of a
        # double-click - stopped above if so
        timer = QtCore.QTimer()
        timer.setSingleShot(True)
        timer.timeout.connect(partial(self.toggle_visibility, legend_label, data_label))
        self.canvas_instance._pending_legend_toggle_timer = timer
        timer.start(QApplication.instance().doubleClickInterval())

        return None

    def block_pick(self, event):
        """
        Enable or disable legend picking depending on where the click occurs

        Parameters
        ----------
        event : matplotlib.backend_bases.MouseEvent
            Mouse event used to determine which axis was clicked
        """

        if event.inaxes == self.canvas_instance.plot_axes["legend"]:
            # unblock legend picker in legend
            self.canvas_instance.lock_legend_pick = False

        else:
            # block legend picker
            self.canvas_instance.lock_legend_pick = True

        return None

    def toggle_visibility(self, legend_label, data_label):
        """
        Show/hide a data label's plotted elements - the actual single-click
        legend behaviour, called after pick()'s short debounce
        confirms the click wasn't the first half of a double-click.

        Parameters
        ----------
        legend_label : matplotlib.text.Text
            The clicked legend text artist.
        data_label : str
            The data label's real identifier (from legend_label's gid - see
            pick()).
        """

        if not self.canvas_instance.lock_legend_pick:
            if self.canvas_instance.plot_elements:
                # lock legend pick
                self.canvas_instance.lock_legend_pick = True

                # the legend drops the ' (gridded)' suffix when only the gridded version is
                # loaded (the square handle already marks it), so map the text back to the data label
                if data_label not in self.canvas_instance.read_instance.data_labels:
                    gridded_label = "{} (gridded)".format(data_label)
                    if gridded_label in self.canvas_instance.read_instance.data_labels:
                        data_label = gridded_label

                if data_label not in self.canvas_instance.plot_elements["data_labels_active"]:
                    visible = True
                    # put observations label always first in pop-ups on hover
                    if data_label == self.canvas_instance.read_instance.observations_data_label:
                        self.canvas_instance.plot_elements["data_labels_active"].insert(
                            0, data_label
                        )
                    # put model labels in the same order as in the legend
                    else:
                        self.canvas_instance.plot_elements["data_labels_active"].insert(
                            list(self.canvas_instance.read_instance.experiments.values()).index(
                                data_label
                            )
                            + 1,
                            data_label,
                        )
                else:
                    visible = False
                    self.canvas_instance.plot_elements["data_labels_active"].remove(data_label)

                # iterate through plot types stored in plot_elements (if have selected stations)
                if len(self.canvas_instance.relative_selected_station_inds) > 0:
                    for plot_type in self.canvas_instance.plot_elements:
                        if plot_type not in [
                            "data_labels_active",
                            "metadata",
                            "map",
                            "heatmap",
                            "table",
                            "statsummary",
                            "boxplot",
                            "contingencytable",
                        ]:
                            # get active (absolute / bias)
                            active = self.canvas_instance.plot_elements[plot_type]["active"]

                            # change visibility of plot elements (if data label in plot elements dictionary)
                            if (
                                data_label
                                in self.canvas_instance.plot_elements[plot_type][active]
                            ):
                                for element_type in self.canvas_instance.plot_elements[
                                    plot_type
                                ][active][data_label]:
                                    for plot_element in self.canvas_instance.plot_elements[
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
                                self.canvas_instance.update_associated_active_dashboard_plot(
                                    plot_type
                                )

                        # plots that are entirely remade on legend interaction
                        # (only if still on the dashboard)
                        elif (plot_type in ["statsummary", "heatmap", "table", "contingencytable"]) and (
                            plot_type in self.canvas_instance.read_instance.dashboard_plots
                        ):
                            self.canvas_instance.update_associated_active_dashboard_plot(
                                plot_type
                            )

                    # the boxplot's categories - position, spacing and tick
                    # labels alike - depend on which data labels are currently
                    # shown, so it is redrawn from scratch here rather than
                    # having the hidden one's box merely toggled invisible in
                    # place, which left its own tick and label behind (see
                    # BoxplotMatplotlib.make_boxplot() in plotting/engines/matplotlib/plots/boxplot.py)
                    if "boxplot" in self.canvas_instance.read_instance.dashboard_plots:
                        self.canvas_instance.update_associated_active_dashboard_plot("boxplot")

                # change font weight of label
                legend_label._fontproperties = self.matplotlib_legend.get_texts()[
                    0
                ]._fontproperties.copy()
                if visible:
                    legend_label.set_fontweight("bold")
                else:
                    legend_label.set_fontweight("regular")

                # draw changes
                self.canvas_instance.figure.canvas.draw_idle()

                # unlock legend pick
                self.canvas_instance.lock_legend_pick = False

        return None

    def rename_label(self, legend_label, data_label):
        """
        Edit a data label's display name in place, overlaying a QLineEdit on top of
        the double-clicked legend text - Enter or clicking away commits, Escape
        cancels. The new name is shown in the legend and any other plot drawing data
        labels as text (see get_display_label()), but data_label
        itself, the real identifier used for data selection and style lookups, is
        never touched. The override is cleared by emptying the field, and by the
        next data load.

        Parameters
        ----------
        legend_label : matplotlib.text.Text
            The double-clicked legend text artist, used to position the editor
            directly over it.
        data_label : str
            The data label's real identifier (from legend_label's gid - see
            pick()).
        """

        read_instance = self.canvas_instance.read_instance
        current_display = read_instance.legend_label_overrides.get(data_label, data_label)

        # the QLineEdit captures keystrokes, cursor and selection, and draws the
        # text itself while the matplotlib label is hidden - see the note on
        # editor.setFont() below for why Qt draws both rather than matplotlib
        figure_canvas = self.canvas_instance.figure.canvas
        renderer = figure_canvas.get_renderer()
        bbox = legend_label.get_window_extent(renderer)
        dpi_ratio = figure_canvas.devicePixelRatioF()
        fig_height = self.canvas_instance.figure.bbox.height
        figure_dpi = self.canvas_instance.figure.dpi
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
        editor_font = self._qt_font_matching(font_properties)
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
        pixel_size = self._calibrate_editor_font(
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

        # drawn at 0.78 opacity - Qt rasterises the same font at the same size
        # about 15% heavier than matplotlib's Agg, and heavier again on macOS.
        # Lower this if the text reads heavier than the label
        editor_colour = QtGui.QColor(get_hex_code(legend_label.get_color()))
        editor.setStyleSheet(
            "QLineEdit {"
            "  border: none; background: transparent; padding: 0;"
            f"  color: rgba({editor_colour.red()}, {editor_colour.green()}, "
            f"{editor_colour.blue()}, 0.78);"
            "}"
        )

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
        editor_width = min(
            LegendLabelRename.editor_width_for(editor_font, current_display),
            canvas_width - editor_x,
        )
        editor.setGeometry(editor_x, editor_y, editor_width, int(round(widget_height)))

        # with the size settled, line the editor's own ink up horizontally with
        # the ink matplotlib drew, absorbing the widget's internal text margin
        ink_offset = self._editor_ink_offset(editor)
        if ink_offset is not None:
            ink_dx, _ = ink_offset
            target_ink_x = bbox.x0 / dpi_ratio
            editor_x = int(round(min(max(target_ink_x - ink_dx, 0), canvas_width - 1)))
            editor_width = min(
                LegendLabelRename.editor_width_for(editor_font, current_display),
                canvas_width - editor_x,
            )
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
        self.canvas_instance._legend_inline_editor = editor

        # the label is hidden for the edit and the canvas redrawn once without
        # it, so the editor's text is the only rendering of the name on screen -
        # nothing to keep in step per keystroke, and no redraw while typing
        legend_label.set_visible(False)
        figure_canvas.draw()

        # from here on the edit keeps its own state, so that a late signal from
        # an editor already closed acts on its own, finished, rename
        LegendLabelRename(
            self, editor, editor_font, legend_label, data_label, original_text,
            canvas_width, editor_x,
        )

        return None

    def _qt_font_matching(self, font_properties):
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

        family = self.registered_font_families.get(font_path) if font_path else None
        if font_path and family is None:
            try:
                font_id = QtGui.QFontDatabase.addApplicationFont(font_path)
                families = QtGui.QFontDatabase.applicationFontFamilies(font_id)
                family = families[0] if families else None
            except Exception:
                family = None
            self.registered_font_families[font_path] = family

        if family is None:
            # nothing loadable - fall back to the declared family name, which
            # is the best guess available and what this did before
            declared = font_properties.get_family()
            family = declared[0] if declared else ""

        return QtGui.QFont(family)

    @staticmethod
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

        target_pixels = min(max(float(nominal_size), min_size), max_size)
        Legend._set_font_pixel_size(editor_font, target_pixels, logical_dpi)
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
            Legend._set_font_pixel_size(editor_font, target_pixels, logical_dpi)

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

    @staticmethod
    def _set_font_pixel_size(editor_font, logical_pixels, logical_dpi):
        """
        Set the font's size from a height in logical pixels, as a fractional
        point size: setPixelSize only takes an integer.

        Parameters
        ----------
        editor_font : QtGui.QFont
            Font to size
        logical_pixels : float
            Wanted height, in logical pixels
        logical_dpi : float
            The widget's logical vertical DPI
        """

        editor_font.setPointSizeF(max(logical_pixels, 1.0) * 72.0 / logical_dpi)

        return None

    @staticmethod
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


class LegendLabelRename:
    """
    One rename of a legend label in progress, from the double-click to Enter,
    a click away or Escape. It keeps that edit's state, so that a signal an
    editor sends after its edit has ended (Qt emits editingFinished when the
    widget loses focus or is deleted) reaches its own, finished, rename.
    """

    def __init__(
        self, legend, editor, editor_font, legend_label, data_label,
        original_text, canvas_width, editor_x,
    ):
        """
        Keep the edit's state and connect the editor's signals.

        Parameters
        ----------
        legend : Legend
            The legend being edited
        editor : LegendInlineEditor
            The editor, shown over the label
        editor_font : QtGui.QFont
            The editor's font
        legend_label : matplotlib.text.Text
            The legend text being renamed, hidden while it is edited
        data_label : str
            The data label's real identifier
        original_text : str
            The label's text before the edit
        canvas_width : int
            Width of the canvas, which the editor is kept within
        editor_x : int
            The editor's left edge
        """

        self.legend = legend
        self.editor = editor
        self.editor_font = editor_font
        self.legend_label = legend_label
        self.data_label = data_label
        self.original_text = original_text
        self.canvas_width = canvas_width
        self.editor_x = editor_x

        self.editor.textChanged.connect(self.sync_preview)

        # editingFinished fires on Enter, but clicking elsewhere on the canvas is
        # handled by matplotlib's own pick machinery rather than Qt
        # click-to-focus, so the editor doesn't reliably lose focus - hence the
        # commit_filter below. This guard keeps those paths from running twice
        self.handled = False

        self.editor.editingFinished.connect(self.commit)
        self.editor.escapePressed.connect(self.cancel)

        self.commit_filter = LegendEditorCommitFilter(self.editor, self.commit)
        QApplication.instance().installEventFilter(self.commit_filter)

    @staticmethod
    def editor_width_for(editor_font, text):
        """
        Get the width the editor needs to hold the given text. Qt will not put
        the caret past the right-hand edge of the widget, so a fixed width also
        caps how far into the text the caret can be placed - sizing from the
        text itself, with room for a few more characters, removes that limit.

        Parameters
        ----------
        editor_font : QtGui.QFont
            The editor's font
        text : str
            Text the editor has to hold

        Returns
        -------
        int
            Width in pixels
        """

        metrics = QtGui.QFontMetricsF(editor_font)
        return int(round(metrics.horizontalAdvance(text or " ") + metrics.height() * 2))

    def sync_preview(self, new_text):
        """
        Keep the editor wide enough for the caret to reach the end of what
        has been typed (editor_width_for()).
        """

        width = min(
            self.editor_width_for(self.editor_font, new_text),
            self.canvas_width - self.editor_x,
        )
        self.editor.resize(width, self.editor.height())

        return None

    def cleanup(self):
        """
        End the edit, whichever way it ends: disconnect, show the label again
        and remove the editor and its click-away filter.
        """

        self.editor.textChanged.disconnect(self.sync_preview)
        # whichever way the edit ends, the hidden artist has to come back
        # - Legend.update() rebuilds the legend on commit, but nothing
        # does on cancel
        self.legend_label.set_visible(True)
        QApplication.instance().removeEventFilter(self.commit_filter)
        self.editor.deleteLater()

        return None

    def commit(self):
        """
        Apply the new name (Enter, or a click away from the editor) and redraw
        the legend and the plots that show the name.
        """

        if self.handled:
            return
        self.handled = True
        self.cleanup()

        canvas_instance = self.legend.canvas_instance
        read_instance = canvas_instance.read_instance

        # Providentia logo busy cursor, same as every other action in the
        # app that takes a perceptible moment - see Cursor in
        # dashboard/components/cursor.py
        read_instance.busy_cursor.set("rename_label")
        # force the cursor change to paint before the work below restores it,
        # as the set+unset can otherwise happen within one event loop pass.
        # ExcludeUserInputEvents so this pump cannot process a fresh click
        QtCore.QCoreApplication.processEvents(QtCore.QEventLoop.ExcludeUserInputEvents)

        new_text = self.editor.text().strip()
        if (not new_text) or (new_text == self.data_label):
            read_instance.legend_label_overrides.pop(self.data_label, None)
        else:
            read_instance.legend_label_overrides[self.data_label] = new_text

        # Legend.update() rebuilds the legend from scratch (new Text
        # objects), so the live-edited legend_label above is discarded
        # rather than needing to be reset here
        self.legend.update()

        # a rename doesn't touch any underlying data or selection, and
        # statsummary's table, the contingency table's model names and the
        # boxplot's category labels are the only other places a display label
        # appears - the broader
        # update_associated_dashboard_plots() re-fetches station data
        # and redraws every active plot, which felt slow. The boxplot redraw
        # also re-decides whether its labels now fit (see
        # fit_xticklabels()), as a new name can be shorter or longer
        # than the one it last measured
        # plots with the annotate option write the names in their annotation
        # box when drawn, so they are redrawn too
        for plot_type in read_instance.dashboard_plots:
            if (plot_type in ("statsummary", "table", "boxplot", "heatmap", "contingencytable")) or (
                "annotate" in canvas_instance.current_plot_options.get(plot_type, [])
            ):
                canvas_instance.update_associated_active_dashboard_plot(plot_type)

        # draw(), not draw_idle(): a deferred repaint lands after the
        # cursor below has been restored, leaving the slow part of the
        # rename showing the plain pointer instead of the Providentia one
        canvas_instance.figure.canvas.draw()

        read_instance.busy_cursor.unset("rename_label")

        return None

    def cancel(self):
        """
        Drop the edit (Escape) and put the original name back.
        """

        if self.handled:
            return
        self.handled = True
        self.cleanup()
        # nothing rebuilds the legend on cancel, so put the original text
        # back rather than leaving whatever was last typed on screen
        self.legend_label.set_text(self.original_text)
        self.legend.canvas_instance.figure.canvas.draw_idle()

        return None
