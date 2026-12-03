""" ValueSlider: Settings menu slider with its value, and its unit, shown to its right """

from PyQt5 import QtCore, QtWidgets

from ..formatting import formatting_dict, set_formatting

class ValueSlider(QtWidgets.QSlider):
    """
    Settings menu slider with its value, and its unit, shown to its right.

    The value follows the handle while it is dragged, although the plot is
    only redrawn once it is let go, so the value being moved to can be seen
    before it is applied. It also follows every other change of value,
    including those made in code with the slider's signals blocked (e.g. an
    automatic setting keeping the slider in step with what it has drawn), and
    is shown, hidden and raised along with the slider.

    The slider and its value share the width the slider is given in
    canvas_menus.yaml, the value ending where it does. Every slider in a menu
    gives its value the same width - that of the widest value any of them can
    reach - so that they all end at the same point, and are fitted again
    whenever what they can reach changes.
    """

    def __init__(self, parent, value_divisor=1, unit=None, get_timestep=None):
        """
        Initialise slider and the value shown beside it

        Parameters
        ----------
        parent : QtWidgets.QWidget
            Widget the slider and its value are drawn on
        value_divisor : int
            What the slider's integer position is divided by to give the value
            it sets (e.g. 10 for an opacity of 0-1 set in steps of 0.1), which
            is what is shown
        unit : str, optional
            Abbreviated unit shown after the value, or "timesteps" for a count
            of time steps, shown as the duration it spans (default is None,
            i.e. no unit)
        get_timestep : callable, optional
            Returns the temporal resolution of the steps a "timesteps" slider
            counts - see SettingsMenu.get_smoothing_timestep()
        """

        super().__init__(QtCore.Qt.Horizontal, parent)

        self.value_divisor = value_divisor
        self.unit = unit
        self.get_timestep = get_timestep

        # gap between the slider and the value shown to its right - the same
        # as the margin between a menu panel's edge and the controls inside
        # it (see canvas_menus.yaml). The value's own width is whatever the
        # widest value any slider in the menu can reach needs (see fit_group())
        self.readout_gap = 10

        # length and abbreviated unit of one step of each temporal resolution,
        # for a slider counting steps to be shown as the duration it spans
        self.timestep_durations = {
            "hourly": (1, "h"),
            "3hourly": (3, "h"),
            "6hourly": (6, "h"),
            "daily": (1, "d"),
            "monthly": (1, "mo"),
            "annual": (1, "yr"),
        }

        # width shared by the slider and its value, the sliders fitted
        # together with it (a menu's) and the width given to the value - set
        # by SettingsMenu and fit_group()
        self.footprint_width = None
        self.group = [self]
        self.readout_width = 0

        self.readout = set_formatting(
            QtWidgets.QLabel(parent), formatting_dict["settings_sublabel"]
        )
        self.readout.setAlignment(QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
        self.readout.setAttribute(QtCore.Qt.WA_TransparentForMouseEvents)
        self.readout.hide()

        # while dragging the value is not changed until the handle is let go
        # (tracking is off), so the position being dragged to is shown instead
        self.sliderMoved.connect(self.show_value)
        self.show_value(self.value())

    def format_value(self, position):
        """
        Get the text for the value a slider position sets, with its unit.

        Parameters
        ----------
        position : int
            Slider position

        Returns
        -------
        str
            Value with its unit
        """

        if self.unit == "timesteps":
            # the duration the steps span, when their length is known
            timestep = self.get_timestep() if self.get_timestep else None
            step_length, abbreviation = self.timestep_durations.get(
                str(timestep).replace("_instantaneous", ""), (None, None)
            )
            if step_length is None:
                text = str(position)
            else:
                text = "{} {}".format(position * step_length, abbreviation)
        else:
            if self.value_divisor == 1:
                text = str(position)
            else:
                text = "{:.1f}".format(position / self.value_divisor)
            if self.unit == "%":
                text += "%"
            elif self.unit:
                text += " " + self.unit

        return text

    def show_value(self, position):
        """
        Show the value a slider position sets.

        Parameters
        ----------
        position : int
            Slider position
        """

        self.readout.setText(self.format_value(position))

        return None

    def refresh_readout(self):
        """
        Show the value again, and fit the menu's sliders to it, for a unit that
        has changed without the value doing so (e.g. the temporal resolution a
        count of steps is in).
        """

        self.show_value(self.sliderPosition())
        self.fit_group()

        return None

    def set_enabled(self, enabled):
        """
        Set whether the slider can be used, fading it and its value while it
        cannot (Qt's own setEnabled does not fade them).

        Parameters
        ----------
        enabled : bool
            Whether the slider can be used
        """

        self.setEnabled(enabled)

        # the number showing the slider's value fades along with it
        for widget in [self, self.readout]:
            if enabled:
                widget.setGraphicsEffect(None)
            else:
                # faded rather than restyled, as a slider given a stylesheet
                # stops being drawn by the platform altogether and so changes
                # appearance when enabled as well - and the platform draws a
                # disabled slider identically to an enabled one, leaving the
                # sliders held by an automatic setting (map point sizing,
                # histogram bins) looking as though they can still be dragged
                faded = QtWidgets.QGraphicsOpacityEffect(widget)
                faded.setOpacity(0.35)
                widget.setGraphicsEffect(faded)

        return None

    def widest_value_width(self):
        """
        Get the width the widest value the slider can reach takes up.

        Returns
        -------
        int
            Width in pixels
        """

        # measured in the font the value is shown in, which a stylesheet only
        # sets once the label has been polished
        self.readout.ensurePolished()
        metrics = self.readout.fontMetrics()

        return max(
            metrics.horizontalAdvance(self.format_value(position))
            for position in (self.minimum(), self.maximum())
        )

    def fit_group(self):
        """
        Size the values of this slider's menu to the widest any of its sliders
        can reach, shortening the sliders to make room for them.
        """

        sliders = [slider for slider in self.group if slider.footprint_width]
        if not sliders:
            return None

        readout_width = max(slider.widest_value_width() for slider in sliders)
        for slider in sliders:
            slider.readout_width = readout_width
            slider.resize(
                slider.footprint_width - slider.readout_gap - readout_width,
                slider.height(),
            )
            slider.place_readout()

        return None

    def sliderChange(self, change):
        """
        Keep the value shown up to date with every change of value, whether or
        not the slider's signals are blocked, and the menu's sliders fitted to
        the values they can reach.
        """

        super().sliderChange(change)
        if change == QtWidgets.QAbstractSlider.SliderValueChange:
            self.show_value(self.value())
        elif change == QtWidgets.QAbstractSlider.SliderRangeChange:
            self.fit_group()

    def place_readout(self):
        """Put the value just to the right of the slider."""

        self.readout.setGeometry(
            self.x() + self.width() + self.readout_gap,
            self.y(),
            self.readout_width,
            self.height(),
        )

        return None

    def moveEvent(self, event):
        super().moveEvent(event)
        self.place_readout()

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self.place_readout()

    # placed on these too, as a hidden slider is only sent the events for being
    # moved and resized once it is shown - and the menus are moved to their
    # plots while hidden (see Dashboard.update_qt_elements_geometry())
    def setGeometry(self, *args):
        super().setGeometry(*args)
        self.place_readout()

    def setVisible(self, visible):
        super().setVisible(visible)
        self.place_readout()
        if visible:
            self.refresh_readout()
        self.readout.setVisible(visible)

    def raise_(self):
        super().raise_()
        self.readout.raise_()
