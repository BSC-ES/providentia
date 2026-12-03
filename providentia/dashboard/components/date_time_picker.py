""" DateTimePicker: pop-up to select a date and an hour at the same time """

from PyQt5 import QtCore, QtWidgets, QtGui

from ..formatting import set_highlight_color
from .hour_clock import HourClock

class DateTimePicker(QtWidgets.QWidget):
    """Define class that generates popup to select date and hour at the same time."""

    accepted = QtCore.pyqtSignal(QtCore.QDateTime)

    def __init__(self, parent=None, highlight_color="steelblue", show_clock=True):
        """
        Initialise class

        Parameters
        ----------
        parent : object
            Parent widget
        highlight_color : str
            Colour of selected day and month/year bar
        show_clock : bool
            Show clock to select hour, with OK and Cancel buttons to accept
            (if False, only date is selected, by clicking on a day)
        """

        super(DateTimePicker, self).__init__(parent, QtCore.Qt.Popup)

        # create calendar and clock
        self.calendar = QtWidgets.QCalendarWidget(self)
        self.calendar.setVerticalHeaderFormat(
            QtWidgets.QCalendarWidget.NoVerticalHeader
        )

        # set colour of selected day and month/year bar
        set_highlight_color(self.calendar, highlight_color)

        # month dropdown is a separate popup, so does not get calendar palette
        for month_menu in self.calendar.findChildren(QtWidgets.QMenu):
            set_highlight_color(month_menu, highlight_color)

        # show weekend days as normal days
        weekend_format = QtGui.QTextCharFormat()
        weekend_format.setForeground(self.calendar.palette().color(QtGui.QPalette.Text))
        for day in [QtCore.Qt.Saturday, QtCore.Qt.Sunday]:
            self.calendar.setWeekdayTextFormat(day, weekend_format)

        # show month navigation arrows as < > instead of green icons
        month_button = self.calendar.findChild(
            QtWidgets.QToolButton, "qt_calendar_monthbutton"
        )
        for button_name, text in [
            ("qt_calendar_prevmonth", "<"),
            ("qt_calendar_nextmonth", ">"),
        ]:
            button = self.calendar.findChild(QtWidgets.QToolButton, button_name)
            button.setIcon(QtGui.QIcon())
            button.setText(text)
            button.setToolButtonStyle(QtCore.Qt.ToolButtonTextOnly)
            button.setFont(month_button.font())

        # show text of month/year bar buttons always in white, also when hovering
        # (by default buttons turn white with black text when hovering)
        # also remove arrow next month name
        for button_name in [
            "qt_calendar_prevmonth",
            "qt_calendar_monthbutton",
            "qt_calendar_yearbutton",
            "qt_calendar_nextmonth",
        ]:
            self.calendar.findChild(QtWidgets.QToolButton, button_name).setStyleSheet(
                "QToolButton { color: white; background-color: transparent; border: none; }"
                "QToolButton:hover { background-color: rgba(255, 255, 255, 60); border-radius: 3px; }"
                "QToolButton::menu-indicator { image: none; width: 0px; }"
            )

        self.clock = HourClock(self)

        # limits of selectable date and hour (set when showing picker)
        self.minimum_date_time = None
        self.maximum_date_time = None

        # on first and last selectable days, only allow hours inside limits
        self.calendar.selectionChanged.connect(self.update_clock_hour_range)

        # double click (or enter) on a day accepts with the hour in the clock
        self.calendar.activated.connect(self.accept)

        # place calendar and clock side by side
        pickers_layout = QtWidgets.QHBoxLayout()
        pickers_layout.addWidget(self.calendar)
        pickers_layout.addWidget(self.clock, alignment=QtCore.Qt.AlignVCenter)
        layout = QtWidgets.QVBoxLayout(self)
        layout.addLayout(pickers_layout)

        # with clock, add buttons below to accept or cancel date and hour
        if show_clock:
            ok_button = QtWidgets.QPushButton("OK", self)
            ok_button.clicked.connect(self.accept)
            cancel_button = QtWidgets.QPushButton("Cancel", self)
            cancel_button.clicked.connect(self.close)
            buttons_layout = QtWidgets.QHBoxLayout()
            buttons_layout.addStretch()
            buttons_layout.addWidget(cancel_button)
            buttons_layout.addWidget(ok_button)
            layout.addLayout(buttons_layout)
        # without clock, clicking on a day accepts
        else:
            self.clock.hide()
            self.calendar.clicked.connect(self.accept)

    def show_at(self, global_pos, date_time, minimum_date_time=None, maximum_date_time=None):
        """
        Show picker at position with date and hour selected

        Parameters
        ----------
        global_pos : QtCore.QPoint
            Top left position of picker in screen coordinates
        date_time : QtCore.QDateTime
            Currently selected date and hour
        minimum_date_time : QtCore.QDateTime, optional
            First selectable date and hour, by default None (no limit)
        maximum_date_time : QtCore.QDateTime, optional
            Last selectable date and hour, by default None (no limit)
        """

        self.minimum_date_time = minimum_date_time
        self.maximum_date_time = maximum_date_time

        # limit selectable days (removing limits of previous use if not given)
        self.calendar.setDateRange(
            minimum_date_time.date() if minimum_date_time is not None else QtCore.QDate(100, 1, 1),
            maximum_date_time.date() if maximum_date_time is not None else QtCore.QDate(9999, 12, 31),
        )
        self.calendar.setSelectedDate(date_time.date())
        self.clock.set_hour(date_time.time().hour())
        self.update_clock_hour_range()

        # place it on the screen
        self.move(global_pos)
        self.show()

    def update_clock_hour_range(self):
        """
        Limit selectable hours in clock on first and last selectable days
        """

        min_hour, max_hour = 0, 23
        selected_date = self.calendar.selectedDate()
        if (self.minimum_date_time is not None) and (
            selected_date == self.minimum_date_time.date()
        ):
            min_hour = self.minimum_date_time.time().hour()
        if (self.maximum_date_time is not None) and (
            selected_date == self.maximum_date_time.date()
        ):
            max_hour = self.maximum_date_time.time().hour()
        self.clock.set_hour_range(min_hour, max_hour)

    def accept(self):
        """
        Close picker and emit selected date and hour
        """

        date_time = QtCore.QDateTime(
            self.calendar.selectedDate(),
            QtCore.QTime(self.clock.hour, 0),
            QtCore.Qt.UTC,
        )

        # close before emitting, so picker is not left open while map is updated
        self.close()
        self.accepted.emit(date_time)

    def keyPressEvent(self, event):
        """
        Close picker on escape

        Parameters
        ----------
        event : QtGui.QKeyEvent
            Event
        """

        if event.key() == QtCore.Qt.Key_Escape:
            self.close()
        else:
            super(DateTimePicker, self).keyPressEvent(event)
