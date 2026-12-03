""" HourClock: clock to select the hour of the day """

import numpy as np
from PyQt5 import QtCore, QtWidgets, QtGui

class HourClock(QtWidgets.QWidget):
    """Define class that generates clock to select hour of day."""

    hourSelected = QtCore.pyqtSignal(int)

    def __init__(self, parent=None, size=180):
        """
        Initialise class

        Parameters
        ----------
        parent : object
            Parent widget
        size : int
            Clock diameter in pixels
        """

        super(HourClock, self).__init__(parent)
        self.setFixedSize(size, size)
        self.setMouseTracking(True)
        self.hour = 0
        self.hover_hour = None
        self.label_radius = 11
        self.min_hour = 0
        self.max_hour = 23
        
    def set_hour(self, hour):
        """
        Set selected hour

        Parameters
        ----------
        hour : int
            Hour to select
        """

        self.hour = hour
        self.update()

    def set_hour_range(self, min_hour, max_hour):
        """
        Set range of selectable hours (other hours are greyed out),
        moving selected hour inside it

        Parameters
        ----------
        min_hour : int
            First selectable hour
        max_hour : int
            Last selectable hour
        """

        self.min_hour = min_hour
        self.max_hour = max_hour
        self.hour = min(max(self.hour, min_hour), max_hour)
        self.update()

    def get_hour_positions(self):
        """
        Get centre of clock and position of each hour label
        (00-11 in outer ring, 12-23 in inner ring, 00 and 12 at top)

        Returns
        -------
        QtCore.QPointF, dict
            Centre of clock and position per hour
        """

        centre = QtCore.QPointF(self.width() / 2, self.height() / 2)
        outer_radius = self.width() / 2 - self.label_radius - 3
        inner_radius = outer_radius - 2 * self.label_radius - 4
        positions = {}
        for hour in range(24):
            radius = outer_radius if hour < 12 else inner_radius
            angle = np.deg2rad((hour % 12) * 30 - 90)
            positions[hour] = centre + QtCore.QPointF(
                radius * np.cos(angle), radius * np.sin(angle)
            )

        return centre, positions

    def get_hour_at(self, pos):
        """
        Get hour label under position (None if there is no label)

        Parameters
        ----------
        pos : QtCore.QPoint
            Position in widget coordinates
        """

        _, positions = self.get_hour_positions()
        distances = {
            hour: np.hypot(pos.x() - position.x(), pos.y() - position.y())
            for hour, position in positions.items()
        }
        hour = min(distances, key=distances.get)
        if (distances[hour] <= self.label_radius) and (
            self.min_hour <= hour <= self.max_hour
        ):
            return hour

        return None

    def paintEvent(self, event):
        """
        Draw clock face, hand and hour labels

        Parameters
        ----------
        event : QtCore.QEvent
            Event
        """

        centre, positions = self.get_hour_positions()
        painter = QtGui.QPainter(self)
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        font = painter.font()
        font.setPointSize(8)
        painter.setFont(font)

        # draw clock face
        painter.setPen(QtGui.QPen(QtCore.Qt.gray))
        painter.setBrush(QtCore.Qt.white)
        painter.drawEllipse(centre, self.width() / 2 - 1, self.height() / 2 - 1)

        # draw hand pointing to selected hour
        painter.setPen(QtGui.QPen(QtCore.Qt.black, 2))
        painter.drawLine(centre, positions[self.hour])
        painter.setBrush(QtCore.Qt.black)
        painter.drawEllipse(centre, 3, 3)

        # draw hour labels, highlighting selected and hovered hours
        for hour, position in positions.items():
            if hour == self.hour:
                bg_colour, text_colour = QtCore.Qt.black, QtCore.Qt.white
            elif hour == self.hover_hour:
                bg_colour, text_colour = QtCore.Qt.lightGray, QtCore.Qt.black
            elif not (self.min_hour <= hour <= self.max_hour):
                bg_colour, text_colour = None, QtGui.QColor("gainsboro")
            else:
                bg_colour = None
                text_colour = QtCore.Qt.black if hour < 12 else QtCore.Qt.darkGray
            if bg_colour is not None:
                painter.setPen(QtCore.Qt.NoPen)
                painter.setBrush(bg_colour)
                painter.drawEllipse(position, self.label_radius, self.label_radius)
            painter.setPen(QtGui.QPen(text_colour))
            label_rect = QtCore.QRectF(
                position.x() - self.label_radius,
                position.y() - self.label_radius,
                2 * self.label_radius,
                2 * self.label_radius,
            )
            painter.drawText(label_rect, QtCore.Qt.AlignCenter, "{:02d}".format(hour))

    def mouseMoveEvent(self, event):
        """
        Highlight hour under cursor

        Parameters
        ----------
        event : QtGui.QMouseEvent
            Event
        """

        hover_hour = self.get_hour_at(event.pos())
        if hover_hour != self.hover_hour:
            self.hover_hour = hover_hour
            self.update()

    def leaveEvent(self, event):
        """
        Remove hour highlight when cursor leaves clock

        Parameters
        ----------
        event : QtCore.QEvent
            Event
        """

        self.hover_hour = None
        self.update()

    def mousePressEvent(self, event):
        """
        Select clicked hour

        Parameters
        ----------
        event : QtGui.QMouseEvent
            Event
        """

        hour = self.get_hour_at(event.pos())
        if hour is not None:
            self.set_hour(hour)
            self.hourSelected.emit(hour)
