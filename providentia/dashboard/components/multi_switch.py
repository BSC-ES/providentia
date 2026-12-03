""" MultiSwitch: Switch button that selects between multiple labelled options """

from PyQt5 import QtCore, QtWidgets, QtGui

class MultiSwitch(QtWidgets.QPushButton):
    """Switch button that selects between multiple labelled options."""

    stateChanged = QtCore.pyqtSignal(int)

    def __init__(self, parent=None, options=None, highlight_color="steelblue", tooltips=None):
        """
        Initialise class

        Parameters
        ----------
        parent : object
            Dashboard instance
        options : list
            Labels of the selectable options, in display order
        highlight_color : str
            Background colour of selected option
        tooltips : dict
            Tooltip text per option label, shown when hovering that segment
        """

        super(MultiSwitch, self).__init__(parent)
        if not options:
            raise ValueError(
                "MultiSwitch requires a list of options"
            )
        self.options = options
        self.highlight_color = highlight_color
        self.tooltips = tooltips if tooltips else {}
        self.state = 0
        self.setCursor(QtCore.Qt.PointingHandCursor)

    def event(self, event):
        """
        Show tooltip of the option whose segment is hovered.
        """

        if event.type() == QtCore.QEvent.ToolTip and self.tooltips:
            segment_width = self.rect().width() / len(self.options)
            option_ii = min(int(event.pos().x() // segment_width), len(self.options) - 1)
            text = self.tooltips.get(self.options[option_ii], self.toolTip())
            if text:
                QtWidgets.QToolTip.showText(event.globalPos(), text, self)
            else:
                QtWidgets.QToolTip.hideText()
            return True
        return super(MultiSwitch, self).event(event)

    def currentOption(self):
        """
        Return label of selected option.
        """
        
        return self.options[self.state]

    def setState(self, state, emit=True):
        """
        Select option by index, optionally without emitting stateChanged.
        """
        
        state = int(state)
        if not (0 <= state < len(self.options)):
            raise ValueError(f"state must be in 0..{len(self.options) - 1}")
        if state != self.state:
            self.state = state
            self.update()
            if emit:
                self.stateChanged.emit(self.state)

    def mousePressEvent(self, event):
        """
        Select the option whose segment was clicked.
        """

        if event.button() == QtCore.Qt.LeftButton:
            segment_width = self.rect().width() / len(self.options)
            self.setState(int(event.pos().x() // segment_width))
        super(MultiSwitch, self).mousePressEvent(event)

    def paintEvent(self, event):
        """
        Draw flat segmented switch matching menu widget styling.
        """

        painter = QtGui.QPainter(self)

        # half-pixel inset so 1px strokes sit crisply on the pixel grid
        rect = QtCore.QRectF(self.rect()).adjusted(0.5, 0.5, -0.5, -0.5)
        segment_width = rect.width() / len(self.options)

        # white background for all combobox which is seen in unselected options
        painter.setPen(QtGui.QPen(QtGui.QColor("lightgrey")))
        painter.setBrush(QtGui.QColor("white"))
        painter.drawRect(rect)

        for option_ii, option in enumerate(self.options):
            segment = QtCore.QRectF(
                rect.x() + option_ii * segment_width,
                rect.y(),
                segment_width,
                rect.height(),
            )

            # selected option in blue background with white text
            if option_ii == self.state:
                fill = segment.adjusted(0, 0, 0, 0)
                painter.setPen(QtGui.QPen(QtCore.Qt.NoPen))
                painter.setBrush(QtGui.QBrush(QtGui.QColor(self.highlight_color)))
                painter.drawRect(fill)
                painter.setPen(QtGui.QPen(QtCore.Qt.white))
            else:
                painter.setPen(QtGui.QPen(QtGui.QColor("black")))

            # add each option text
            painter.drawText(segment, QtCore.Qt.AlignCenter, option)

            # add separator between options
            if option_ii > 0:
                painter.setPen(QtGui.QPen(QtGui.QColor("lightgrey")))
                painter.drawLine(
                    QtCore.QPointF(segment.left(), rect.top()),
                    QtCore.QPointF(segment.left(), rect.bottom()),
                )
