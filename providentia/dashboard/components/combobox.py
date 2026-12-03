""" ComboBox: the dashboard's PyQt5 combobox """

from PyQt5 import QtCore, QtWidgets

class ComboBox(QtWidgets.QComboBox):
    """Modify default class of PyQT5 combobox."""

    def __init__(self, parent=None):
        """
        Initialise class

        Parameters
        ----------
        parent : object
            Dashboard instance
        """

        super(ComboBox, self).__init__(parent)

        # setMaxVisibleItems only works if the box is editable
        # this creates a line edit that we need to overwrite
        self.setEditable(True)
        # self.AdjustToContents
        self.setSizeAdjustPolicy(self.AdjustToMinimumContentsLengthWithIcon)
        self.setMaxVisibleItems(20)
        self.AdjustToContents

        # overwrite default line edit by an invisible one
        self.lineEdit().setFrame(False)
        self.lineEdit().setReadOnly(True)
        self.currentTextChanged.connect(self.fixCursorPosition)

    def fixCursorPosition(self):
        """
        Move (invisible) cursor to first position, so that a name too long for
        the box is shown from its start rather than its end.

        A line edit shows the text around wherever its cursor sits, which
        leaves a long name identifiable only by its ending. Applied whenever
        the text or the width changes, as either can leave the box scrolled.
        """

        self.lineEdit().setCursorPosition(0)

    def setCurrentText(self, text):
        """
        Set the text shown by the box

        Parameters
        ----------
        text : str
            Text to show
        """

        # setting the text leaves the cursor at its end, and says nothing when
        # the text has not actually changed, so the box is put back to its
        # start here rather than left to currentTextChanged
        super().setCurrentText(text)
        self.fixCursorPosition()

    def setCurrentIndex(self, index):
        """
        Set which of the box's options is shown

        Parameters
        ----------
        index : int
            Index of the option
        """

        super().setCurrentIndex(index)
        self.fixCursorPosition()

    def resizeEvent(self, event):
        """
        Handle the box being resized

        Parameters
        ----------
        event : QResizeEvent
            Resize event
        """

        super().resizeEvent(event)
        self.fixCursorPosition()

    def showEvent(self, event):
        """
        Handle the box being shown

        Parameters
        ----------
        event : QShowEvent
            Show event
        """

        super().showEvent(event)
        self.fixCursorPosition()

    def showPopup(self):
        """
        Show pop-up
        """

        # set index of selected choice to highlight it
        text = self.lineEdit().text()
        index = self.findText(text, QtCore.Qt.MatchFixedString)
        self.setCurrentIndex(index)

        # show pop-up
        super().showPopup()

        # increase the width of the elements on popup so they can be read
        self.view().setMinimumWidth(self.view().sizeHintForColumn(0) + 10)

        # add vertical scroll bar
        self.view().setVerticalScrollBarPolicy(QtCore.Qt.ScrollBarAsNeeded)

    def getItems(self):
        """
        Return all items in the combobox as a list of strings
        """
        
        return [self.itemText(i) for i in range(self.count())]
    
