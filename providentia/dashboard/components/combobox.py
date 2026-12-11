""" ComboBox: the dashboard's PyQt5 combobox """

import sys

from PyQt5 import QtCore, QtWidgets

from ...warnings_prv import show_message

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

    def set_options(self, dashboard, available_options, combobox_type, recovery_hint=None):
        """
        Set the available options in the menu and synchronise the dashboard's selected values.

        Parameters
        ----------
        dashboard : Dashboard
            The dashboard the menu belongs to, whose selected_<combobox_type>, READ button
            and messages are updated
        available_options : list
            List of available options (e.g. ['3hourly'] for resolution) in checkable combobox
        combobox_type : str
            Combobox type (resolution, matrix, ghost_version, ghost_features)
        """

        selected_values = getattr(dashboard, f"selected_{combobox_type}")

        self.addItems(available_options)

        # no options at all
        if not available_options and recovery_hint is not None:
            setattr(dashboard, f"selected_{combobox_type}", "")
            msg = f"No {combobox_type.lower()} is available for the current selection."
            msg += f" {recovery_hint}"
            if dashboard.from_conf:
                dashboard.logger.error(msg)
                sys.exit(1)
            else:
                show_message(dashboard, msg)
                dashboard.no_data_to_read = True
                dashboard.bu_read.setToolTip(msg)
                dashboard.disable_element(dashboard.bu_read, "button")
                dashboard.block_config_bar_handling_updates = False
                dashboard.block_MPL_canvas_updates = False
                return False
        
        if selected_values in available_options:
            self.setCurrentText(selected_values)
        else:
            if combobox_type == "ghost_version":
                combobox_str = 'GHOST version'
            elif combobox_type == "ghost_features":
                combobox_str = 'GHOST features'
            else:
                combobox_str = combobox_type.capitalize()
            if selected_values:
                msg = f'{combobox_str} "{selected_values}" is not available.'
            else:
                msg = f"{combobox_str} is empty."
            if dashboard.from_conf:
                dashboard.logger.error(msg)
                sys.exit(1)
            else:
                if self.currentText():
                    msg += f" Choosing {self.currentText()} as it is the first option in the dropdown."
                show_message(dashboard, msg)
                setattr(
                    dashboard,
                    f"selected_{combobox_type}",
                    self.currentText()
                )
        
        return True
