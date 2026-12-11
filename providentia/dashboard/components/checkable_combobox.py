""" CheckableComboBox: combobox whose items can be ticked, showing the ticked items as its text """

import sys

from PyQt5 import QtCore, QtWidgets, QtGui

from ...warnings_prv import show_message

class CheckableComboBox(QtWidgets.QComboBox):

    checkedItemsChanged = QtCore.pyqtSignal()

    def __init__(self, *args, **kwargs):
        """
        Initialise class
        """

        super().__init__(*args, **kwargs)

        # make the combo editable to set a custom text, but readonly
        self.setEditable(True)
        self.lineEdit().setReadOnly(True)
        self.lineEdit().setPlaceholderText("Select option/s:")
        self.setMaxVisibleItems(20)
        self.currentTextChanged.connect(self.fixCursorPosition)

        # make the lineedit the same color as QComboBox
        palette = QtWidgets.QApplication.palette()
        palette.setBrush(QtGui.QPalette.Base, palette.button())
        self.lineEdit().setPalette(palette)

        # update the text when an item is toggled
        self.model().dataChanged.connect(self.handleDataChanged)

        # hide and show popup when clicking the line edit
        self.lineEdit().installEventFilter(self)
        self.closeOnLineEditClick = False

        # prevent popup from closing when clicking on an item
        self.view().viewport().installEventFilter(self)

    def handleDataChanged(self, topLeft, bottomRight, roles):
        """
        Detect when an item is checked or unchecked and update the text accordingly.

        Parameters
        ----------
        topLeft : QtCore.QModelIndex
            Model index of the block's top-left corner
        bottomRight : QtCore.QModelIndex
            Model index of the block's bottom-right corner
        roles : list, int
            Data roles that changed for those items, e.g.
            QtCore.Qt.CheckStateRole for a check toggle
        """

        # dataChanged also fires for colors/flags, only react to check toggles
        if roles and QtCore.Qt.CheckStateRole not in roles:
            return
        
        # display the checked items as a string
        self.updateText()

        # emit a signal to notify that the checked items have changed
        self.checkedItemsChanged.emit()

    def fixCursorPosition(self):
        """
        Move (invisible) cursor to first position, so that a name too long for
        the box is shown from its start rather than its end.

        A line edit shows the text around wherever its cursor sits, which
        leaves a long name identifiable only by its ending. Applied whenever
        the text or the width changes, as either can leave the box scrolled.
        """

        self.lineEdit().setCursorPosition(0)

    def resizeEvent(self, event):
        """
        Resize event after updating text

        Parameters
        ----------
        event : QResizeEvent
            Resize event
        """

        # recompute text to elide as needed
        self.updateText()
        super().resizeEvent(event)
        self.fixCursorPosition()

    def eventFilter(self, obj, event):
        """
        Custom multi-select dropdown where clicking items checks/unchecks them while keeping the
        popup visually smooth.

        Parameters
        ----------
        obj : object
            Element
        event : QtCore.QEvent
            Event
        """

        # filters run before Qt's own enabled check, so without this a
        # disabled combo still opens its popup
        if not self.isEnabled():
            return False
    
        if obj == self.lineEdit():
            if event.type() == QtCore.QEvent.MouseButtonRelease:
                if self.closeOnLineEditClick:
                    self.hidePopup()
                else:
                    self.showPopup()
                return True
            return False

        if obj == self.view().viewport():
            if event.type() == QtCore.QEvent.MouseButtonRelease:
                index = self.view().indexAt(event.pos())
                if not index.isValid():
                    return False

                item = self.model().item(index.row())
                if not (item.flags() & QtCore.Qt.ItemIsEnabled):
                    return True

                # Toggle check state
                item.setCheckState(
                    QtCore.Qt.Unchecked
                    if item.checkState() == QtCore.Qt.Checked
                    else QtCore.Qt.Checked
                )

                # Save current visual state
                row_to_restore = index.row()
                scroll_value = self.view().verticalScrollBar().value()

                # Hide now; reopen after the layout/menu has settled
                self.hidePopup()

                def _reopen_and_restore():
                    # Block repaints during reopen to avoid flicker
                    self.setUpdatesEnabled(False)
                    self.view().setUpdatesEnabled(False)

                    self.showPopup()

                    # Restore scroll & selection
                    try:
                        self.view().verticalScrollBar().setValue(scroll_value)
                    except RuntimeError:
                        pass  # view may be recreated

                    if 0 <= row_to_restore < self.model().rowCount():
                        idx = self.model().index(row_to_restore, 0)
                        if idx.isValid():
                            self.view().setCurrentIndex(idx)
                            self.view().scrollTo(idx)

                    self.view().setUpdatesEnabled(True)
                    self.setUpdatesEnabled(True)

                # Defer to next cycle so geometry changes (from text update) are applied
                QtCore.QTimer.singleShot(0, _reopen_and_restore)
                return True

        return False

    def showPopup(self):
        """
        Custom show pop up
        """

        model = self.model()

        # Find the first enabled item
        first_enabled_index = -1
        for i in range(model.rowCount()):
            item = model.item(i)
            if item.flags() & QtCore.Qt.ItemIsEnabled:
                first_enabled_index = i
                break

        # Open the popup first
        super().showPopup()

        # Highlight the first enabled item in the popup view only
        if first_enabled_index != -1:
            idx = model.index(first_enabled_index, 0)
            self.view().selectionModel().clearSelection()  # clear any existing selection
            self.view().selectionModel().setCurrentIndex(
                idx, QtCore.QItemSelectionModel.SelectCurrent
            )
            self.view().scrollTo(idx)

        # Adjust popup width
        width = self.view().sizeHintForColumn(0) + 40
        self.view().setMinimumWidth(width)
        self.closeOnLineEditClick = True

    def hidePopup(self):
        """
        Custom hide pop up
        """

        super().hidePopup()
        self.startTimer(100)
        self.updateText()

    def timerEvent(self, event):
        """
        Stop timer and disable closing the popup

        Parameters
        ----------
        event : QtCore.QEvent
            Event
        """

        self.killTimer(event.timerId())
        self.closeOnLineEditClick = False

    def updateText(self):
        """
        Show checked elements as one string in line
        """

        texts = [
            self.model().item(i).text()
            for i in range(self.model().rowCount())
            if self.model().item(i).checkState() == QtCore.Qt.Checked
        ]
        self.lineEdit().setText(", ".join(texts))

        # a menu without options shows nothing, one with options and none checked asks to select
        self.lineEdit().setPlaceholderText(
            "Select option/s:" if self.model().rowCount() else ""
        )

    def clear(self):
        """
        Remove all items, and update the text and placeholder that showed them
        """

        super().clear()
        self.updateText()

    def addItem(self, text, data=None, enabled=True):
        """
        Add a single checkable item to the model

        Parameters
        ----------
        text : str
            Display text of the item
        data : int, None
            Associated data
        enabled : bool, default True
            If False, item is disabled and grayed out.
        """

        item = QtGui.QStandardItem()
        item.setText(text)
        item.setData(data if data is not None else text)
        flags = QtCore.Qt.ItemIsUserCheckable
        if enabled:
            flags |= QtCore.Qt.ItemIsEnabled | QtCore.Qt.ItemIsSelectable
        item.setFlags(flags)
        item.setData(QtCore.Qt.Unchecked, QtCore.Qt.CheckStateRole)

        if not enabled:
            item.setData(
                QtGui.QBrush(QtGui.QColor(150, 150, 150)), QtCore.Qt.ForegroundRole
            )

        self.model().appendRow(item)

        # Highlight the first enabled item if nothing is selected
        if self.currentIndex() == -1:
            for i in range(self.model().rowCount()):
                first_item = self.model().item(i)
                if first_item.flags() & QtCore.Qt.ItemIsEnabled:
                    self.setCurrentIndex(i)
                    break

    def addItems(self, texts, datalist=None, enabled_list=None):
        """
        Add multiple checkable items to the model

        Parameters
        ----------
        texts : list of str
            Display texts for the items
        datalist : list
            Data for each item
        enabled_list : list
            Enabled state for each item
        """

        for i, text in enumerate(texts):
            data = datalist[i] if datalist and i < len(datalist) else None
            enabled = (
                enabled_list[i] if enabled_list and i < len(enabled_list) else True
            )
            self.addItem(text, data, enabled)

    def currentData(self, all=False):
        """
        Return item data from the model

        Parameters
        ----------
        all : bool
            If True, return data for all items
            If False, return data only for checked items

        Returns
        -------
        list
            List of item data values
        """

        return [
            self.model().item(i).data()
            for i in range(self.model().rowCount())
            if all or self.model().item(i).checkState() == QtCore.Qt.Checked
        ]

    def set_options(self, dashboard, available_options, combobox_type, recovery_hint, select_first_option=True):
        """
        Set the available options in the menu and synchronise the dashboard's selected values.

        Parameters
        ----------
        dashboard : Dashboard
            The dashboard the menu belongs to, whose selected_<combobox_type>, READ button
            and messages are updated
        available_options : list
            List of available options (e.g. ['sconco3', 'sconcno2'] for species) in checkable combobox
        combobox_type : str
            Combobox type (e.g. species, observations)
        recovery_hint : str
            Message shown when there are no options
        select_first_option : bool
            If none of the selected values is available, select the first option (default),
            or select nothing and ask the user to select one
        """

        selected_values = getattr(dashboard, f"selected_{combobox_type}")

        # update field
        self.addItems(available_options)

        # no options at all
        if not available_options:
            setattr(dashboard, f"selected_{combobox_type}", "")
            msg = f"No {combobox_type.lower()} available for the current selection."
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
    
        # convert string to list if needed
        # for species: "sconcno2, sconco3" -> ["sconcno2", "sconco3"]
        if isinstance(selected_values, str):
            selected_values = [
                value.strip()
                for value in selected_values.split(",")
            ]
            setattr(dashboard, f"selected_{combobox_type}", selected_values)

        # message about the selection, shown once the menu shows the new selection
        msg_to_show = None

        # get options that are not available in data directories
        missing_values = [
            value
            for value in selected_values
            if value not in available_options
        ]
        if missing_values:
            combobox_str = combobox_type.capitalize()
            if any(missing_values):
                quoted_values = ", ".join(f'"{value}"' for value in missing_values)
                msg = f"{combobox_str} {quoted_values} is not available."
            else:
                msg = f"{combobox_str} is empty."
            if dashboard.from_conf:
                dashboard.logger.error(msg)
                sys.exit(1)
            else:
                # keep whichever previously selected values are still valid
                still_valid_values = [v for v in selected_values if v not in missing_values]
                if still_valid_values:
                    selected_values = still_valid_values
                    msg += f" Keeping {', '.join(still_valid_values)}."
                elif self.currentText() and select_first_option:
                    msg += f" Choosing {self.currentText()} as it is the first option in the dropdown."
                    selected_values = [self.currentText()]
                else:
                    msg += f" Please select a {combobox_type.lower()}."
                    selected_values = []
                msg_to_show = msg
                setattr(
                    dashboard,
                    f"selected_{combobox_type}",
                    selected_values
                )

        # check in available values if there is any value that needs to be selected
        for i, species in enumerate(available_options):
            self.model().item(i).setCheckState(
                QtCore.Qt.Checked
                if species in selected_values
                else QtCore.Qt.Unchecked
            )

        # the text only follows a change of a check state, and none changes when nothing is selected
        self.updateText()

        # after the menu shows the new selection, as the message waits for the user to close it
        if msg_to_show is not None:
            show_message(dashboard, msg_to_show)

        return True
