""" MessageBox: pop-up message, optionally asking for confirmation """

from functools import partial

from PyQt5 import QtCore, QtWidgets

from ..formatting import center, formatting_dict, set_formatting

class MessageBox(QtWidgets.QWidget):
    def __init__(self, msg, parent=None, confirmation=False):
        """
        Initialise class

        Parameters
        ----------
        msg : str
            Text on message box
        parent : object
            Dashboard instance
        confirmation : bool
            Indicates whether we want to ask a question with Yes or No as an answer
        """

        super().__init__(parent)

        self.result = False
        msg_box = self.create_msg_box(msg, confirmation)
        if msg_box is not None:
            layout = QtWidgets.QVBoxLayout(self)
            layout.addWidget(msg_box)
            center(self)

    def create_msg_box(self, msg, confirmation=False):
        """
        Create message box

        Parameters
        ----------
        msg : str
            Text on message box
        confirmation : bool
            Indicates whether we want to ask a question with Yes or No as an answer
        """

        # add warning box
        msg_box = QtWidgets.QMessageBox()
        msg_box.setWindowTitle("Warning")
        msg_box.setText(msg)

        if confirmation:
            # add yes button
            yes_button = set_formatting(
                QtWidgets.QPushButton("Yes"), formatting_dict["popup_button"]
            )

            # add no button
            no_button = set_formatting(
                QtWidgets.QPushButton("No"), formatting_dict["popup_button"]
            )

            msg_box.addButton(yes_button, QtWidgets.QMessageBox.AcceptRole)
            msg_box.addButton(no_button, QtWidgets.QMessageBox.RejectRole)

        else:
            # add ok button
            ok_button = set_formatting(
                QtWidgets.QPushButton("OK"), formatting_dict["popup_button"]
            )

            msg_box.addButton(ok_button, QtWidgets.QMessageBox.AcceptRole)

        # create wrapper to center
        wrapper = partial(center, msg_box)
        QtCore.QTimer.singleShot(0, wrapper)

        result = msg_box.exec_()

        if confirmation:
            self.result = result == QtWidgets.QMessageBox.AcceptRole
