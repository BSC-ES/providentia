""" InputDialog: dialog to pick one option from a list """

from PyQt5 import QtWidgets

class InputDialog(QtWidgets.QWidget):
    def __init__(self, read_instance, title, msg, options, parent=None):
        """
        Initialise class

        Parameters
        ----------
        read_instance : object
            Instance of class Dashboard or Report
        title : str
            Title of input dialog
        msg : str
            Text of input dialog
        options : list
            Dialog options
        parent : object
            Dashboard instance
        """

        super().__init__(parent)

        dialog = self.create_dialog_box(read_instance, title, msg, options)
        if dialog is not None:
            layout = QtWidgets.QVBoxLayout(self)
            layout.addWidget(dialog)

    def create_dialog_box(self, read_instance, title, msg, options):
        dialog = QtWidgets.QInputDialog(self)
        self.selected_option, self.okpressed = dialog.getItem(
            read_instance, title, msg, options, 0, False
        )
        if not self.okpressed:
            return
