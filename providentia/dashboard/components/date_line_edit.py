""" DateLineEdit: line edit showing dates as YYYY-MM-DD, read and set as YYYYMMDD """

from PyQt5 import QtCore, QtWidgets, QtGui

class DateLineEdit(QtWidgets.QLineEdit):
    """
    Define class that generates line edit showing dates as YYYY-MM-DD,
    while text is still read and set as YYYYMMDD
    """

    # emitted when date changes, with date as YYYYMMDD
    dateTextChanged = QtCore.pyqtSignal(str)

    def __init__(self, parent=None):
        """
        Initialise class

        Parameters
        ----------
        parent : object
            Parent widget
        """

        super(DateLineEdit, self).__init__(parent)

        # accept only digits, with or without dashes
        self.setMaxLength(10)
        self.setValidator(
            QtGui.QRegularExpressionValidator(
                QtCore.QRegularExpression(r"\d{0,4}-?\d{0,2}-?\d{0,2}"), self
            )
        )

        # emit date without dashes only when it changes (not when only dashes are added)
        self.last_date_text = ""
        self.textChanged.connect(self.emit_date_text_changed)

        # add dashes once editing is finished
        self.editingFinished.connect(lambda: self.setText(self.text()))

    def emit_date_text_changed(self):
        """
        Emit dateTextChanged with date as YYYYMMDD, if date has changed
        """

        date_text = self.text()
        if date_text != self.last_date_text:
            self.last_date_text = date_text
            self.dateTextChanged.emit(date_text)

    def text(self):
        """
        Get date without dashes

        Returns
        -------
        str
            Date as YYYYMMDD
        """

        return super(DateLineEdit, self).text().replace("-", "")

    def setText(self, text):
        """
        Set date, showing it as YYYY-MM-DD if it is complete

        Parameters
        ----------
        text : str
            Date as YYYYMMDD or YYYY-MM-DD
        """

        date_text = str(text).replace("-", "")
        if len(date_text) == 8:
            text = "{}-{}-{}".format(date_text[:4], date_text[4:6], date_text[6:])
        super(DateLineEdit, self).setText(text)
