""" QVLine: vertical separator line """

from PyQt5 import QtWidgets

class QVLine(QtWidgets.QFrame):
    """
    Define class that generates vertical separator line
    """

    def __init__(self, parent=None):
        super(QVLine, self).__init__(parent)
        self.setFrameShape(QtWidgets.QFrame.VLine)
        self.setFrameShadow(QtWidgets.QFrame.Sunken)
