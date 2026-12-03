""" Custom cursor shown while the dashboard is busy """

from PyQt5 import QtCore, QtWidgets, QtGui

from providentia.auxiliar import CURRENT_PATH, join


class Cursor:
    """
    Busy cursor (the Providentia logo) shown while a dashboard function that
    takes time runs. The first function to set it owns it, and only that
    function restores the normal cursor, so that functions it calls, which set
    and unset the cursor too, do not restore it too early.
    """

    def __init__(self, size=24):
        """
        Create the custom loading cursor (Providentia logo), with no function
        owning it.

        Parameters
        ----------
        size : int
            Size of the cursor in pixels
        """

        PROVIDENTIA_ROOT = "/".join(CURRENT_PATH.split("/")[:-1])
        pix = QtGui.QPixmap(join(PROVIDENTIA_ROOT, "assets/logo.png"))
        pix = pix.scaled(
            size, size, QtCore.Qt.KeepAspectRatio, QtCore.Qt.SmoothTransformation
        )
        self.custom_cursor = QtGui.QCursor(pix)

        # name of the function which owns the cursor
        self.owner = None

    def set(self, function):
        """
        Set the custom cursor while a function that takes time to execute runs.
        If the cursor is already set, by another function, that function keeps
        owning it.

        Parameters
        ----------
        function : str
            Name of the function which is trying to set the cursor
        """

        if QtWidgets.QApplication.overrideCursor() is None:
            QtWidgets.QApplication.setOverrideCursor(self.custom_cursor)
            self.owner = function

        return None

    def unset(self, function):
        """
        Restore the normal cursor if the function trying to restore it is the
        one which owns it, so that it is not restored while another function
        is still using it.

        Parameters
        ----------
        function : str
            Name of the function which is trying to restore the cursor
        """

        if self.owner == function:
            QtWidgets.QApplication.restoreOverrideCursor()

        return None
