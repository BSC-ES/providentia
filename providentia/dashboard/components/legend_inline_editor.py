""" LegendInlineEditor: line edit over a matplotlib legend label, to rename it in place """

from PyQt5 import QtCore, QtWidgets

class LegendInlineEditor(QtWidgets.QLineEdit):
    """
    Small QLineEdit overlaid directly on top of a matplotlib legend label
    for in-place renaming (see rename_legend_label() in
    dashboard_interactivity.py), instead of a separate pop-up dialog.

    QLineEdit already emits editingFinished on both Enter and losing focus,
    which covers "commit"; it has no equivalent for "cancel", so this adds
    an escapePressed signal for that.
    """

    escapePressed = QtCore.pyqtSignal()

    def keyPressEvent(self, event):
        """
        Emit escapePressed on the Escape key, otherwise behave as normal.

        Parameters
        ----------
        event : QKeyEvent
            The key press event.
        """

        if event.key() == QtCore.Qt.Key_Escape:
            self.escapePressed.emit()
        else:
            super(LegendInlineEditor, self).keyPressEvent(event)
