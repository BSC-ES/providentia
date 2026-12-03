""" LegendEditorCommitFilter: commits the rename of a legend label when clicking away from its editor """

from PyQt5 import QtCore

class LegendEditorCommitFilter(QtCore.QObject):
    """
    Installed application-wide for the lifetime of a LegendInlineEditor -
    a click landing anywhere other than the editor itself commits the
    rename, the same as pressing Enter. Needed because the editor sits
    over a matplotlib canvas: clicking elsewhere on that canvas is handled
    by matplotlib's own pick/event machinery rather than normal Qt
    click-to-focus, so the editor doesn't reliably lose focus (and
    therefore never emits editingFinished) just from clicking away.
    """

    def __init__(self, editor, on_outside_press):
        """Initialise class

        Parameters
        ----------
        editor : LegendInlineEditor
            The editor this filter is guarding - a press delivered to any
            other widget counts as "outside".
        on_outside_press : callable
            Called (no arguments) the first time a press outside the
            editor is observed.
        """

        super(LegendEditorCommitFilter, self).__init__(editor)
        self.editor = editor
        self.on_outside_press = on_outside_press

    def eventFilter(self, obj, event):
        """
        Watch every mouse press/double-click application-wide, triggering the
        commit callback for anything not delivered to the editor itself.

        Parameters
        ----------
        obj : QtCore.QObject
            Object the event was delivered to
        event : QtCore.QEvent
            Event being filtered

        Returns
        -------
        bool
            Always False, as this only observes and never consumes the event
        """

        if event.type() in (QtCore.QEvent.MouseButtonPress, QtCore.QEvent.MouseButtonDblClick):
            if obj is not self.editor:
                self.on_outside_press()
        return False
