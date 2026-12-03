""" MenuLineEdit: settings menu line edit that reports when the user has finished with it, on Enter and on clicking away """

from PyQt5 import QtCore, QtWidgets

class MenuLineEdit(QtWidgets.QLineEdit):
    """
    Settings-menu line edit that reliably reports when the user has
    finished with it - on Enter, and on clicking away.

    Qt's own editingFinished() is not dependable for that second case
    here: it is suppressed whenever a validator judges the current text
    merely "intermediate" rather than acceptable, which an empty integer
    field always is. Clearing one of the colourbar fields back to
    automatic and clicking elsewhere therefore emitted nothing at all,
    and the map kept the old value until Enter was pressed in the field.

    Emits at most once per actual change: the text at the last commit is
    remembered, so tabbing or clicking through a field without touching
    it doesn't trigger a redraw, and pressing Enter and then clicking
    away doesn't trigger two.
    """

    committed = QtCore.pyqtSignal()

    def __init__(self, parent=None):
        """
        Initialise class

        Parameters
        ----------
        parent : QtWidgets.QWidget, optional
            Parent widget.
        """

        super().__init__(parent)
        self._committed_text = self.text()
        self.returnPressed.connect(self._commit)

    def _commit(self):
        """Emit committed() if the text has changed since the last one."""

        if self.text() != self._committed_text:
            self._committed_text = self.text()
            self.committed.emit()

    def setText(self, text):
        """
        Set the text, treating it as the new committed baseline.

        Values written programmatically (e.g. the resolved colourbar
        limits written back after every redraw) are not user edits, so
        they must not count as a pending change that a later focus-out
        would then re-emit.

        Parameters
        ----------
        text : str
            Text to set.
        """

        super().setText(text)
        self._committed_text = self.text()

    def clear(self):
        """Clear the text, treating the empty value as committed."""

        super().clear()
        self._committed_text = self.text()

    def has_pending_edit(self):
        """
        Whether the text has been changed since it was last committed.

        Returns
        -------
        bool
            True if there is an uncommitted edit.
        """

        return self.text() != self._committed_text

    def mark_committed(self):
        """
        Record the current text as committed, without emitting anything.

        For callers that apply the value themselves rather than through
        this widget's signal - see Canvas.commit_map_pending_edits().
        """

        self._committed_text = self.text()

        return None

    def commit_pending(self):
        """
        Commit straight away if the text has changed since the last
        commit, rather than waiting for Enter or focus to move.

        For the cases neither of those covers - the panel holding the
        field being closed while it still has focus - see
        Canvas.commit_map_pending_edits(). Runs inline rather than
        deferred: there is no click still in flight to get out of the way
        of, and the caller is about to hide the widget.
        """

        self._commit()

        return None

    def focusOutEvent(self, event):
        """
        Commit on losing focus, then hand on to the default handler.

        The commit is deferred to the next pass of the event loop rather
        than run inline. Focus is lost *during* the mouse press of
        whatever was clicked next, and committing here redraws the map
        synchronously - which swallowed the rest of that click, so a
        button next to one of these fields (the colourbar resets) had to
        be pressed twice: once to commit the field, again to actually
        activate. Deferring lets the click complete first.

        An application-wide event filter that committed on the press
        itself was tried instead, and was worse for the same reason: the
        handler it invoked re-entered the event loop (processEvents) in
        the middle of Qt delivering that press, so the button never saw a
        complete press/release pair and its clicked signal never fired at
        all. Nothing may do synchronous work during delivery - the value
        is applied afterwards here, and, for menu controls, ahead of the
        handler by SettingsMenu.connect().

        Parameters
        ----------
        event : QtGui.QFocusEvent
            Focus event.
        """

        if self.text() != self._committed_text:
            QtCore.QTimer.singleShot(0, self._commit)
        super().focusOutEvent(event)
