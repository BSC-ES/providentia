""" MenuEditCommitFilter: applies the value of the settings field being edited when clicking anywhere outside it """

from PyQt5 import QtCore, QtWidgets

from .menu_line_edit import MenuLineEdit

class MenuEditCommitFilter(QtCore.QObject):
    """
    Installed once, application-wide, so that clicking anywhere outside
    the settings field being edited applies its value.

    Focus alone is not a dependable signal for this. Whether a click moves
    focus at all depends on the widget it lands on and its focus policy -
    plain panel background, a label, the canvas and a button all behave
    differently, and on macOS several of them do not take focus at all -
    so "clicking on idle space" reached the field's focus-out handler in
    some places and not others.

    This watches the mouse *release* rather than the press, and only
    schedules the commit rather than running it. Both matter: an earlier
    version committed during the press, and the redraw that triggered ran
    in the middle of Qt delivering the click, so the button underneath
    never completed its press/release pair. By release the click is
    already done, and deferring to the next pass of the event loop keeps
    any redraw out of event delivery entirely.
    """

    def __init__(self, parent=None):
        """
        Initialise class

        Parameters
        ----------
        parent : QtCore.QObject, optional
            Parent object.
        """

        super(MenuEditCommitFilter, self).__init__(parent)

    def eventFilter(self, obj, event):
        """
        Schedule a commit of the focused settings field when a click
        finishes anywhere else.

        Parameters
        ----------
        obj : QtCore.QObject
            Object the event was sent to.
        event : QtCore.QEvent
            The event.

        Returns
        -------
        bool
            Always False - this only observes, it never consumes.
        """

        if event.type() == QtCore.QEvent.MouseButtonRelease:
            focused = QtWidgets.QApplication.focusWidget()
            if (
                isinstance(focused, MenuLineEdit)
                and focused is not obj
                and focused.has_pending_edit()
                and not (
                    isinstance(obj, QtWidgets.QWidget) and focused.isAncestorOf(obj)
                )
            ):
                QtCore.QTimer.singleShot(0, focused.commit_pending)

        return False
