"""
tests/test_windows_round2_modes.py

Esc in the Gamma-point modes window runs its close cleanup, and its Close
button still closes it, against a stand-in of Qt's own close sequence.
"""

import os
import sys
import types
import unittest
from unittest.mock import MagicMock, patch

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness

W = gui_harness.load_isolated("postproc_windows")


class _Close:
    """The event QWidget.close() sends to closeEvent."""

    def __init__(self):
        self.accepted = True

    def accept(self):
        self.accepted = True

    def ignore(self):
        self.accepted = False


def _qt_dialog_close_event(self, event):
    """QDialog::closeEvent: reject() while visible, ignore the event if still shown."""
    if self.isVisible():
        self.reject()
        if self.isVisible():
            event.ignore()
    else:
        event.accept()


def _qt_close(self):
    """QWidget::close(): closeEvent once (a nested close does nothing), hide if accepted."""
    if self._closing:
        return True
    self._closing = True
    try:
        event = _Close()
        self.closeEvent(event)
        if event.accepted:
            self._visible = False
        return event.accepted
    finally:
        self._closing = False


class TestModesEscape(unittest.TestCase):
    def dialog(self):
        dialog = object.__new__(W.ModesDialog)
        dialog.timer = MagicMock()
        dialog.clear_arrows = MagicMock()
        dialog.hub = MagicMock()
        dialog.can_3d = True
        dialog._fitted = True
        dialog._visible = True
        dialog._closing = False
        dialog.isVisible = lambda: dialog._visible
        dialog.close = types.MethodType(_qt_close, dialog)
        patcher = patch.object(W.QDialog, "closeEvent", _qt_dialog_close_event)
        patcher.start()
        self.addCleanup(patcher.stop)
        return dialog

    def test_escape_stops_the_animation_and_restores_the_structure(self):
        dialog = self.dialog()
        dialog.reject()  # what QDialog does on Esc
        dialog.timer.stop.assert_called_once_with()
        dialog.clear_arrows.assert_called_once_with()
        dialog.hub.load_structure_3d.assert_called_once_with(fit_camera=True)
        self.assertFalse(dialog._visible)

    def test_close_button_still_closes(self):
        # A closeEvent that defers to QDialog's would reject() -> close() -> no-op,
        # find the window still shown, and ignore the close.
        dialog = self.dialog()
        self.assertTrue(dialog.close())
        self.assertFalse(dialog._visible)
        dialog.timer.stop.assert_called_once_with()


if __name__ == "__main__":
    unittest.main()
