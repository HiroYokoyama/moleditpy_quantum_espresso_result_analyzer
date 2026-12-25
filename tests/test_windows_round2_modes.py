"""
tests/test_windows_round2_modes.py

Esc in the Gamma-point modes window runs its close cleanup, and its Close
button still closes it, against a stand-in of Qt's own close sequence.
"""

import os
import sys
import tempfile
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
        dialog.hub.redraw_structure.assert_called_once_with(fit_camera=True)
        self.assertFalse(dialog._visible)

    def test_close_button_still_closes(self):
        # A closeEvent that defers to QDialog's would reject() -> close() -> no-op,
        # find the window still shown, and ignore the close.
        dialog = self.dialog()
        self.assertTrue(dialog.close())
        self.assertFalse(dialog._visible)
        dialog.timer.stop.assert_called_once_with()


class TestLatticeOfAnotherMaterial(unittest.TestCase):
    """bcc iron in the analyzer does not name the corners of silicon's path."""

    IRON = {
        "run_settings": [["Bravais-lattice index", "3"]],
        "lattice": [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        "alat_bohr": 1.0,
    }

    def _hub(self, folder):
        hub = types.SimpleNamespace(parser=types.SimpleNamespace(data=self.IRON))
        hub.file_path = os.path.join(folder, "fe.out")
        return hub

    def test_the_files_own_run_comes_first(self):
        folder = os.path.join(os.path.dirname(__file__), "sample_outputs", "postproc")
        path = os.path.join(folder, "si_fatbands.out")
        self.assertEqual(W.lattice_for(self._hub(folder), path)[0], 2)

    def test_the_hub_counts_only_without_a_prefix_and_in_one_folder(self):
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "x.bands")
            self.assertEqual(W.lattice_for(self._hub(folder), path)[0], 3)
            other = os.path.join(folder, "other")
            self.assertEqual(W.lattice_for(self._hub(other), path), (None, None))


class TestCloseWhileSavingAGif(unittest.TestCase):
    def _save(self, on_events):
        dialog = object.__new__(W.ModesDialog)
        dialog.can_3d = dialog._fitted = True
        dialog.path = "sic.dynG"
        dialog.hub = MagicMock(_suppress_restore=False)
        dialog.timer = MagicMock()
        dialog.btn_play = MagicMock()
        dialog.arrow_names = []
        plotter = MagicMock()
        plotter.screenshot.return_value = None
        accepted = W.QDialog.DialogCode.Accepted
        with (
            patch.object(W, "HAS_PIL", True),
            patch.object(W, "QDialog") as settings,
            patch.object(W, "QFormLayout"),
            patch.object(W, "QCheckBox"),
            patch.object(W, "QDialogButtonBox"),
            patch.object(W, "QSpinBox") as spin,
            patch.object(W, "QFileDialog") as files,
            patch.object(W, "QApplication") as app,
            patch.object(W, "QMessageBox") as box,
            patch.object(dialog, "_plotter", return_value=plotter, create=True),
            patch.object(dialog, "selected_mode", return_value=None, create=True),
            patch.object(dialog, "setCursor", create=True),
            patch.object(dialog, "_draw", create=True) as draw,
            patch.object(dialog, "show_static", create=True) as rest,
        ):
            settings.DialogCode.Accepted = accepted
            settings.return_value.exec.return_value = accepted
            spin.return_value.value.return_value = 8
            files.getSaveFileName.return_value = ("m.gif", "")
            app.processEvents.side_effect = lambda: on_events(dialog)
            dialog.save_gif()
        box.critical.assert_not_called()
        return draw.call_count, rest.call_count

    def test_nothing_is_drawn_after_the_window_closed(self):
        drawn = self._save(lambda dialog: dialog.closeEvent(MagicMock()))
        self.assertEqual(drawn, (1, 0))

    def test_a_second_save_does_not_start_inside_the_first(self):
        self.assertEqual(self._save(lambda dialog: dialog.save_gif()), (8, 1))



if __name__ == "__main__":
    unittest.main()
