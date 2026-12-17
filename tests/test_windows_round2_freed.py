"""
tests/test_windows_round2_freed.py

Closed windows are deleted by Qt and forgotten by whoever kept them: the hub
itself, its analysis windows and its post-processing windows.
"""

import os
import sys
import tempfile
import types
import unittest
from unittest.mock import MagicMock, patch

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
from _parser_loader import load_standalone_parser

P = load_standalone_parser("qe_windows_round2_freed_parser")
W = gui_harness.load_isolated("postproc_windows")
G = gui_harness.load_isolated("gui")
EPSILON_FILE = os.path.join(
    os.path.dirname(os.path.abspath(__file__)),
    "sample_outputs",
    "postproc",
    "epsr_si.dat",
)


class _Signal:
    def __init__(self):
        self.slots = []

    def connect(self, slot):
        self.slots.append(slot)

    def emit(self, *args):
        for slot in list(self.slots):
            slot(*args)


class _Window:
    """A stand-in analysis window that records what was asked of it."""

    def __init__(self):
        self.destroyed = _Signal()
        self.finished = _Signal()
        self.attributes = []
        self.closed = 0

    def setAttribute(self, attribute, on=True):
        self.attributes.append((attribute, on))

    def close(self):
        self.closed += 1
        return True

    def show(self):
        pass


DELETE_ON_CLOSE = "WA_DeleteOnClose"


def _qt_attributes(module):
    """Patch *module*'s Qt.WidgetAttribute with one whose WA_DeleteOnClose compares."""
    return patch.object(
        module.Qt,
        "WidgetAttribute",
        types.SimpleNamespace(WA_DeleteOnClose=DELETE_ON_CLOSE),
    )


class TestClosedWindowsFreed(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        saved = G.__file__
        G.__file__ = os.path.join(tmp.name, "gui.py")
        self.addCleanup(setattr, G, "__file__", saved)

    def hub(self):
        recorded = []

        def set_attribute(_self, attribute, on=True):
            recorded.append((attribute, on))

        with (
            _qt_attributes(G),
            patch.object(
                G.QEResultAnalyzerDialog, "setAttribute", set_attribute, create=True
            ),
        ):
            hub = G.QEResultAnalyzerDialog(MagicMock(), P.QEParser(), "", None)
        return hub, recorded

    def test_hub_is_deleted_on_close(self):
        _hub, recorded = self.hub()
        self.assertIn((DELETE_ON_CLOSE, True), recorded)

    def test_analysis_window_is_forgotten_once_deleted(self):
        hub, _recorded = self.hub()
        window = _Window()
        with _qt_attributes(G):
            hub._show("bands_dlg", lambda: window, "Bands")
        self.assertIs(hub.bands_dlg, window)
        self.assertIn((DELETE_ON_CLOSE, True), window.attributes)
        window.destroyed.emit()  # Qt deleted it after its close
        self.assertIsNone(hub.bands_dlg)
        # Opening again does not touch the deleted window.
        again = _Window()
        with _qt_attributes(G):
            hub._show("bands_dlg", lambda: again, "Bands")
        self.assertEqual(window.closed, 0)
        self.assertIs(hub.bands_dlg, again)

    def test_late_deletion_keeps_the_replacement(self):
        hub, _recorded = self.hub()
        first, second = _Window(), _Window()
        with _qt_attributes(G):
            hub._show("dos_dlg", lambda: first, "DOS")
            hub._show("dos_dlg", lambda: second, "DOS")
        self.assertEqual(first.closed, 1)
        first.destroyed.emit()  # deleteLater runs after the new one is stored
        self.assertIs(hub.dos_dlg, second)

    def test_scf_window_is_freed(self):
        hub, _recorded = self.hub()
        hub.parser.data["scf_traces"] = [{"energies": [1.0]}]
        window = _Window()
        fake = types.ModuleType("scf_analysis")
        fake.SCFTraceDialog = lambda *_a, **_k: window
        with (
            _qt_attributes(G),
            patch.dict(sys.modules, {f"{G.__package__}.scf_analysis": fake}),
        ):
            hub.show_scf_trace()
        self.assertIn((DELETE_ON_CLOSE, True), window.attributes)
        window.destroyed.emit()
        self.assertIsNone(hub.scf_dlg)

    def test_postproc_window_is_freed_and_dropped(self):
        hub = types.SimpleNamespace(postproc_windows=[])
        window = _Window()
        with (
            _qt_attributes(W),
            patch.dict(W.WINDOWS, {"eps": lambda _hub, _path: window}),
        ):
            self.assertTrue(W.open_postproc_file(hub, EPSILON_FILE))
        self.assertEqual(hub.postproc_windows, [window])
        self.assertIn((DELETE_ON_CLOSE, True), window.attributes)
        # The modes window accepts its close without done(), so no finished.
        window.destroyed.emit()
        self.assertEqual(hub.postproc_windows, [])

    def test_postproc_window_dropped_from_the_hubs_current_list(self):
        hub = types.SimpleNamespace(postproc_windows=[])
        window = _Window()
        with (
            _qt_attributes(W),
            patch.dict(W.WINDOWS, {"eps": lambda _hub, _path: window}),
        ):
            W.open_postproc_file(hub, EPSILON_FILE)
        hub.postproc_windows = list(hub.postproc_windows)  # close-all rebuilds it
        window.finished.emit(0)
        window.destroyed.emit()
        self.assertEqual(hub.postproc_windows, [])


if __name__ == "__main__":
    unittest.main()
