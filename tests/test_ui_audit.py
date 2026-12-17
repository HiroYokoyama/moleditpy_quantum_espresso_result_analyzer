"""
tests/test_ui_audit.py

Window faults found by the 2026-12 audit of the VASP analyzer, which started
as a copy of this one: the Optimization / MD window, the hub, the plugin's
openers and the Forces window.
"""

import os
import sys
import tempfile
import unittest
from unittest.mock import MagicMock, patch

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
from _parser_loader import load_standalone_parser


def _load_traj_analysis():
    """traj_analysis calls matplotlib.use("QtAgg"); hide pyplot while it loads."""
    pyplot = sys.modules.pop("matplotlib.pyplot", None)
    try:
        return gui_harness.load_isolated("traj_analysis")
    finally:
        if pyplot is not None:
            sys.modules["matplotlib.pyplot"] = pyplot


TR = _load_traj_analysis()
G = gui_harness.load_isolated("gui")
P = load_standalone_parser("qe_ui_audit_parser")
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")


def parsed(name):
    """A QEParser loaded with the sample *name*."""
    parser = P.QEParser()
    with open(os.path.join(SAMPLES, name), encoding="utf-8") as f:
        parser.load_from_memory(f.read(), name)
    return parser


def _figure():
    """A stand-in Figure whose axes.plot() returns the 1-tuple matplotlib does."""
    fig = MagicMock()
    fig.add_subplot.return_value.plot.return_value = [MagicMock()]
    return fig


class _TrajCase(unittest.TestCase):
    def setUp(self):
        patcher = patch.object(TR, "Figure", return_value=_figure())
        patcher.start()
        self.addCleanup(patcher.stop)
        self.steps = parsed("h2o_relax.out").data["scan_steps"]


class _Hub:
    """The part of the hub the trajectory window talks to on close."""

    def __init__(self, suppress):
        self._suppress_restore = suppress
        self.restored = 0

    def redraw_structure(self):
        self.restored += 1


class TestTrajectorySaveGif(_TrajCase):
    """Save GIF reached the plotter neither on MoleditPy 5 nor without a close."""

    def test_frames_from_the_view_3d_manager_plotter(self):
        plotter = MagicMock()
        plotter.screenshot.return_value = [[[0, 0, 0, 255]]]
        mw = MagicMock(spec=["view_3d_manager"])
        mw.view_3d_manager.plotter = plotter
        dlg = TR.TrajectoryResultDialog(mw, self.steps, context=MagicMock())
        settings = MagicMock()
        settings.return_value.exec.return_value = settings.DialogCode.Accepted
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        target = os.path.join(tmp.name, "anim.gif")
        encode = MagicMock()
        with patch.object(TR, "QDialog", settings), patch.object(
            TR.QFileDialog, "getSaveFileName", return_value=(target, "")
        ), patch.object(TR, "QMessageBox") as box, patch.object(
            TR, "HAS_PIL", True
        ), patch.object(TR, "Image", MagicMock()), patch.object(
            TR, "encode_frames_to_gif", encode
        ):
            dlg.save_gif()
        box.critical.assert_not_called()
        box.warning.assert_not_called()
        self.assertEqual(plotter.screenshot.call_count, len(dlg.steps))
        self.assertEqual(len(encode.call_args[0][0]), len(dlg.steps))
        self.assertEqual(encode.call_args[0][1], target)
        self.assertTrue(dlg.btn_save_gif.isEnabled())
        self.assertFalse(dlg._gif_saving)


class TestTrajectoryFrameFailureIsReported(_TrajCase):
    """A step whose molecule cannot be built is logged and reported, not skipped silently."""

    def test_unknown_element(self):
        chem = MagicMock()
        chem.Atom.side_effect = ValueError("bad element")
        dlg = TR.TrajectoryResultDialog(MagicMock(), self.steps, context=MagicMock())
        with patch.object(TR, "Chem", chem), patch.object(TR, "Point3D", MagicMock()), patch.object(
            TR, "notify"
        ) as told, self.assertLogs(level="WARNING") as logs:
            dlg.update_structure(["Xx"], [[0.0, 0.0, 0.0]])
        self.assertIn("bad element", "\n".join(logs.output))
        self.assertIn("bad element", told.call_args[0][1])
        dlg.context.draw_molecule_3d.assert_not_called()


class TestTrajectoryCloseOnDocumentReset(_TrajCase):
    """File > New: closing the window must not draw the old structure again."""

    def window(self, hub):
        return TR.TrajectoryResultDialog(
            MagicMock(),
            self.steps,
            context=MagicMock(),
            restore_structure=hub.redraw_structure,
        )

    def test_reset_suppresses_the_restore(self):
        hub = _Hub(suppress=True)
        dlg = self.window(hub)
        dlg.parent = lambda: None  # the window has no Qt parent
        dlg.closeEvent(MagicMock())
        self.assertEqual(hub.restored, 0)
        dlg.context.draw_molecule_3d.assert_not_called()

    def test_ordinary_close_restores(self):
        hub = _Hub(suppress=False)
        dlg = self.window(hub)
        dlg.parent = lambda: None
        dlg.closeEvent(MagicMock())
        self.assertEqual(hub.restored, 1)


class _HubCase(unittest.TestCase):
    """A hub whose settings.json goes to a temporary directory."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        patcher = patch.object(G, "__file__", os.path.join(self.tmp.name, "gui.py"))
        patcher.start()
        self.addCleanup(patcher.stop)

    def hub(self, parser=None, path=""):
        return G.QEResultAnalyzerDialog(MagicMock(), parser or P.QEParser(), path, MagicMock())


class TestStructureSettingsKeepBoth(_HubCase):
    """Toggling one structure option must not forget the other."""

    def test_both_survive_a_new_session(self):
        hub = self.hub()
        hub._supercell_box_toggled(True)
        hub._toggle_attach_cell(False)
        again = self.hub()
        self.assertFalse(again.attach_cell)
        self.assertTrue(again.supercell_box)


if __name__ == "__main__":
    unittest.main()
