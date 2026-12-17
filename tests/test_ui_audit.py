"""
tests/test_ui_audit.py

Window faults found by the 2026-12 audit of the VASP analyzer, which started
as a copy of this one: the Optimization / MD window, the hub, the plugin's
openers and the Forces window.
"""

import json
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
FA = gui_harness.load_isolated("force_analysis")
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

    def test_drawing_error_does_not_escape_the_slider(self):
        """Issue #16 (G9): a 3D error reached from the slider is reported, not raised into Qt."""
        dlg = TR.TrajectoryResultDialog(MagicMock(), self.steps, context=MagicMock())
        dlg.context.draw_molecule_3d.side_effect = RuntimeError("VTK gave up")
        with patch.object(TR, "Chem", MagicMock()), patch.object(
            TR, "Point3D", MagicMock()
        ), patch.object(TR, "determine_bonds_without_dummies", MagicMock()), patch.object(
            TR, "attach_cell_to", MagicMock()
        ), patch.object(TR, "notify") as told, self.assertLogs(level="ERROR"):
            dlg.on_step_changed(1)
        self.assertIn("VTK gave up", told.call_args[0][1])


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


class TestDragReadsTheFileOnce(_HubCase):
    """Issue #16 (G9): dragging over the window read the file on every mouse move."""

    def event(self, path):
        url = MagicMock()
        url.toLocalFile.return_value = path
        event = MagicMock()
        event.mimeData.return_value.hasUrls.return_value = True
        event.mimeData.return_value.urls.return_value = [url]
        return event

    def test_one_read_per_drag(self):
        hub = self.hub()
        path = os.path.join(SAMPLES, "postproc", "si.dos")
        with patch.object(G, "detect_kind", return_value="dos") as kind:
            hub.dragEnterEvent(self.event(path))
            for _ in range(5):
                hub.dragMoveEvent(self.event(path))
            hub.dragEnterEvent(self.event(path))
        self.assertEqual(kind.call_count, 2)

    def test_unreadable_file_refused_not_raised(self):
        hub = self.hub()
        path = os.path.join(SAMPLES, "postproc", "si.dos")
        event = self.event(path)
        with patch.object(G, "detect_kind", side_effect=PermissionError("locked")), \
                self.assertLogs(level="WARNING"):
            hub.dragEnterEvent(event)
        event.ignore.assert_called_once_with()


class TestStructureSettingsKeepBoth(_HubCase):
    """Toggling one structure option must not forget the other."""

    def test_both_survive_a_new_session(self):
        hub = self.hub()
        hub._supercell_box_toggled(True)
        hub._toggle_attach_cell(False)
        again = self.hub()
        self.assertFalse(again.attach_cell)
        self.assertTrue(again.supercell_box)


class _Mol:
    """Records the atoms and properties build_molecule gives it."""

    def __init__(self):
        self.atoms, self.props = [], {}

    def AddAtom(self, atom):
        self.atoms.append(atom)
        return len(self.atoms) - 1

    def AddConformer(self, conf):
        pass

    def GetMol(self):
        return self

    def SetProp(self, key, value):
        self.props[key] = value


class _Conformer:
    def __init__(self, n=0):
        pass

    def SetAtomPosition(self, i, p):
        pass


class _Chem:
    RWMol = _Mol
    Conformer = _Conformer
    Atom = staticmethod(lambda symbol: symbol)


class TestSupercellRecord(_HubCase):
    """A supercell is handed to MoleditPy with the repeated cell, whatever box is drawn."""

    def test_record_is_the_repeated_cell(self):
        hub = self.hub(parsed("si_scf.out"), os.path.join(SAMPLES, "si_scf.out"))
        try:
            structure = hub._supercell_structure((2, 2, 2))
        except ImportError as e:  # numpy missing
            self.skipTest(str(e))
        self.assertFalse(hub.supercell_box)
        with patch.object(G, "Chem", _Chem), patch.object(
            G, "Point3D", lambda x, y, z: (x, y, z)
        ), patch.object(G, "determine_bonds_without_dummies", lambda *a, **k: None):
            mol = hub.build_molecule(structure)
        original = hub.parser.data["lattice"]
        record = json.loads(mol.props["moleditpy_cell"])["lattice"]
        self.assertEqual(len(mol.atoms), 8 * len(hub.parser.data["atoms"]))
        for row, base in zip(record, original):
            for value, one in zip(row, base):
                self.assertAlmostEqual(value, 2 * one, places=6)
        # The drawn box stays the original cell.
        self.assertEqual(structure[2], original)


class TestDrawingFailureIsReported(_HubCase):
    """A load whose structure cannot be drawn must not be reported as a success."""

    def test_load_file_warns(self):
        hub = self.hub()
        hub.context.draw_molecule_3d.side_effect = RuntimeError("VTK gave up")
        path = os.path.join(SAMPLES, "si_scf.out")
        with patch.object(G, "is_pw_output", return_value=True), patch.object(
            G, "load_qe_parser", lambda p, parent: parsed("si_scf.out")
        ), patch.object(
            hub, "build_molecule", return_value=MagicMock()
        ), patch.object(G, "QMessageBox") as box, patch.object(
            G, "notify"
        ) as told, self.assertLogs(level="ERROR"):
            hub.load_file(path)
        box.warning.assert_called_once()
        self.assertIn("VTK gave up", box.warning.call_args[0][2])
        self.assertFalse(
            any("Successfully" in c[0][1] for c in told.call_args_list), told.call_args_list
        )

    def test_success_still_says_so(self):
        hub = self.hub()
        path = os.path.join(SAMPLES, "si_scf.out")
        with patch.object(G, "is_pw_output", return_value=True), patch.object(
            G, "load_qe_parser", lambda p, parent: parsed("si_scf.out")
        ), patch.object(
            hub, "build_molecule", return_value=MagicMock()
        ), patch.object(G, "QMessageBox") as box, patch.object(G, "notify") as told:
            hub.load_file(path)
        box.warning.assert_not_called()
        self.assertTrue(any("Successfully" in c[0][1] for c in told.call_args_list))

    def test_no_rdkit_warns(self):
        """Issue #16 (G8): atoms that build_molecule cannot turn into a molecule are not a success."""
        hub = self.hub()
        path = os.path.join(SAMPLES, "si_scf.out")
        with patch.object(G, "is_pw_output", return_value=True), patch.object(
            G, "load_qe_parser", lambda p, parent: parsed("si_scf.out")
        ), patch.object(G, "Chem", None), patch.object(
            G, "QMessageBox"
        ) as box, patch.object(G, "notify"):
            hub.load_file(path)
        box.warning.assert_called_once()
        self.assertIn("RDKit is not installed", box.warning.call_args[0][2])

    def test_mismatched_positions_reported(self):
        hub = self.hub(parsed("si_scf.out"), os.path.join(SAMPLES, "si_scf.out"))
        hub.parser.data["coords"] = hub.parser.data["coords"][:-1]
        with patch.object(G, "Chem", _Chem):
            self.assertFalse(hub.load_structure_3d())
        self.assertIn("positions", hub._draw_error)

    def test_no_structure_is_not_an_error(self):
        hub = self.hub(parsed("si_scf.out"), os.path.join(SAMPLES, "si_scf.out"))
        hub.parser.data["atoms"] = []
        self.assertTrue(hub.load_structure_3d())


class TestForceReloadRefreshesTheHub(unittest.TestCase):
    """Reload from File in Forces left the main window's status and buttons stale."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        patcher = patch.object(FA, "__file__", os.path.join(self.tmp.name, "force.py"))
        patcher.start()
        self.addCleanup(patcher.stop)

    def test_reload(self):
        with open(os.path.join(SAMPLES, "h2o_relax.out"), encoding="utf-8") as f:
            full = f.read()
        running = full[: full.index("End of BFGS Geometry Optimization")]
        path = os.path.join(self.tmp.name, "h2o_relax.out")
        with open(path, "w", encoding="utf-8") as f:
            f.write(running)
        parser = P.QEParser()
        parser.load_from_memory(running, path)
        before = parser.data.get("termination_status")
        hub = MagicMock()
        hub.attach_cell = True
        fv = FA.ForceViewerDialog(hub, parser.data["gradients"], parser=parser)
        fresh = P.QEParser()
        fresh.load_from_memory(full, path)
        with patch.object(FA, "load_qe_parser", return_value=fresh), patch.object(
            FA, "QMessageBox"
        ) as box:
            fv.reload_data()
        box.critical.assert_not_called()
        self.assertNotEqual(before, fresh.data["termination_status"])
        self.assertEqual(parser.data["termination_status"], fresh.data["termination_status"])
        hub.update_file_info_labels.assert_called_once_with()
        hub.update_button_states.assert_called_once_with()

    def test_failed_reload_is_logged(self):
        parser = parsed("h2o_relax.out")
        parser.filename = os.path.join(SAMPLES, "h2o_relax.out")
        hub = MagicMock()
        hub.attach_cell = True
        fv = FA.ForceViewerDialog(hub, parser.data["gradients"], parser=parser)
        with patch.object(
            FA, "load_qe_parser", side_effect=RuntimeError("disk gone")
        ), patch.object(FA, "QMessageBox") as box, self.assertLogs(level="ERROR") as logs:
            fv.reload_data()
        box.critical.assert_called_once()
        self.assertIn("disk gone", "\n".join(logs.output))


if __name__ == "__main__":
    unittest.main()
