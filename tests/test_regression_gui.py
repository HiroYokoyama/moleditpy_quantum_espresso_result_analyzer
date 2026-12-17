"""
tests/test_regression_gui.py

Regressions in the hub, the Optimization / MD and Forces windows, the opener's
header check and the cell helpers: what the main 3D view is left showing, how
steps are numbered, and how UTF-16 or BOM-marked files are read.
"""

import copy
import csv
import math
import os
import sys
import tempfile
import unittest
from unittest.mock import MagicMock, patch

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
import test_init
from _parser_loader import load_standalone_parser


def _load_traj_analysis():
    """traj_analysis calls matplotlib.use("QtAgg") on import.

    Once another test has imported pyplot that becomes a backend switch, which
    the stubbed Qt backend cannot make, so pyplot is hidden while it loads.
    """
    pyplot = sys.modules.pop("matplotlib.pyplot", None)
    try:
        return gui_harness.load_isolated("traj_analysis")
    finally:
        if pyplot is not None:
            sys.modules["matplotlib.pyplot"] = pyplot


G = gui_harness.load_isolated("gui")
TR = _load_traj_analysis()
FA = gui_harness.load_isolated("force_analysis")
CA = gui_harness.load_isolated("cell_analysis")
R = gui_harness.load_isolated("results")
L = gui_harness.load_isolated("loading")
INIT = test_init.M
P = load_standalone_parser("qe_regression_gui_parser")
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")


def parsed(name):
    """A QEParser loaded with the sample *name*."""
    parser = P.QEParser()
    with open(os.path.join(SAMPLES, name), encoding="utf-8") as f:
        parser.load_from_memory(f.read(), name)
    return parser


def sample_text(name):
    with open(os.path.join(SAMPLES, name), encoding="utf-8") as f:
        return f.read()


# RDKit is not needed to see which structure reaches the host: a stand-in
# molecule that records its atoms and positions.
class _Point3D:
    def __init__(self, x, y, z):
        self.x, self.y, self.z = x, y, z


class _Atom:
    def __init__(self, symbol):
        self.symbol = symbol


class _Conformer:
    def __init__(self, n=0):  # pylint: disable=unused-argument
        self.pos = {}

    def SetAtomPosition(self, i, p):
        self.pos[i] = (p.x, p.y, p.z)


class _Mol:
    def __init__(self):
        self.atoms = []
        self.conf = None
        self.props = {}

    def AddAtom(self, atom):
        self.atoms.append(atom.symbol)
        return len(self.atoms) - 1

    def AddConformer(self, conf, assignId=False):  # pylint: disable=unused-argument
        self.conf = conf

    def GetMol(self):
        return self

    def GetNumAtoms(self):
        return len(self.atoms)

    def SetProp(self, key, value):
        self.props[key] = value

    def GetConformer(self):
        return self.conf

    def GetAtomWithIdx(self, i):
        raise RuntimeError("stand-in molecule")

    def positions(self):
        return [self.conf.pos[i] for i in range(len(self.atoms))]


class _Chem:
    RWMol = _Mol
    Conformer = _Conformer
    Atom = _Atom

    @staticmethod
    def GetPeriodicTable():
        return MagicMock()


def _rounded(coords):
    return [tuple(round(float(v), 6) for v in c) for c in coords]


class _HubCase(unittest.TestCase):
    """A hub window with stand-in RDKit and settings kept in a temp directory."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = tmp.name
        for name, value in (
            ("__file__", os.path.join(tmp.name, "gui.py")),
            ("Chem", _Chem),
            ("Point3D", _Point3D),
        ):
            patcher = patch.object(G, name, value)
            patcher.start()
            self.addCleanup(patcher.stop)
        # The hub asks the package's own opener check; the throwaway package
        # the harness loads gui.py under does not run the real __init__.
        package = sys.modules[G.__package__]
        patcher = patch.object(package, "is_qe_output", INIT.is_qe_output, create=True)
        patcher.start()
        self.addCleanup(patcher.stop)

    def hub(self, name=None):
        parser = parsed(name) if name else P.QEParser()
        path = os.path.join(SAMPLES, name) if name else ""
        return G.QEResultAnalyzerDialog(MagicMock(), parser, path, MagicMock())


class TestHubLeavesNoStaleStructure(_HubCase):
    """Item 2: a file without a structure clears the previous one."""

    def test_loading_a_file_without_structure_clears_the_view(self):
        dlg = self.hub("h2o_relax.out")
        dlg.load_structure_3d(fit_camera=True)
        self.assertEqual(dlg.context.draw_molecule_3d.call_args[0][0].GetNumAtoms(), 3)
        with (
            patch.object(
                G, "load_qe_parser", lambda path, parent: parsed(os.path.basename(path))
            ),
            patch.object(G, "draw_cell_box") as box,
        ):
            dlg.load_file(os.path.join(SAMPLES, "si_error.out"))
        dlg.context.draw_molecule_3d.assert_called_with(None)
        self.assertIsNone(dlg.mw.current_mol)
        box.assert_called_with(dlg.context, None, dlg.mw)

    def test_first_draw_of_a_file_without_structure_clears_the_view(self):
        # What __init__._open_qe_file does after opening the window.
        dlg = self.hub("si_error.out")
        with patch.object(G, "draw_cell_box") as box:
            dlg.load_structure_3d(fit_camera=True)
        dlg.context.draw_molecule_3d.assert_called_once_with(None)
        box.assert_called_once_with(dlg.context, None, dlg.mw)

    def test_empty_window_leaves_the_host_alone(self):
        dlg = self.hub()
        with patch.object(G, "draw_cell_box") as box:
            dlg._toggle_attach_cell(False)
        dlg.context.draw_molecule_3d.assert_not_called()
        box.assert_not_called()


class TestPostprocWindowIsTracked(_HubCase):
    """Item 3: the Post-processing window closes with the hub and on reload."""

    def test_listed_and_initialised(self):
        dlg = self.hub("si_scf.out")
        self.assertIn("postproc_dlg", G.QEResultAnalyzerDialog.SUB_DIALOGS)
        self.assertIsNone(dlg.postproc_dlg)

    def test_closed_with_the_hub(self):
        dlg = self.hub("si_scf.out")
        child = MagicMock()
        dlg.postproc_dlg = child
        dlg.closeEvent(MagicMock())
        child.close.assert_called_once()
        self.assertIsNone(dlg.postproc_dlg)


class TestHubRefusesOtherPrograms(_HubCase):
    """Item 5: only pw.x output loads; anything else gets a message."""

    def _gaussian_log(self):
        path = os.path.join(self.tmp, "job.log")
        with open(path, "w", encoding="utf-8") as f:
            f.write(" Entering Gaussian System, Link 0=g16\n")
            f.write(" Normal termination of Gaussian 16\n")
        return path

    def test_load_file_refuses(self):
        dlg = self.hub("si_scf.out")
        before = (dlg.parser, dlg.file_path)
        with (
            patch.object(G, "load_qe_parser") as load,
            patch.object(G, "QMessageBox") as box,
            patch.object(G, "sync_main_window_file") as sync,
        ):
            dlg.load_file(self._gaussian_log())
        load.assert_not_called()
        sync.assert_not_called()
        box.warning.assert_called_once()
        self.assertEqual((dlg.parser, dlg.file_path), before)

    def test_directory_with_one_other_file_refuses(self):
        dlg = self.hub("si_scf.out")
        self._gaussian_log()
        with (
            patch.object(G, "load_qe_parser") as load,
            patch.object(G, "QMessageBox") as box,
        ):
            dlg._open_directory_path(self.tmp)
        load.assert_not_called()
        box.warning.assert_called_once()

    def test_pw_output_still_loads(self):
        dlg = self.hub()
        path = os.path.join(SAMPLES, "si_scf.out")
        with patch.object(G, "load_qe_parser", return_value=parsed("si_scf.out")):
            dlg.load_file(path)
        self.assertEqual(dlg.file_path, path)


class TestTrajectoryCloseRestoresFinal(unittest.TestCase):
    """Item 1: closing Optimization / MD leaves the final structure, not step 1."""

    def setUp(self):
        for name, value in (("Chem", _Chem), ("Point3D", _Point3D)):
            patcher = patch.object(TR, name, value)
            patcher.start()
            self.addCleanup(patcher.stop)
        self.data = parsed("h2o_relax.out").data

    def window(self, **kwargs):
        return TR.TrajectoryResultDialog(
            MagicMock(),
            self.data["scan_steps"],
            title="Optimization",
            context=MagicMock(),
            isolated=True,
            **kwargs,
        )

    def test_close_asks_the_hub_to_restore(self):
        restore = MagicMock()
        dlg = self.window(restore_structure=restore)
        dlg.on_step_changed(0)  # what opening the window queues
        dlg.context.draw_molecule_3d.reset_mock()
        dlg.closeEvent(MagicMock())
        restore.assert_called_once_with()
        dlg.context.draw_molecule_3d.assert_not_called()

    def test_close_without_a_hub_shows_the_last_step(self):
        dlg = self.window()
        dlg.on_step_changed(0)
        dlg.closeEvent(MagicMock())
        mol = dlg.context.draw_molecule_3d.call_args[0][0]
        self.assertEqual(
            _rounded(mol.positions()),
            _rounded(self.data["scan_steps"][-1]["coords"]),
        )

    def test_hub_hands_over_its_own_redraw(self):
        fake = MagicMock()
        module = type(sys)("traj_analysis")
        module.TrajectoryResultDialog = fake
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        with patch.object(G, "__file__", os.path.join(tmp.name, "gui.py")):
            hub = G.QEResultAnalyzerDialog(
                MagicMock(),
                parsed("h2o_relax.out"),
                os.path.join(SAMPLES, "h2o_relax.out"),
                MagicMock(),
            )
        with patch.dict(sys.modules, {f"{G.__package__}.traj_analysis": module}):
            hub.show_trajectory()
        self.assertEqual(
            fake.call_args.kwargs["restore_structure"], hub.redraw_structure
        )
        # Issue #16 (G5): parented to the hub, which carries the light theme.
        self.assertIs(fake.call_args.kwargs["parent"], hub)

    def test_cancelled_load_keeps_the_windows(self):
        """Issue #16 (G7): the windows of the open file close only once a new one loaded."""
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        with patch.object(G, "__file__", os.path.join(tmp.name, "gui.py")):
            hub = G.QEResultAnalyzerDialog(
                MagicMock(),
                parsed("h2o_relax.out"),
                os.path.join(SAMPLES, "h2o_relax.out"),
                MagicMock(),
            )
        parser = hub.parser
        hub.close_all_sub_dialogs = MagicMock(return_value=True)
        other = os.path.join(SAMPLES, "si_scf.out")
        with patch.object(G, "is_pw_output", return_value=True), \
                patch.object(G, "load_qe_parser", return_value=None):
            hub.load_file(other)
        hub.close_all_sub_dialogs.assert_not_called()
        self.assertIs(hub.parser, parser)
        with patch.object(G, "is_pw_output", return_value=True), \
                patch.object(G, "load_qe_parser", side_effect=RuntimeError("broken")), \
                patch.object(G.QMessageBox, "critical"):
            hub.load_file(other)
        hub.close_all_sub_dialogs.assert_not_called()

    def test_window_that_refuses_to_close_is_kept(self):
        """Issue #16 (G6): a window busy writing a GIF refuses close(); it stays tracked."""
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        with patch.object(G, "__file__", os.path.join(tmp.name, "gui.py")):
            hub = G.QEResultAnalyzerDialog(
                MagicMock(),
                parsed("h2o_relax.out"),
                os.path.join(SAMPLES, "h2o_relax.out"),
                MagicMock(),
            )
        old = MagicMock()
        old.close.return_value = False
        hub.traj_dlg = old
        factory = MagicMock()
        hub._show("traj_dlg", factory, "Optimization / MD")
        factory.assert_not_called()
        self.assertIs(hub.traj_dlg, old)
        old.raise_.assert_called_once_with()
        old.close.return_value = True
        hub._show("traj_dlg", factory, "Optimization / MD")
        self.assertIs(hub.traj_dlg, factory.return_value)


class TestTrajectoryStepsFromOne(unittest.TestCase):
    """Item 6: the plot and its tooltip number steps from 1, as the label does."""

    def setUp(self):
        self.dlg = TR.TrajectoryResultDialog(
            MagicMock(),
            parsed("h2o_relax.out").data["scan_steps"],
            title="Optimization",
            context=MagicMock(),
        )

    def test_plot_x_axis(self):
        xs = [float(p[0]) for p in self.dlg.scatter.get_offsets()]
        self.assertEqual(xs, [float(n) for n in range(1, len(self.dlg.steps) + 1)])
        self.assertEqual(self.dlg._highlight_line.get_xdata()[0], 1)

    def test_tooltip(self):
        dlg = self.dlg
        dlg.scatter.contains = MagicMock(return_value=(True, {"ind": [0]}))
        event = MagicMock()
        event.inaxes = dlg.canvas.axes
        dlg.on_hover(event)
        self.assertTrue(dlg.annot.get_text().startswith("Step 1\n"))
        dlg.on_step_changed(0)
        self.assertTrue(dlg.lbl_info.text().startswith("Step 1/"))


class TestForceFinalStep(unittest.TestCase):
    """Item 7: the final view pairs the last step's forces with its own structure."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        patcher = patch.object(FA, "__file__", os.path.join(tmp.name, "force.py"))
        patcher.start()
        self.addCleanup(patcher.stop)

    def viewer(self, calculation, bfgs):
        data = copy.deepcopy(parsed("h2o_relax.out").data)
        data["calculation"] = calculation
        data["bfgs"] = bfgs
        data["converged"] = bool(bfgs)
        # The next geometry, whose forces were never computed.
        data["coords"] = [[c + 0.5 for c in xyz] for xyz in data["coords"]]
        parser = MagicMock()
        parser.data = data
        hub = MagicMock()
        hub.attach_cell = True
        fv = FA.ForceViewerDialog(hub, data["gradients"], parser=parser)
        return fv, data

    def show_final(self, fv):
        with patch.object(fv, "update_structure") as update:
            fv.on_trajectory_change(len(fv.traj_steps))
        return update

    def test_md_uses_the_last_step(self):
        fv, data = self.viewer("md", None)
        update = self.show_final(fv)
        last = data["scan_steps"][-1]
        self.assertEqual(update.call_args[0][1], last["coords"])
        self.assertIs(fv.gradients, last["gradients"])
        self.assertIn("MD", fv.traj_label.text())
        self.assertNotIn("optimized", fv.traj_info.text())

    def test_unconverged_relax_says_so(self):
        fv, data = self.viewer("relax", None)
        update = self.show_final(fv)
        self.assertEqual(update.call_args[0][1], data["scan_steps"][-1]["coords"])
        self.assertIn("not converge", fv.traj_info.text())
        self.assertNotIn("optimized", fv.traj_info.text())

    def test_converged_relax(self):
        fv, _ = self.viewer("relax", {"scf_cycles": 6, "steps": 5})
        self.show_final(fv)
        self.assertEqual(fv.traj_info.text(), "Showing final optimized structure")

    def test_converged_damped_relax(self):
        # Damped dynamics converges without a "bfgs converged" line.
        data = parsed("si_damp_relax.out").data
        self.assertTrue(data["converged"])
        self.assertIsNone(data["bfgs"])
        parser = MagicMock()
        parser.data = data
        hub = MagicMock()
        hub.attach_cell = True
        fv = FA.ForceViewerDialog(hub, data["gradients"], parser=parser)
        self.show_final(fv)
        self.assertEqual(fv.traj_info.text(), "Showing final optimized structure")

    def test_arrows_start_on_the_last_step(self):
        fv, data = self.viewer("md", None)
        self.show_final(fv)
        fv.btn_visualize.setChecked(True)
        with patch.object(FA.pv, "Arrow") as arrow:
            fv.update_vectors()
        starts = [_rounded([c.kwargs["start"]])[0] for c in arrow.call_args_list]
        self.assertTrue(starts)
        self.assertTrue(set(starts) <= set(_rounded(data["scan_steps"][-1]["coords"])))


class TestOpenerHeaderEncodings(unittest.TestCase):
    """Item 4: the openers recognise UTF-16 and BOM-marked pw.x output."""

    def check(self, raw):
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "pw.out")
            with open(path, "wb") as f:
                f.write(raw)
            return INIT.is_qe_output(path)

    def test_encodings(self):
        text = sample_text("si_scf.out")
        for label, raw in (
            ("utf-16 (PowerShell)", text.encode("utf-16")),
            (
                "utf-16-le crlf",
                b"\xff\xfe" + text.replace("\n", "\r\n").encode("utf-16-le"),
            ),
            ("utf-16-be", b"\xfe\xff" + text.encode("utf-16-be")),
            ("utf-8 bom", b"\xef\xbb\xbf" + text.lstrip().encode("utf-8")),
            ("lone cr", text.replace("\n", "\r").encode("utf-8")),
        ):
            with self.subTest(label):
                self.assertTrue(self.check(raw))

    def test_other_programs_still_declined(self):
        self.assertFalse(self.check(" Entering Gaussian System\n".encode("utf-16")))


class TestUtf16LoneCarriageReturns(unittest.TestCase):
    """Item 10: UTF-16 text with lone CR line endings is split into lines."""

    def test_lone_cr(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "pw.out")
            with open(path, "wb") as f:
                f.write("a\rb\r\nc\n".encode("utf-16"))
            self.assertEqual(L.read_qe_text(path), "a\nb\nc\n")


class TestCellHelpers(unittest.TestCase):
    """Item 9: the Cell tab appears for a shear, and its CSV opens in Excel."""

    def test_pure_shear_changes_the_cell(self):
        # gamma 80 becomes alpha 80: a, b, c and the volume stay the same.
        cos, sin = math.cos(math.radians(80)), math.sin(math.radians(80))
        steps = [
            {"lattice": [[1, 0, 0], [cos, sin, 0], [0, 0, 1]]},
            {"lattice": [[1, 0, 0], [0, 1, 0], [0, cos, sin]]},
        ]
        first, last = R.cell_rows(steps)
        for key in ("a", "b", "c", "volume"):
            self.assertAlmostEqual(first[key], last[key], places=9)
        self.assertTrue(R.cell_changes(steps))

    def test_csv_has_a_bom(self):
        panel = object.__new__(CA.CellPanel)
        panel.output_path = ""
        panel.rows = R.cell_rows(
            [{"lattice": [[1, 0, 0], [0, 1, 0], [0, 0, 1]], "pressure_kbar": 0.0}]
        )
        panel.window = lambda: None
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "cell.csv")
            with (
                patch.object(
                    CA.QFileDialog, "getSaveFileName", return_value=(path, "")
                ),
                patch.object(CA, "notify"),
            ):
                panel.export_csv()
            with open(path, "rb") as f:
                self.assertTrue(f.read().startswith(b"\xef\xbb\xbf"))
            with open(path, encoding="utf-8-sig", newline="") as f:
                header = next(csv.reader(f))
        self.assertEqual(header[1], "a (Å)")


if __name__ == "__main__":
    unittest.main()
