"""
tests/test_regression_display.py

The display fixes of 0.4.1: what the windows show and label was wrong or
missing, while the numbers behind them were right.

 1. The supercell boxes and the 3D view agree after any redraw.
 2. The DOS stays fast for runs with many k points and bands.
 3. The threshold graph and its CSV carry pw.x's thresholds.
 4. "Scan Points" is only offered for a run of several optimizations.
 5. OpenMP runs show their MPI processes and threads.
 6. A running nscf is not called "bands".
 7. Labels and units of the DOS, Bands and Properties windows.
 8. The Forces window names MD and SCF runs as such.
 9. The Bohr radius is QE 7's.
"""

import copy
import csv
import math
import os
import random
import re
import sys
import tempfile
import time
import unittest
from unittest.mock import MagicMock, patch

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
from _parser_loader import load_standalone_parser

P = load_standalone_parser("qe_display_parser")
G = gui_harness.load_isolated("gui")
DOS = gui_harness.load_isolated("dos_analysis")
BANDS = gui_harness.load_isolated("bands_analysis")
PROPS = gui_harness.load_isolated("property_analysis")
FA = gui_harness.load_isolated("force_analysis")
CONST = gui_harness.load_isolated("constants")
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")

try:
    import numpy  # noqa: F401

    HAS_NUMPY = DOS.np is not None
except ImportError:
    HAS_NUMPY = False


def read(name):
    with open(os.path.join(SAMPLES, name), encoding="utf-8") as f:
        return f.read()


def parse_text(text, path="run.out"):
    parser = P.QEParser()
    parser.load_from_memory(text, path)
    return parser


def parsed(name):
    return parse_text(read(name), os.path.join(SAMPLES, name))


def settings(parser):
    return dict(parser.data["settings"])


def _load_traj_analysis():
    pyplot = sys.modules.pop("matplotlib.pyplot", None)
    try:
        return gui_harness.load_isolated("traj_analysis")
    finally:
        if pyplot is not None:
            sys.modules["matplotlib.pyplot"] = pyplot


TR = _load_traj_analysis()


class _HubCase(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        patcher = patch.object(G, "__file__", os.path.join(tmp.name, "gui.py"))
        patcher.start()
        self.addCleanup(patcher.stop)

    def hub(self, name):
        return G.QEResultAnalyzerDialog(
            MagicMock(), parsed(name), os.path.join(SAMPLES, name), MagicMock()
        )


class TestSupercellStaysShown(_HubCase):
    """Item 6: redraws for another reason keep the repeats the boxes show."""

    def setUp(self):
        super().setUp()
        self.dlg = self.hub("si_scf.out")
        try:
            self.dlg._supercell_structure((2, 1, 1))
        except ImportError as e:  # numpy missing
            self.skipTest(str(e))
        for spin, value in zip(self.dlg.supercell_spins, (2, 2, 2)):
            spin.setValue(value)

    def drawn_atoms(self, action):
        with patch.object(self.dlg, "load_structure_3d") as load:
            action()
        structure = load.call_args.kwargs.get("structure")
        return len(structure[0]) if structure else len(self.dlg.parser.data["atoms"])

    def test_unit_cell_toggle_keeps_the_supercell(self):
        with patch.object(G, "save_section"):
            self.assertEqual(
                self.drawn_atoms(lambda: self.dlg._toggle_attach_cell(False)), 16
            )

    def test_trajectory_close_keeps_the_supercell(self):
        self.assertEqual(self.drawn_atoms(self.dlg.redraw_structure), 16)

    def test_one_cell_draws_the_cell(self):
        for spin in self.dlg.supercell_spins:
            spin.setValue(1)
        with patch.object(self.dlg, "load_structure_3d") as load:
            self.dlg.redraw_structure()
        self.assertIsNone(load.call_args.kwargs.get("structure"))

    def test_failed_supercell_resets_the_boxes(self):
        with patch.object(
            self.dlg, "_supercell_structure", side_effect=ValueError("no cell")
        ), patch.object(self.dlg, "load_structure_3d") as load:
            self.dlg.redraw_structure()
        self.assertIsNone(load.call_args.kwargs.get("structure"))
        self.assertEqual([s.value() for s in self.dlg.supercell_spins], [1, 1, 1])

    def test_presets_set_the_repeats_and_show(self):
        labels = [b.text() for b in self.dlg.supercell_presets]
        self.assertEqual(labels, ["1x1x1", "2x2x2", "3x3x3"])
        with patch.object(self.dlg, "show_supercell") as show:
            self.dlg.supercell_presets[2].clicked.emit()
        self.assertEqual([s.value() for s in self.dlg.supercell_spins], [3, 3, 3])
        show.assert_called_once()

    def test_supercell_keeps_the_original_cell_box(self):
        atoms, _coords, lattice = self.dlg._supercell_structure((2, 2, 2))[:3]
        self.assertEqual(len(atoms), 16)
        self.assertEqual(lattice, self.dlg.parser.data["lattice"])

    def test_whole_supercell_box_can_be_chosen(self):
        self.dlg.supercell_box = True
        lattice = self.dlg._supercell_structure((2, 2, 2))[2]
        original = self.dlg.parser.data["lattice"]
        self.assertAlmostEqual(lattice[0][1], 2 * original[0][1])

    def test_toggle_saves_and_redraws(self):
        with patch.object(G, "save_section") as save, patch.object(
            self.dlg, "redraw_structure"
        ) as redraw:
            self.dlg._supercell_box_toggled(True)
        self.assertTrue(self.dlg.supercell_box)
        self.assertEqual(
            save.call_args.args[2],
            {"attach_cell": self.dlg.attach_cell, "supercell_box": True},
        )
        self.assertEqual(self.dlg.supercell_box_button.text(), "Box: whole")
        with patch.object(G, "save_section"), patch.object(self.dlg, "redraw_structure"):
            self.dlg._supercell_box_toggled(False)
        self.assertEqual(self.dlg.supercell_box_button.text(), "Box: cell")
        redraw.assert_called_once()


def _many_levels(n_k, n_bands, seed=1):
    rng = random.Random(seed)
    return {
        "bands": {
            "eigenvalues": {
                "none": [
                    [rng.uniform(-20.0, 30.0) for _ in range(n_bands)]
                    for _ in range(n_k)
                ]
            }
        },
        "kpoint_list": [{"weight": 2.0 / n_k} for _ in range(n_k)],
    }


class TestDosSpeed(unittest.TestCase):
    """Item 7: each level touches only the grid within 6 sigma of it."""

    @unittest.skipUnless(HAS_NUMPY, "numpy not installed")
    def test_numpy_matches_the_pure_python_loop(self):
        data = _many_levels(6, 12)
        data["bands"]["eigenvalues"]["none"][2][3] = math.nan
        energies = DOS.energy_grid(data, 0.15)
        fast = DOS.gaussian_dos(data, energies, 0.15)["none"]
        with patch.object(DOS, "np", None):
            slow = DOS.gaussian_dos(data, energies, 0.15)["none"]
        self.assertEqual(len(fast), len(slow))
        for a, b in zip(fast, slow):
            self.assertAlmostEqual(a, b, places=10)

    @unittest.skipUnless(HAS_NUMPY, "numpy not installed")
    def test_many_levels_stay_fast(self):
        # 1000 k points x 200 bands on a 12 500-point grid: the old code
        # evaluated 2.5e9 Gaussians here.
        data = _many_levels(1000, 200)
        energies = DOS.energy_grid(data, 0.02)
        start = time.perf_counter()
        dos = DOS.gaussian_dos(data, energies, 0.02)["none"]
        elapsed = time.perf_counter() - start
        self.assertLess(elapsed, 10.0)
        # Weights sum to 2 per k point: two electrons a band.
        self.assertAlmostEqual(DOS.integrate(energies, dos, 1e9), 400.0, places=3)

    def test_level_outside_the_grid(self):
        data = {
            "bands": {"eigenvalues": {"none": [[100.0]]}},
            "kpoint_list": [{"weight": 2.0}],
        }
        dos = DOS.gaussian_dos(data, [0.0, 0.1, 0.2], 0.1)["none"]
        self.assertEqual(dos, [0.0, 0.0, 0.0])


class TestThresholds(unittest.TestCase):
    """Item 8: pw.x's thresholds reach the steps, the graph and its CSV."""

    def test_relax_marks_each_test(self):
        steps = parsed("h2o_relax.out").data["scan_steps"]
        last, before = steps[-1]["convergence"], steps[-2]["convergence"]
        self.assertEqual(last["energy change"]["tolerance"], 1.0e-4)
        self.assertEqual(last["max gradient"]["tolerance"], 1.0e-3)
        self.assertEqual(last["energy change"]["converged"], "YES")
        self.assertEqual(last["max gradient"]["converged"], "YES")
        # Gradient error 1.1E-03 against 1.0E-03.
        self.assertEqual(before["max gradient"]["converged"], "NO")
        self.assertEqual(last["rms gradient"]["converged"], "INFO")
        self.assertNotIn("tolerance", last["rms gradient"])

    def test_vc_relax_cell_threshold(self):
        steps = parsed("si_vcrelax.out").data["scan_steps"]
        cell = [s["convergence"]["cell gradient"] for s in steps if "cell gradient" in s["convergence"]]
        self.assertEqual(cell[0]["tolerance"], 0.5)
        self.assertEqual(cell[0]["converged"], "NO")
        self.assertEqual(cell[-1]["converged"], "YES")

    def test_md_has_none(self):
        steps = parsed("si_md.out").data["scan_steps"]
        for step in steps:
            for value in step["convergence"].values():
                self.assertEqual(value["converged"], "INFO")
                self.assertNotIn("tolerance", value)

    def test_header_only(self):
        # A threshold printed later in the run does not count.
        self.assertEqual(
            P.__package__ and sys.modules[P.__package__ + ".parser_steps"].ionic_thresholds(
                ["     Self-consistent Calculation", "     force convergence thresh. = 1.0E-03"]
            ),
            {},
        )

    def test_graph_draws_the_threshold(self):
        try:
            from matplotlib.figure import Figure
        except ImportError:
            self.skipTest("matplotlib not installed")
        if not HAS_NUMPY:
            self.skipTest("numpy not installed")
        graph = object.__new__(FA.ConvergenceGraphDialog)
        graph.figure = Figure()
        graph.plot_data(parsed("h2o_relax.out").data["scan_steps"], None, "Max Force (Ry/Bohr)")
        flat = [
            list(line.get_ydata())
            for ax in graph.figure.axes
            for line in ax.lines
            if line.get_linestyle() == "--"
        ]
        self.assertIn([1.0e-3, 1.0e-3], flat)

    def test_csv_has_tolerance_and_status(self):
        graph = object.__new__(FA.ConvergenceGraphDialog)
        graph.traj_steps = parsed("h2o_relax.out").data["scan_steps"]
        with tempfile.TemporaryDirectory() as tmp:
            out = os.path.join(tmp, "conv.csv")
            dialog = MagicMock()
            dialog.getSaveFileName.return_value = (out, "")
            with gui_harness.qt_available(QFileDialog=dialog), patch.object(
                FA, "QMessageBox"
            ):
                graph.export_csv()
            with open(out, encoding="utf-8") as f:
                rows = list(csv.DictReader(f))
        self.assertEqual(rows[-1]["Max Force (Ry/Bohr) Tolerance"], "0.001")
        self.assertEqual(rows[-1]["Max Force (Ry/Bohr) Converged"], "YES")
        self.assertEqual(rows[-2]["Max Force (Ry/Bohr) Converged"], "NO")


class TestScanPointsHidden(unittest.TestCase):
    """Item 10: a relax or MD run is one scan point; the choice is not offered."""

    def test_relax(self):
        dlg = TR.TrajectoryResultDialog(
            MagicMock(),
            parsed("h2o_relax.out").data["scan_steps"],
            title="Optimization",
            context=MagicMock(),
        )
        self.assertFalse(dlg.radio_scan.isVisible())
        self.assertFalse(dlg.radio_full.isVisible())
        self.assertFalse(dlg.showing_scan_points)
        self.assertEqual(len(dlg.steps), len(dlg.all_steps))


_OPENMP = (
    "     Parallel version (MPI & OpenMP), running on      16 processor cores\n"
    "     Number of MPI processes:                 4\n"
    "     Threads/MPI process:                     4\n"
)


class TestOpenMP(unittest.TestCase):
    """Item 11: the hybrid and the serial multi-threaded headers."""

    def setUp(self):
        self.text = read("si_scf.out")
        self.mpi = re.search(r"     Parallel version \(MPI\), running on .*\n", self.text)
        self.assertIsNotNone(self.mpi)

    def test_mpi_and_openmp(self):
        text = self.text.replace(self.mpi.group(0), _OPENMP)
        rows = settings(parse_text(text))
        self.assertEqual(rows["MPI processes"], "4")
        self.assertEqual(rows["OpenMP threads per MPI process"], "4")
        self.assertEqual(list(rows)[:2], ["MPI processes", "OpenMP threads per MPI process"])

    def test_serial_multi_threaded(self):
        text = self.text.replace(
            self.mpi.group(0),
            "     Serial multi-threaded version, running on    8 processor cores\n",
        )
        text = re.sub(r"(?m)^.*MPI processes distributed on.*\n", "", text)
        rows = settings(parse_text(text))
        self.assertEqual(rows["MPI processes"], "1")
        self.assertEqual(rows["OpenMP threads per MPI process"], "8")

    def test_mpi_only_unchanged(self):
        rows = settings(parse_text(self.text))
        self.assertEqual(rows["MPI processes"], "4")
        self.assertNotIn("OpenMP threads per MPI process", rows)


class TestRunningNscf(unittest.TestCase):
    """Item 12: the input beside a running output says nscf or bands."""

    def setUp(self):
        text = read("si_bands.out")
        self.running = text[: text.index("End of band structure calculation")]
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.out = os.path.join(self.tmp.name, "run.out")

    def write_input(self, calculation):
        with open(os.path.join(self.tmp.name, "run.in"), "w", encoding="utf-8") as f:
            f.write(read("si_bands.in").replace("'bands'", f"'{calculation}'"))

    def test_running_nscf(self):
        self.write_input("nscf")
        self.assertEqual(parse_text(self.running, self.out).data["calculation"], "nscf")

    def test_running_bands(self):
        self.write_input("bands")
        self.assertEqual(parse_text(self.running, self.out).data["calculation"], "bands")

    def test_running_without_input(self):
        self.assertEqual(parse_text(self.running, self.out).data["calculation"], "bands")

    def test_finished_bands_ignores_the_input(self):
        self.write_input("nscf")
        self.assertEqual(
            parse_text(read("si_bands.out"), self.out).data["calculation"], "bands"
        )


class TestLabelsAndUnits(unittest.TestCase):
    """Item 13."""

    def test_dos_sigma_label(self):
        labels = []
        with patch.object(DOS, "QLabel", side_effect=lambda text="": labels.append(text) or MagicMock()):
            DOS.DOSDialog(None, parsed("si_scf.out").data)
        self.assertIn("Gaussian σ (eV):", labels)
        self.assertNotIn("Broadening (eV):", labels)

    def test_dos_count_names_the_spins(self):
        self.assertEqual(DOS.count_text({"none": 8.0}), "8.00")
        self.assertEqual(
            DOS.count_text({"up": 4.6, "down": 3.4}),
            "spin up 4.60 + spin down 3.40 = 8.00",
        )

    def test_dos_csv_reference_columns(self):
        one = DOS.reference_columns(
            {"none": 6.5, "up": 6.5, "down": 6.5}, "Fermi energy", ["none"]
        )
        self.assertEqual(one, [("E - Fermi energy (eV, Fermi energy = 6.5000 eV)", 6.5)])
        two = DOS.reference_columns(
            {"up": 13.5, "down": 13.1}, "Fermi energy of each spin", ["up", "down"]
        )
        self.assertEqual([level for _, level in two], [13.5, 13.1])
        self.assertIn("spin up", two[0][0])
        self.assertEqual(DOS.reference_columns({}, "", ["none"]), [])

    def test_dos_csv(self):
        dialog = DOS.DOSDialog(None, parsed("fe_scf.out").data)
        with tempfile.TemporaryDirectory() as tmp:
            out = os.path.join(tmp, "dos.csv")
            with patch.object(DOS, "QFileDialog") as files, patch.object(DOS, "notify"):
                files.getSaveFileName.return_value = (out, "")
                dialog.export_csv()
            with open(out, encoding="utf-8") as f:
                reader = csv.reader(f)
                header = next(reader)
                first = next(reader)
        self.assertEqual(header[0], "Energy (eV)")
        self.assertTrue(header[1].startswith("E - Fermi energy"))
        level = dialog.reference
        self.assertAlmostEqual(float(first[1]), float(first[0]) - level, places=9)

    def test_bands_csv(self):
        data = parsed("si_bands.out").data
        dialog = BANDS.BandsDialog(None, data)
        with tempfile.TemporaryDirectory() as tmp:
            out = os.path.join(tmp, "bands.csv")
            with patch.object(BANDS, "QFileDialog") as files, patch.object(
                BANDS, "notify"
            ):
                files.getSaveFileName.return_value = (out, "")
                dialog.export_csv()
            with open(out, encoding="utf-8") as f:
                reader = csv.reader(f)
                header = next(reader)
                first = next(reader)
        self.assertEqual(
            header[:7],
            [
                "Spin",
                "k index",
                "kx (2π/alat)",
                "ky (2π/alat)",
                "kz (2π/alat)",
                "Path length (2π/alat)",
                "Valence band maximum (eV)",
            ],
        )
        self.assertAlmostEqual(float(first[6]), dialog.gap["vbm"]["energy"])
        self.assertEqual(header[7], "Band 1 (eV)")

    def test_site_moment_units(self):
        rows = dict(PROPS.property_rows(parsed("fe_scf.out").data))
        self.assertTrue(rows["Moment of Fe1"].endswith(" e)"))
        self.assertIn(" Bohr mag (charge ", rows["Moment of Fe1"])

    def test_kpoint_table_units(self):
        headers = []

        def table(heads, rows, **_kwargs):
            headers.append(heads)
            return MagicMock()

        with patch.object(PROPS, "_make_table", side_effect=table):
            PROPS.PropertiesDialog(None, parsed("si_scf.out").data)
        self.assertIn(
            ["#", "kx (2π/alat)", "ky (2π/alat)", "kz (2π/alat)", "Weight"], headers
        )


class TestForcesWording(unittest.TestCase):
    """Item 14: the step box and graph axis name the run's own steps."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        patcher = patch.object(FA, "__file__", os.path.join(tmp.name, "force.py"))
        patcher.start()
        self.addCleanup(patcher.stop)

    def viewer(self, name):
        data = copy.deepcopy(parsed(name).data)
        parser = MagicMock()
        parser.data = data
        hub = MagicMock()
        hub.attach_cell = True
        return FA.ForceViewerDialog(hub, data["gradients"], parser=parser)

    def test_md(self):
        fv = self.viewer("si_md.out")
        n = len(fv.traj_steps)
        self.assertEqual(fv._trajectory_title(), f"MD Trajectory ({n} steps)")
        self.assertEqual(fv._step_name(), "MD Step")

    def test_relax(self):
        fv = self.viewer("h2o_relax.out")
        self.assertTrue(fv._trajectory_title().startswith("Optimization Trajectory ("))
        self.assertEqual(fv._step_name(), "Optimization Step")

    def test_scf(self):
        fv = self.viewer("si_scf.out")
        self.assertEqual(fv._trajectory_title(), "Computed Structures (1 step)")
        self.assertEqual(fv._step_name(), "Step")


class TestBohr(unittest.TestCase):
    """Item 15: BOHR_RADIUS_ANGS of QE 7 (CODATA 2018)."""

    def test_value(self):
        self.assertEqual(CONST.BOHR_TO_ANGSTROM, 0.529177210903)


if __name__ == "__main__":
    unittest.main()
