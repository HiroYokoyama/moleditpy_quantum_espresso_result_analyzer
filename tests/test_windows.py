"""
tests/test_windows.py

The windows added on top of the copied Gaussian ones: Properties rows, the
Bands series, the cell box, the cell on each frame, and the hub buttons.
"""

import copy
import json
import os
import re
import sys
import tempfile
import types
import unittest
from unittest.mock import MagicMock

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
from _parser_loader import load_standalone_parser

P = load_standalone_parser("qe_windows_parser")
U = gui_harness.load_isolated("utils")
PROPS = gui_harness.load_isolated("property_analysis")
BANDS = gui_harness.load_isolated("bands_analysis")
G = gui_harness.load_isolated("gui")
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")


def parsed(name):
    parser = P.QEParser()
    with open(os.path.join(SAMPLES, name), encoding="utf-8") as f:
        parser.load_from_memory(f.read(), name)
    return parser


class TestProperties(unittest.TestCase):
    def test_metal(self):
        rows = dict(PROPS.property_rows(parsed("au_scf.out").data))
        self.assertEqual(rows["Quantum ESPRESSO version"], "7.4.1")
        self.assertEqual(rows["Exchange-correlation"], "LDA")
        self.assertEqual(rows["Fermi energy"], "15.6891 eV")
        self.assertEqual(rows["Pressure"], "-32.33 kbar")
        self.assertIn("Stress xx xy xz", rows)

    def test_magnet(self):
        rows = dict(PROPS.property_rows(parsed("fe_scf.out").data))
        self.assertEqual(rows["Total magnetization"], "1.96 Bohr mag/cell")
        self.assertEqual(rows["Moment of Fe1"], "1.9942 Bohr mag (charge 6.4627 e)")

    def test_relax(self):
        rows = dict(PROPS.property_rows(parsed("n2_relax.out").data))
        self.assertEqual(rows["Final energy"], "-40.9095626781 Ry")
        self.assertNotIn("Pressure", rows)


class TestBandSeries(unittest.TestCase):
    def test_path_lengths(self):
        self.assertEqual(
            BANDS.path_distances([[0, 0, 0], [3, 4, 0], [3, 4, 1]]), [0, 5, 6]
        )

    def test_series_shifted_to_the_fermi_level(self):
        data = parsed("fe_scf.out").data
        ref, name = BANDS.reference_level(data)
        self.assertEqual((ref, name), (13.37, "Fermi energy"))
        series = BANDS.band_series(data["bands"], use_distance=False, shift=ref)
        self.assertEqual(set(series), {"up", "down"})
        xs, lines = series["up"]
        self.assertEqual(xs[0], 1)
        self.assertAlmostEqual(
            lines[0][0], data["bands"]["eigenvalues"]["up"][0][0] - ref
        )

    def test_insulator_uses_the_highest_level(self):
        self.assertEqual(
            BANDS.reference_level(parsed("si_scf.out").data),
            (5.886, "highest occupied level"),
        )

    def test_band_path_has_no_reference(self):
        self.assertEqual(BANDS.reference_level(parsed("si_bands.out").data), (None, ""))

    def test_cut_off_output_with_fewer_k_points_in_one_channel(self):
        bands = {
            "kpoints": [[0, 0, 0], [0.5, 0, 0]],
            "eigenvalues": {
                "up": [[1.0, 2.0], [1.5, 2.5], [9.0, 9.0]],
                "down": [[1.1]],
            },
        }
        series = BANDS.band_series(bands, use_distance=True)
        xs, lines = series["up"]
        self.assertEqual(xs, [0.0, 0.5])
        self.assertEqual(lines, [[1.0, 1.5], [2.0, 2.5]])
        self.assertEqual(series["down"], ([0.0], [[1.1]]))


class TestCellBox(unittest.TestCase):
    """The cell box drawn with the shared periodic cell preview."""

    def setUp(self):
        try:
            import numpy  # noqa: F401  pylint: disable=import-outside-toplevel,unused-import
        except ImportError:
            self.skipTest("numpy is not installed")
        self.plotter = MagicMock()
        self.ctx = types.SimpleNamespace(plotter=self.plotter)

    def test_box_with_axis_labels(self):
        lattice = [[5.43, 0, 0], [0, 5.43, 0], [0, 0, 5.43]]
        self.assertTrue(U.draw_cell_box(self.ctx, lattice))
        self.assertEqual(self.plotter.add_lines.call_count, 12)
        self.assertEqual(self.plotter.add_point_labels.call_count, 3)
        far = self.plotter.add_lines.call_args_list[0][0][0][1]
        self.assertAlmostEqual(float(far[0]), 5.43)

    def test_no_lattice_clears_the_box(self):
        for lattice in (None, [], [[1, 0, 0], [2, 0, 0], [0, 0, 1]]):
            self.plotter.reset_mock()
            self.assertFalse(U.draw_cell_box(self.ctx, lattice))
            self.plotter.add_lines.assert_not_called()
            self.assertEqual(self.plotter.remove_actor.call_count, 15)


class TestSupercell(unittest.TestCase):
    """The final structure repeated with the shared periodic cell model."""

    def setUp(self):
        try:
            import numpy  # noqa: F401  pylint: disable=import-outside-toplevel,unused-import
        except ImportError:
            self.skipTest("numpy is not installed")
        self.data = parsed("si_vcrelax.out").data

    def test_two_by_two_by_two(self):
        d = self.data
        cell = U.supercell(d["atoms"], d["coords"], d["lattice"], (2, 2, 2))
        self.assertEqual(len(cell.atoms), 8 * len(d["atoms"]))
        for row, big in zip(d["lattice"], cell.lattice):
            for a, b in zip(row, big):
                self.assertAlmostEqual(2 * a, float(b))
        first = cell.atoms[0]
        self.assertEqual(first.element, "Si")
        for a, b in zip(d["coords"][0], first.cart):
            self.assertAlmostEqual(a, float(b))

    def test_one_by_one_by_one_is_the_cell(self):
        d = self.data
        cell = U.supercell(d["atoms"], d["coords"], d["lattice"], (1, 1, 1))
        self.assertEqual(len(cell.atoms), len(d["atoms"]))

    def test_isolated_molecule_keeps_its_bonds_source(self):
        d = parsed("h2o_relax.out").data
        cell = U.supercell(d["atoms"], d["coords"], d["lattice"], (2, 1, 1), isolated=True)
        self.assertEqual(cell.source, "molecule")

    def test_bad_input(self):
        d = self.data
        with self.assertRaises(ValueError):
            U.supercell(d["atoms"], d["coords"], d["lattice"], (0, 1, 1))
        with self.assertRaises(ValueError):
            U.supercell(d["atoms"], d["coords"], [], (2, 2, 2))
        with self.assertRaises(ValueError):
            U.supercell([], [], d["lattice"], (2, 2, 2))


class TestCellOnFrames(unittest.TestCase):
    def test_attach(self):
        mol = MagicMock()
        U.attach_cell_to(mol, [[1, 0, 0], [0, 1, 0], [0, 0, 1]])
        record = json.loads(mol.SetProp.call_args[0][1])
        self.assertEqual(mol.SetProp.call_args[0][0], "moleditpy_cell")
        self.assertEqual(record["lattice"][2], [0, 0, 1])

    def test_switched_off_or_missing(self):
        mol = MagicMock()
        U.attach_cell_to(mol, [[1, 0, 0], [0, 1, 0], [0, 0, 1]], enabled=False)
        U.attach_cell_to(mol, [])
        mol.SetProp.assert_not_called()


class TestHubButtons(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        saved = G.__file__
        G.__file__ = os.path.join(tmp.name, "gui.py")
        self.addCleanup(setattr, G, "__file__", saved)

    def dialog(self, name):
        return G.QEResultAnalyzerDialog(
            MagicMock(), parsed(name), os.path.join(SAMPLES, name), MagicMock()
        )

    def enabled(self, name):
        dlg = self.dialog(name)
        return {
            attr: getattr(dlg, attr).isEnabled()
            for attr in (
                "btn_traj",
                "btn_forces",
                "btn_scf",
                "btn_bands",
                "btn_dos",
                "btn_props",
            )
        }

    def test_relax(self):
        self.assertEqual(
            self.enabled("n2_relax.out"),
            {
                "btn_traj": True,
                "btn_forces": True,
                "btn_scf": True,
                "btn_bands": True,
                "btn_dos": True,
                "btn_props": True,
            },
        )

    def test_variable_cell(self):
        state = self.enabled("si_vcrelax.out")
        self.assertEqual(len(state), 6)
        self.assertTrue(all(state.values()))

    def test_single_point_has_no_trajectory(self):
        state = self.enabled("si_bands_scf.out")
        self.assertFalse(state["btn_traj"])
        self.assertFalse(state["btn_forces"])  # no tprnfor in this input

    def test_bands_run(self):
        state = self.enabled("si_bands.out")
        self.assertTrue(state["btn_bands"])
        self.assertFalse(state["btn_traj"])

    def test_failed_run(self):
        state = self.enabled("si_error.out")
        self.assertEqual([k for k, v in state.items() if v], ["btn_props"])

    def test_single_point_message(self):
        dlg = self.dialog("si_scf.out")
        with unittest.mock.patch.object(G, "QMessageBox") as box:
            dlg.show_trajectory()
        box.information.assert_called_once()


if __name__ == "__main__":
    unittest.main()


R = gui_harness.load_isolated("results")
DOS = gui_harness.load_isolated("dos_analysis")
SCF = gui_harness.load_isolated("scf_analysis")


class TestDOS(unittest.TestCase):
    def test_available(self):
        self.assertTrue(R.dos_available(parsed("si_scf.out").data))
        self.assertTrue(R.dos_available(parsed("fe_scf.out").data))
        self.assertFalse(R.dos_available(parsed("si_bands.out").data))

    def test_dos_unavailable_without_finite_eigenvalues(self):
        data = copy.deepcopy(parsed("si_scf.out").data)
        for per_k in data["bands"]["eigenvalues"].values():
            for values in per_k:
                values[:] = [float("nan")] * len(values)
        self.assertFalse(R.dos_available(data))
        self.assertFalse(R.dos_available(parsed("si_error.out").data))

    def test_silicon_holds_eight_valence_electrons(self):
        data = parsed("si_scf.out").data
        sigma = 0.05
        grid = DOS.energy_grid(data, sigma)
        dos = DOS.gaussian_dos(data, grid, sigma)["none"]
        # Midway into the gap, above the highest occupied level.
        self.assertAlmostEqual(
            DOS.integrate(grid, dos, data["homo_ev"] + 0.3), 8.0, places=2
        )

    def test_iron_both_spins(self):
        data = parsed("fe_scf.out").data
        grid = DOS.energy_grid(data, 0.1)
        dos = DOS.gaussian_dos(data, grid, 0.1)
        self.assertEqual(set(dos), {"up", "down"})
        up = DOS.integrate(grid, dos["up"], data["fermi_energy_ev"])
        down = DOS.integrate(grid, dos["down"], data["fermi_energy_ev"])
        self.assertAlmostEqual(up + down, 8.0, delta=0.5)
        self.assertGreater(up, down)

    def test_pure_python_matches_numpy(self):
        data = parsed("si_scf.out").data
        grid = DOS.energy_grid(data, 0.2, points=200)
        fast = DOS.gaussian_dos(data, grid, 0.2)["none"]
        saved = DOS.np
        DOS.np = None
        try:
            slow = DOS.gaussian_dos(data, grid, 0.2)["none"]
        finally:
            DOS.np = saved
        for a, b in zip(fast, slow):
            # The loop stops at 6 sigma; numpy sums the whole tail.
            self.assertAlmostEqual(a, b, places=7)


class TestCellTable(unittest.TestCase):
    def test_parameters(self):
        p = R.cell_parameters([[2, 0, 0], [0, 3, 0], [0, 0, 4]])
        self.assertEqual((p["a"], p["b"], p["c"]), (2, 3, 4))
        self.assertAlmostEqual(p["gamma"], 90.0)
        self.assertAlmostEqual(p["volume"], 24.0)
        fcc = R.cell_parameters([[0, 1, 1], [1, 0, 1], [1, 1, 0]])
        self.assertAlmostEqual(fcc["alpha"], 60.0)

    def test_vc_relax_rows(self):
        steps = parsed("si_vcrelax.out").data["scan_steps"]
        rows = R.cell_rows(steps)
        self.assertEqual(len(rows), 7)
        self.assertAlmostEqual(rows[1]["volume"], 41.66588, places=3)
        self.assertEqual(rows[0]["pressure"], -101.73)
        self.assertTrue(R.cell_changes(steps))

    def test_fixed_cell_does_not_change(self):
        self.assertFalse(R.cell_changes(parsed("n2_relax.out").data["scan_steps"]))
        self.assertFalse(R.cell_changes(parsed("si_md.out").data["scan_steps"]))


class TestPropertyTabs(unittest.TestCase):
    def test_rows(self):
        data = parsed("si_scf.out").data
        self.assertIn("Symmetry", dict(PROPS.property_rows(data)))
        k = PROPS.kpoint_rows(data)
        self.assertEqual(k[0], [1, "-0.1250000", "0.1250000", "0.1250000", "0.0625000"])
        t = PROPS.timing_rows(data)
        self.assertEqual(t[-1], ["PWSCF", "", "0.13s", "0.19s", ""])


class TestScfMagnetization(unittest.TestCase):
    def test_detected(self):
        self.assertTrue(SCF.has_magnetization(parsed("fe_scf.out").data["scf_traces"]))
        self.assertFalse(SCF.has_magnetization(parsed("si_scf.out").data["scf_traces"]))

    def test_noncollinear_total_labelled_as_a_length(self):
        """Issue #16 (G11): a noncollinear run's total magnetization is |m|, not a signed total."""
        labels = dict(SCF.magnetization_quantities(parsed("fe_noncolin_scf.out").data["scf_traces"]))
        self.assertEqual(labels["magnetization"], "|Total magnetization| (Bohr mag/cell)")
        labels = dict(SCF.magnetization_quantities(parsed("fe_scf.out").data["scf_traces"]))
        self.assertEqual(labels["magnetization"], "Total magnetization (Bohr mag/cell)")


ENERGY = gui_harness.load_isolated("energy_analysis")


class TestEnergyTermsTab(unittest.TestCase):
    def test_rows_in_ry_and_ev_with_the_total_last(self):
        rows = ENERGY.energy_rows(parsed("au_scf.out").data)
        self.assertEqual(rows[0][0], "smearing contrib. (-TS)")
        self.assertEqual(rows[-1][:2], ["Total energy", "-66.84229297"])
        one = dict((r[0], r) for r in rows)["one-electron contribution"]
        self.assertEqual(one[1], "8.35089760")
        self.assertAlmostEqual(float(one[2]), 8.35089760 * 13.605693122990, places=5)

    def test_none_for_md(self):
        self.assertEqual(ENERGY.energy_rows(parsed("si_md.out").data), [])

    def test_hybrid_corrections_not_shown_as_terms_of_the_total(self):
        rows = ENERGY.energy_rows(parsed("si_pbe0_scf.out").data)
        self.assertEqual(rows[0][0], "- averaged Fock potential")
        self.assertTrue(rows[-1][0].startswith("Total energy (not their sum"))
        self.assertEqual(rows[-1][1], "-15.65248801")
        au = ENERGY.energy_rows(parsed("au_scf.out").data)
        self.assertEqual(au[-1][0], "Total energy")


try:
    import matplotlib  # noqa: F401
    import numpy  # noqa: F401

    HAS_PLOT = True
except ImportError:
    HAS_PLOT = False


@unittest.skipUnless(HAS_PLOT, "matplotlib and numpy are needed to draw")
class TestConvergenceGraph(unittest.TestCase):
    def test_vc_relax_draws_the_cell_gradient(self):
        from matplotlib.figure import Figure

        forces = gui_harness.load_isolated("force_analysis")
        graph = object.__new__(forces.ConvergenceGraphDialog)
        graph.figure = Figure()
        steps = parsed("si_vcrelax.out").data["scan_steps"]
        graph.plot_data(steps, None)
        labels = [line.get_label() for ax in graph.figure.axes for line in ax.lines]
        self.assertIn("Cell Grad (kbar)", labels)
        self.assertIn("Max Force (Ry/Bohr)", labels)
