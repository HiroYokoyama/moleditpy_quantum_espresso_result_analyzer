"""
tests/test_gui.py

The hub window against the Qt stand-ins of gui_harness: the cell record, the
status and summary lines, the buttons, and the molecule handed to MoleditPy.
"""

import json
import math
import os
import sys
import tempfile
import unittest
from unittest.mock import MagicMock, patch

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
from _parser_loader import load_standalone_parser

G = gui_harness.load_isolated("gui")
U = gui_harness.load_isolated("utils")
PROPS = gui_harness.load_isolated("property_analysis")
P = load_standalone_parser("qe_gui_parser")
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")

try:
    from rdkit import Chem  # noqa: F401

    HAS_RDKIT = G.Chem is not None
except ImportError:
    HAS_RDKIT = False


def parsed(name):
    """A QEParser loaded with the sample *name*."""
    parser = P.QEParser()
    with open(os.path.join(SAMPLES, name), encoding="utf-8") as f:
        parser.load_from_memory(f.read(), name)
    return parser


class _Case(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        saved = G.__file__
        G.__file__ = os.path.join(tmp.name, "gui.py")
        self.addCleanup(setattr, G, "__file__", saved)

    def dialog(self, name=None):
        parser = parsed(name) if name else P.QEParser()
        path = os.path.join(SAMPLES, name) if name else ""
        context = MagicMock()
        return G.QEResultAnalyzerDialog(MagicMock(), parser, path, context)


class TestCellRecord(unittest.TestCase):
    def test_record(self):
        record = json.loads(U.cell_property_json([[1, 0, 0], [0, 2, 0], [0, 0, 3]]))
        self.assertEqual(record["version"], 1)
        self.assertEqual(record["lattice"], [[1, 0, 0], [0, 2, 0], [0, 0, 3]])
        self.assertEqual(record["pbc"], [True, True, True])

    def test_degenerate_or_broken_cells_give_none(self):
        self.assertIsNone(U.cell_property_json([[1, 0, 0], [2, 0, 0], [0, 0, 1]]))
        self.assertIsNone(
            U.cell_property_json([[math.nan, 0, 0], [0, 1, 0], [0, 0, 1]])
        )


class TestStatusAndSummary(unittest.TestCase):
    def test_status_colours(self):
        self.assertEqual(G.status_kind("Terminated normally"), "ok")
        self.assertEqual(G.status_kind("SCF not converged"), "warn")
        self.assertEqual(G.status_kind("Running"), "warn")
        self.assertEqual(
            G.status_kind("Terminated (geometry not converged)"), "warn"
        )
        self.assertEqual(G.status_kind("No file loaded"), "idle")
        self.assertEqual(G.status_kind("Error termination (readpp: x)"), "error")

    def test_metal_values_are_in_properties(self):
        # The file panel no longer lists energies; Properties has each one.
        rows = dict(PROPS.property_rows(parsed("au_scf.out").data))
        self.assertEqual(rows["Calculation"], "scf")
        self.assertTrue(rows["Total energy"].startswith("-66.84229297 Ry"))
        self.assertEqual(rows["Fermi energy"], "15.6891 eV")

    def test_relax_values_are_in_properties(self):
        rows = dict(PROPS.property_rows(parsed("si_vcrelax.out").data))
        self.assertEqual(rows["Calculation"], "vc-relax")
        self.assertEqual(rows["Final enthalpy"], "-15.8861415732 Ry")
        self.assertEqual(rows["BFGS steps"], "5 (6 SCF cycles)")
        self.assertTrue(rows["Total energy"].startswith("-15.88483295 Ry"))
        self.assertEqual(rows["Highest occupied level"], "6.1208 eV")

    def test_makov_payne_energy_is_listed_below_the_plain_one(self):
        data = dict(parsed("si_scf.out").data, makov_payne_energy_ry=-15.5)
        labels = [label for label, _value in PROPS.property_rows(data)]
        i = labels.index("Total energy")
        self.assertEqual(labels[i + 1], "Total energy with Makov-Payne correction")
        terms = PROPS.energy_rows(data)
        self.assertEqual(terms[-2][0], "Total energy")
        self.assertEqual(terms[-1][1], "-15.50000000")

    def test_no_bfgs_row_without_bfgs(self):
        rows = dict(PROPS.property_rows(parsed("au_scf.out").data))
        self.assertNotIn("BFGS steps", rows)


class TestWindow(_Case):
    def test_loaded_file(self):
        dlg = self.dialog("si_scf.out")
        self.assertEqual(dlg.lbl_status.text(), "Status: Terminated normally")
        self.assertIn("#28a745", dlg.lbl_status.styleSheet())
        self.assertEqual(dlg.lbl_version.text(), "Quantum ESPRESSO Version: 7.4.1")
        self.assertTrue(dlg.btn_scf.isEnabled())

    def test_file_panel_has_the_orca_lines(self):
        # File, folder, status, modification time and version, as in the
        # ORCA Result Analyzer: no energy summary.
        dlg = self.dialog("si_vcrelax.out")
        self.assertNotIn("lbl_summary", vars(dlg))
        self.assertFalse(hasattr(G, "summary_lines"))
        self.assertEqual(dlg.lbl_file_path.text(), "si_vcrelax.out")
        self.assertEqual(dlg.lbl_status.text(), "Status: Terminated normally")
        self.assertTrue(dlg.lbl_updated.text().startswith("Updated: "))
        self.assertEqual(dlg.lbl_version.text(), "Quantum ESPRESSO Version: 7.4.1")

    def test_warnings_stay_on_the_file_panel(self):
        dlg = self.dialog("si_scf_unconverged.out")
        self.assertEqual(dlg.lbl_status.text(), "Status: SCF not converged")

    def test_empty_window(self):
        dlg = self.dialog()
        self.assertEqual(dlg.lbl_status.text(), "Status: No file loaded")
        self.assertFalse(dlg.btn_scf.isEnabled())

    def test_failed_run(self):
        dlg = self.dialog("si_error.out")
        self.assertIn("Error termination", dlg.lbl_status.text())
        self.assertIn("#dc3545", dlg.lbl_status.styleSheet())
        self.assertFalse(dlg.btn_scf.isEnabled())

    def test_unconverged_scf_is_orange(self):
        dlg = self.dialog("si_scf_unconverged.out")
        self.assertEqual(dlg.lbl_status.text(), "Status: SCF not converged")
        self.assertIn("#fd7e14", dlg.lbl_status.styleSheet())

    def test_green_theme(self):
        self.assertEqual(G.THEME_WINDOW, "#f4fbf3")
        self.assertEqual(G.THEME_PANEL, "#e5f5e2")
        self.assertEqual(G.THEME_MENU, "#d5edd0")

    def test_attach_cell_choice_is_saved(self):
        dlg = self.dialog("si_scf.out")
        with patch.object(dlg, "load_structure_3d"):
            dlg._toggle_attach_cell(False)
        with open(dlg.settings_file, encoding="utf-8") as f:
            self.assertFalse(json.load(f)["structure_settings"]["attach_cell"])
        self.assertFalse(self.dialog("si_scf.out").attach_cell)

    def test_directory_picker_opens_a_single_file_directly(self):
        dlg = self.dialog()
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "only.out")
            with open(path, "w", encoding="utf-8") as f:
                f.write("x")
            with patch.object(dlg, "load_file") as load:
                dlg._open_directory_path(tmp)
            load.assert_called_once_with(path)

    def test_reload_without_a_file_warns(self):
        dlg = self.dialog()
        with patch.object(G, "QMessageBox") as box:
            dlg.reload_file()
        box.warning.assert_called_once()

    def test_scf_trace_without_data_says_so(self):
        dlg = self.dialog("si_error.out")
        with patch.object(G, "QMessageBox") as box:
            dlg.show_scf_trace()
        box.information.assert_called_once()

    def test_close_deregisters(self):
        dlg = self.dialog("si_scf.out")
        event = MagicMock()
        dlg.closeEvent(event)
        event.accept.assert_called_once()
        dlg.context.register_window.assert_called_with("analyzer", None)


@unittest.skipUnless(HAS_RDKIT, "RDKit not installed")
class TestMolecule(_Case):
    def test_bulk_gets_its_cell(self):
        dlg = self.dialog("si_scf.out")
        mol = dlg.build_molecule()
        self.assertEqual(mol.GetNumAtoms(), 2)
        record = json.loads(mol.GetProp("moleditpy_cell"))
        self.assertEqual(len(record["lattice"]), 3)

    def test_cell_can_be_left_off(self):
        dlg = self.dialog("si_scf.out")
        dlg.attach_cell = False
        self.assertFalse(dlg.build_molecule().HasProp("moleditpy_cell"))

    def test_molecule_in_a_box_gets_its_bond_order(self):
        mol = self.dialog("n2_relax.out").build_molecule()
        self.assertEqual(mol.GetNumBonds(), 1)
        self.assertEqual(mol.GetBondWithIdx(0).GetBondTypeAsDouble(), 3.0)

    def test_no_structure_gives_none(self):
        self.assertIsNone(self.dialog("si_error.out").build_molecule())


if __name__ == "__main__":
    unittest.main()
