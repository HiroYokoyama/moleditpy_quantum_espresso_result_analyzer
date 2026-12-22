"""
tests/test_structure_analyses_windows.py

Where the windows show the new analyses: the RDF / MSD tab of an MD run, the
effective masses under the band structure and the space group in Properties.
"""

import csv
import os
import sys
import tempfile
import unittest
from unittest.mock import MagicMock, patch

import pytest

pytest.importorskip("numpy")

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
from _parser_loader import load_standalone_parser
from _samples import SAMPLES, expanded

P = load_standalone_parser("qe_structure_windows")
T = gui_harness.load_isolated("traj_analysis")
PANEL = gui_harness.load_isolated("md_structure_panel")
BANDS = gui_harness.load_isolated("bands_analysis")
PROPS = gui_harness.load_isolated("property_analysis")


def parse(path):
    parser = P.QEParser()
    with open(path, encoding="utf-8") as f:
        parser.load_from_memory(f.read(), path)
    return parser.data


def md_data():
    path = os.path.join(expanded("md_liquid_si"), "si8_md_liquid.out")
    return parse(path), path


def _figure():
    fig = MagicMock()
    fig.add_subplot.return_value.plot.return_value = [MagicMock()]
    return fig


class TestTrajectoryTab(unittest.TestCase):
    def setUp(self):
        for target in (T, PANEL):
            if hasattr(target, "Figure"):
                patcher = patch.object(target, "Figure", return_value=_figure())
                patcher.start()
                self.addCleanup(patcher.stop)

    def test_md_run_has_the_tab(self):
        data = parse(os.path.join(SAMPLES, "si_md.out"))
        dlg = T.TrajectoryResultDialog(MagicMock(), data["scan_steps"], context=None)
        self.assertIsNotNone(dlg.structure_panel)

    def test_relaxation_has_none(self):
        data = parse(os.path.join(SAMPLES, "si_relax_bfgs_nstep.out"))
        dlg = T.TrajectoryResultDialog(MagicMock(), data["scan_steps"], context=None)
        self.assertIsNone(dlg.structure_panel)


class TestStructurePanel(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data, cls.path = md_data()
        cls.steps = cls.data["scan_steps"][:120]

    def setUp(self):
        patcher = patch.object(PANEL, "Figure", return_value=_figure())
        patcher.start()
        self.addCleanup(patcher.stop)
        self.p = PANEL.StructurePanel(self.steps, output_path=self.path)
        self.assertIsNone(self.p.result)  # nothing computed until it is shown
        self.p.showEvent(None)

    def test_rdf_first(self):
        self.assertEqual(self.p.combo_kind.currentText(), PANEL.RDF)
        self.assertEqual(self.p.result["frames"], 100)
        self.assertIn(
            "Averaged over 100 steps (spread evenly over the run)",
            self.p.lbl_summary.text(),
        )
        # r max 6 A is beyond half the 5.43 A cell: the note says so.
        self.assertIn("periodic copies", self.p.lbl_summary.text())

    def test_computed_once_when_shown(self):
        with patch.object(PANEL.md_structure, "rdf") as rdf:
            self.p.showEvent(None)  # the tab is shown a second time
        rdf.assert_not_called()

    def test_failure_is_reported(self):
        with patch.object(
            PANEL.md_structure, "rdf", side_effect=MemoryError("too big")
        ), self.assertLogs(level="ERROR"):
            self.p.update_plot()
        self.assertIn("too big", self.p.lbl_summary.text())
        self.assertIsNone(self.p.result)

    def test_skip_and_rmax(self):
        self.p.spin_skip.setValue(20)
        self.p.spin_rmax.setValue(2.5)
        self.p.update_plot()
        self.assertEqual(self.p.result["frames"], 100)
        self.assertNotIn("periodic copies", self.p.lbl_summary.text())

    def test_msd_and_diffusion(self):
        self.p.combo_kind.setCurrentIndex(1)
        self.p.update_plot()
        self.assertIn("All", self.p.result["msd"])
        self.assertIn("D = ", self.p.lbl_summary.text())
        self.assertIn("cm²/s", self.p.lbl_summary.text())

    def test_unknown_pair(self):
        self.p.combo_a.addItem("Kr")
        self.p.combo_a.setCurrentIndex(self.p.combo_a.count() - 1)
        self.p.update_plot()
        self.assertIsNone(self.p.result)
        self.assertIn("No atoms", self.p.lbl_summary.text())

    def test_export_both(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = os.path.join(tmp, "rdf.csv")
            with (
                patch.object(
                    PANEL.QFileDialog, "getSaveFileName", return_value=(out, "")
                ),
                patch.object(PANEL, "notify"),
            ):
                self.p.export_csv()
                with open(out, encoding="utf-8") as f:
                    rows = list(csv.reader(f))
                self.assertEqual(rows[0], ["r (Angstrom)", "g(r)", "n(r)"])
                self.assertEqual(len(rows), 1 + len(self.p.result["r"]))
                self.p.combo_kind.setCurrentIndex(1)
                self.p.update_plot()
                self.p.export_csv()
                with open(out, encoding="utf-8") as f:
                    rows = list(csv.reader(f))
                self.assertEqual(rows[0], ["t (ps)", "MSD All (Angstrom^2)"])
                self.assertEqual(len(rows), 121)

    def test_export_cancelled_and_failing(self):
        with patch.object(PANEL.QFileDialog, "getSaveFileName", return_value=("", "")):
            self.p.export_csv()
        with tempfile.TemporaryDirectory() as tmp:
            bad = os.path.join(tmp, "missing", "x.csv")
            with (
                patch.object(
                    PANEL.QFileDialog, "getSaveFileName", return_value=(bad, "")
                ),
                patch.object(PANEL.QMessageBox, "critical") as critical,
            ):
                self.p.export_csv()
            critical.assert_called_once()
        self.p.result = None
        self.p.export_csv()  # nothing to write


class TestEffectiveMassText(unittest.TestCase):
    def dialog(self, path):
        with patch.object(BANDS, "Figure", return_value=_figure()):
            return BANDS.BandsDialog(None, parse(path), path)

    def test_dense_si_path_names_the_directions(self):
        dlg = self.dialog(os.path.join(SAMPLES, "effmass_si", "si_em_bands.out"))
        text = dlg.lbl_masses.text()
        self.assertTrue(text.startswith("Effective mass (m_e) along the path: CBM "))
        # The CBM lies on Gamma-X (toward Gamma and toward X); the VBM at
        # Gamma, between L and X.
        self.assertIn("CBM 0.96 toward Γ, 0.92 toward X", text)
        self.assertIn("VBM 0.68 toward L, 0.27 toward X", text)
        self.assertNotIn("(", text.split(":", 1)[1])  # none unreliable

    def test_coarse_path_marks_unreliable(self):
        dlg = self.dialog(os.path.join(SAMPLES, "si_bands.out"))
        self.assertIn("(", dlg.lbl_masses.text().split(":", 1)[1])

    def test_unreliable_in_brackets_and_inf(self):
        result = {
            "gap": {"vbm": {"k_index": 0}, "cbm": {"k_index": 2}},
            "vbm": [{"direction": 1, "mass": 0.3, "reliable": False}],
            "cbm": [{"direction": -1, "mass": float("inf"), "reliable": False}],
        }
        text = BANDS.effective_mass_text(
            result, {}, [[0, 0, 0], [0.1, 0, 0], [0.2, 0, 0]]
        )
        self.assertIn("CBM (inf) backward", text)
        self.assertIn("VBM (0.30) forward", text)

    def test_nothing(self):
        self.assertEqual(BANDS.effective_mass_text(None), "")
        empty = {
            "gap": {"vbm": {"k_index": 0}, "cbm": {"k_index": 0}},
            "vbm": [],
            "cbm": [],
        }
        self.assertEqual(BANDS.effective_mass_text(empty), "")

    def test_scf_grid_has_no_masses(self):
        dlg = self.dialog(os.path.join(SAMPLES, "si_scf.out"))
        self.assertIsNone(dlg.masses)
        self.assertEqual(dlg.lbl_masses.text(), "")


class TestSpaceGroupRow(unittest.TestCase):
    def test_crystal(self):
        pytest.importorskip("spglib")
        rows = dict(PROPS.property_rows(parse(os.path.join(SAMPLES, "si_scf.out"))))
        self.assertEqual(
            rows["Space group"], "Fd-3m (No. 227, cubic); spglib, by element"
        )

    def test_molecule_in_a_box_has_none(self):
        data = parse(os.path.join(SAMPLES, "h2o_relax.out"))
        self.assertTrue(data["isolated_molecule"])
        self.assertNotIn("Space group", dict(PROPS.property_rows(data)))

    def test_without_spglib(self):
        data = parse(os.path.join(SAMPLES, "si_scf.out"))
        with patch.object(PROPS, "space_group", return_value=None):
            self.assertNotIn("Space group", dict(PROPS.property_rows(data)))


if __name__ == "__main__":
    unittest.main()
