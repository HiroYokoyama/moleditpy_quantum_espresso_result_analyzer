"""
tests/test_features_band_gap_md_export.py

The features added in 0.4.0: the band gap and band edges (Properties and the
Bands window), the MD tab of the Optimization / MD window, and CIF / POSCAR
export of a structure with its cell.
"""

import copy
import math
import os
import re
import sys
import tempfile
import unittest
from unittest.mock import MagicMock, patch

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
from _parser_loader import load_standalone_parser

P = load_standalone_parser("qe_features_parser")
GAP = gui_harness.load_isolated("bandgap")
BANDS = gui_harness.load_isolated("bands_analysis")
PROPS = gui_harness.load_isolated("property_analysis")
R = gui_harness.load_isolated("results")
MD = gui_harness.load_isolated("md_analysis")
TR = gui_harness.load_isolated("traj_analysis")
SE = gui_harness.load_isolated("structure_export")
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")
RY_TO_EV = 13.605693122990

_CACHE = {}


def parsed(name, text=None):
    if text is None and name in _CACHE:
        return copy.deepcopy(_CACHE[name])
    if text is None:
        with open(os.path.join(SAMPLES, name), encoding="utf-8") as f:
            text = f.read()
    parser = P.QEParser()
    parser.load_from_memory(text, name)
    _CACHE[name] = parser.data
    return copy.deepcopy(parser.data)


def rows_dict(rows):
    return {label: value for label, value in rows}


def synthetic(eigenvalues, electrons=None, **extra):
    """A run with *eigenvalues* {channel: [[band values] per k]}."""
    n_k = len(next(iter(eigenvalues.values())))
    data = {
        "bands": {
            "kpoints": [[0.1 * k, 0.0, 0.0] for k in range(n_k)],
            "eigenvalues": eigenvalues,
        },
        "settings": [["Electrons", f"{electrons:.2f}"]] if electrons else [],
        "fermi_energy_ev": None,
        "fermi_energies_ev": None,
        "homo_ev": None,
        "noncollinear": False,
    }
    data.update(extra)
    return data


class TestBandGap(unittest.TestCase):
    def test_silicon_bands_run(self):
        # 8 electrons fill 4 bands; the CBM lies along Γ-X, not at Γ.
        data = parsed("si_bands.out")
        gap = GAP.band_gap(data)
        self.assertEqual(gap["method"], "electron count")
        self.assertFalse(gap["metal"])
        self.assertFalse(gap["direct"])
        self.assertEqual(gap["vbm"]["band"], 3)
        self.assertEqual(gap["cbm"]["band"], 4)
        self.assertEqual(data["bands"]["kpoints"][gap["vbm"]["k_index"]], [0.0, 0.0, 0.0])
        per_k = data["bands"]["eigenvalues"]["none"]
        vbm = max(v[3] for v in per_k)
        cbm = min(v[4] for v in per_k)
        self.assertAlmostEqual(gap["gap"], cbm - vbm, places=10)
        self.assertAlmostEqual(gap["gap"], 0.4787, places=4)
        direct = min(v[4] - v[3] for v in per_k)
        self.assertAlmostEqual(gap["direct_gap"]["gap"], direct, places=10)

    def test_metals(self):
        for name in ("fe_scf.out", "au_scf.out", "au_noncolin_so_scf.out"):
            with self.subTest(name=name):
                gap = GAP.band_gap(parsed(name))
                self.assertTrue(gap["metal"])
                self.assertIsNone(gap["gap"])
                self.assertIn("metal", rows_dict(GAP.gap_rows(parsed(name)))["Band gap"])

    def test_noncollinear_flag(self):
        self.assertTrue(parsed("au_noncolin_so_scf.out")["noncollinear"])
        self.assertFalse(parsed("au_scf.out")["noncollinear"])

    def test_no_empty_band(self):
        rows = rows_dict(GAP.gap_rows(parsed("si_scf.out")))
        self.assertEqual(rows["Band gap"], "no empty band computed (raise nbnd)")

    def test_noncollinear_fills_one_electron_per_band(self):
        values = [[-2.0, -1.0, 1.0, 2.0], [-2.5, -0.5, 1.5, 2.5]]
        data = synthetic({"none": values}, electrons=2, noncollinear=True)
        gap = GAP.band_gap(data)
        self.assertAlmostEqual(gap["gap"], 1.0 - (-0.5))
        self.assertEqual(gap["vbm"]["band"], 1)
        data["noncollinear"] = False  # two per band: bands 1 is the top
        self.assertEqual(GAP.band_gap(data)["vbm"]["band"], 0)

    def test_fermi_level_in_the_gap(self):
        # A smeared insulator: E_F sits in the gap, no band crosses it.
        values = [[-1.0, 1.0], [-0.8, 1.4]]
        gap = GAP.band_gap(synthetic({"none": values}, fermi_energy_ev=0.0))
        self.assertEqual(gap["method"], "Fermi energy")
        self.assertFalse(gap["metal"])
        self.assertAlmostEqual(gap["gap"], 1.8)
        self.assertEqual(gap["vbm"]["k_index"], 1)
        self.assertEqual(gap["cbm"]["k_index"], 0)
        self.assertFalse(gap["direct"])

    def test_spin_channels(self):
        data = synthetic(
            {"up": [[-1.0, 0.5], [-1.2, 0.8]], "down": [[-0.6, 1.0], [-0.4, 1.2]]},
            fermi_energy_ev=0.0,
        )
        gap = GAP.band_gap(data)
        self.assertAlmostEqual(gap["gap"], 0.5 - (-0.4))
        self.assertEqual(gap["vbm"]["channel"], "down")
        self.assertEqual(gap["cbm"]["channel"], "up")
        rows = rows_dict(GAP.gap_rows(data))
        self.assertIn("Band gap (spin up)", rows)
        self.assertIn("spin down", rows["Valence band maximum"])

    def test_spin_polarized_without_fermi_energy(self):
        data = synthetic({"up": [[-1.0, 1.0]], "down": [[-1.0, 1.0]]}, electrons=2)
        self.assertIsNone(GAP.band_gap(data))
        self.assertEqual(GAP.gap_rows(data), [])

    def test_half_filled_band_is_not_guessed(self):
        data = synthetic({"none": [[-1.0, 1.0]]}, electrons=3)
        self.assertIsNone(GAP.band_gap(data))

    def test_highest_occupied_level(self):
        data = synthetic({"none": [[-1.0, 0.0, 2.0]]}, homo_ev=0.0)
        gap = GAP.band_gap(data)
        self.assertEqual(gap["method"], "highest occupied level")
        self.assertAlmostEqual(gap["gap"], 2.0)

    def test_properties_rows(self):
        rows = rows_dict(PROPS.property_rows(parsed("si_bands.out")))
        self.assertEqual(rows["Band gap"], "0.4787 eV (indirect)")
        self.assertTrue(rows["Valence band maximum"].startswith("6.1787 eV, band 4, k = (0.0000"))
        self.assertTrue(rows["Conduction band minimum"].startswith("6.6574 eV, band 5"))
        self.assertIn("Smallest direct gap", rows)


class TestBandsWindowGap(unittest.TestCase):
    def test_bands_run_shows_the_gap_and_edges(self):
        dialog = BANDS.BandsDialog(None, parsed("si_bands.out"), None)
        self.assertTrue(dialog.lbl_gap.text().startswith("Band gap: 0.4787 eV (indirect)"))
        # A bands run has no Fermi energy: the VBM is the zero.
        self.assertEqual(dialog.reference_name, "valence band maximum")
        self.assertTrue(dialog.chk_shift.isChecked())
        markers = {
            line.get_label(): (line.get_xdata()[0], line.get_ydata()[0])
            for line in dialog.ax.get_lines()
            if line.get_marker() == "D"
        }
        self.assertEqual(set(markers), {"VBM", "CBM"})
        self.assertAlmostEqual(markers["VBM"][1], 0.0)
        self.assertAlmostEqual(markers["CBM"][1], 0.4787, places=4)
        # Γ, after the L-Γ stretch of the path.
        xs = BANDS.path_distances(dialog.kpoints, dialog.jumps)
        self.assertAlmostEqual(markers["VBM"][0], xs[dialog.gap["vbm"]["k_index"]])
        self.assertAlmostEqual(markers["VBM"][0], math.sqrt(3) / 2, places=4)

    def test_metal_has_no_markers(self):
        dialog = BANDS.BandsDialog(None, parsed("au_scf.out"), None)
        self.assertIn("metal", dialog.lbl_gap.text())
        self.assertEqual(dialog.reference_name, "Fermi energy")
        self.assertFalse(
            [line for line in dialog.ax.get_lines() if line.get_marker() == "D"]
        )


class TestMD(unittest.TestCase):
    def setUp(self):
        self.steps = parsed("si_md.out")["scan_steps"]

    def test_rows(self):
        rows = R.md_rows(self.steps)
        self.assertEqual(len(rows), len(self.steps))
        self.assertEqual(rows[1]["time_ps"], self.steps[1]["time_ps"])
        self.assertEqual(rows[1]["temperature_k"], self.steps[1]["temperature_k"])
        self.assertTrue(R.md_available(self.steps))
        self.assertFalse(R.md_available(parsed("h2o_relax.out")["scan_steps"]))

    def test_drift_is_the_least_squares_slope(self):
        rows = [
            {"time_ps": t, "constant_ry": 2.0 + 0.5 * t} for t in (0.0, 0.1, 0.2, 0.4)
        ]
        self.assertAlmostEqual(R.drift_per_ps(rows), 0.5)
        self.assertIsNone(R.drift_per_ps(rows[:1]))
        rows = R.md_rows(self.steps)
        ts = [r["time_ps"] for r in rows]
        es = [r["constant_ry"] for r in rows]
        mt, me = sum(ts) / len(ts), sum(es) / len(es)
        slope = sum((t - mt) * (e - me) for t, e in zip(ts, es)) / sum(
            (t - mt) ** 2 for t in ts
        )
        self.assertAlmostEqual(R.drift_per_ps(rows), slope, places=12)

    def test_summary(self):
        rows = R.md_rows(self.steps)
        mean = sum(r["temperature_k"] for r in rows[1:]) / (len(rows) - 1)
        text = MD.summary_text(rows)
        self.assertIn(f"Mean temperature {mean:.1f} K", text)
        self.assertIn("meV/ps", text)

    def test_energy_changes_in_mev(self):
        rows = R.md_rows(self.steps)
        lines, use_time = MD.series(rows, ("constant_ry", "energy_ry"), True)
        self.assertTrue(use_time)
        xs, ys = lines["energy_ry"]
        self.assertEqual(ys[0], 0.0)
        expected = (rows[-1]["energy_ry"] - rows[0]["energy_ry"]) * RY_TO_EV * 1000
        self.assertAlmostEqual(ys[-1], expected, places=9)
        self.assertEqual(xs[-1], rows[-1]["time_ps"])

    def test_panel(self):
        panel = MD.MDPanel(self.steps)
        plotted = [line for line in panel.ax.get_lines()]
        self.assertEqual(len(plotted), 1)  # temperature first
        self.assertEqual(list(plotted[0].get_ydata()), [r["temperature_k"] for r in panel.rows])

    def test_tab_only_for_md(self):
        def window(steps):
            return TR.TrajectoryResultDialog(
                MagicMock(), steps, title="t", context=MagicMock(), isolated=False
            )

        self.assertIsNotNone(window(self.steps).md_panel)
        self.assertIsNone(window(parsed("h2o_relax.out")["scan_steps"]).md_panel)
        with patch.object(TR, "CellPanel"):  # vc-md has a Cell tab too
            self.assertIsNotNone(window(parsed("si_vcmd.out")["scan_steps"]).md_panel)


class TestStructureExport(unittest.TestCase):
    def setUp(self):
        self.data = parsed("si_vcrelax.out")

    def test_cif_cell_and_fractions(self):
        d = self.data
        text = SE.to_cif(d["atoms"], d["coords"], d["lattice"], "si vc/relax")
        self.assertTrue(text.startswith("data_si_vc_relax\n"))
        params = R.cell_parameters(d["lattice"])
        self.assertIn(f"_cell_length_a      {params['a']:.6f}", text)
        self.assertIn(f"_cell_angle_gamma   {params['gamma']:.6f}", text)
        rows = [l.split() for l in text.splitlines() if re.match(r"\s+Si\d", l)]
        self.assertEqual([r[0] for r in rows], ["Si1", "Si2"])
        # Back to Cartesian, the fractions give the parsed positions.
        for row, xyz in zip(rows, d["coords"]):
            frac = [float(v) for v in row[2:]]
            cart = [sum(frac[i] * d["lattice"][i][k] for i in range(3)) for k in range(3)]
            for a, b in zip(cart, xyz):
                self.assertAlmostEqual(a, b, places=6)

    def test_poscar_groups_elements_and_keeps_the_cell(self):
        atoms = ["O", "H", "Si", "H"]
        lattice = [[5.0, 0.0, 0.0], [1.0, 6.0, 0.0], [0.0, 0.5, 7.0]]
        coords = [[0.5, 0.6, 0.7], [1.0, 1.0, 1.0], [2.0, 2.0, 2.0], [3.0, 3.0, 3.0]]
        text = SE.to_poscar(atoms, coords, lattice, "test")
        lines = text.splitlines()
        self.assertEqual(lines[0], "test")
        self.assertEqual(lines[1], "1.0")
        self.assertEqual([float(v) for v in lines[3].split()], lattice[1])
        self.assertEqual(lines[5].split(), ["O", "H", "Si"])
        self.assertEqual(lines[6].split(), ["1", "2", "1"])
        self.assertEqual(lines[7], "Direct")
        frac = SE.fractional(coords, lattice)
        order = [0, 1, 3, 2]
        for line, i in zip(lines[8:], order):
            self.assertEqual([round(float(v), 9) for v in line.split()], [round(v, 9) for v in frac[i]])

    def test_poscar_selective_dynamics(self):
        with open(os.path.join(SAMPLES, "h2o_relax.out"), encoding="utf-8") as f:
            text = f.read()
        text = re.sub(r"^(O\s+\S+\s+\S+\s+\S+)$", r"\1    0   0   1", text, flags=re.M)
        d = parsed("h2o_fixed.out", text)
        poscar = SE.to_poscar(d["atoms"], d["coords"], d["lattice"], "h2o", d["free_axes"])
        lines = poscar.splitlines()
        self.assertEqual(lines[7], "Selective dynamics")
        self.assertEqual(lines[8], "Direct")
        self.assertEqual(lines[9].split()[-3:], ["F", "F", "T"])
        self.assertEqual(lines[10].split()[-3:], ["T", "T", "T"])
        plain = SE.to_poscar(d["atoms"], d["coords"], d["lattice"], "h2o")
        self.assertNotIn("Selective", plain)

    def test_format_of(self):
        self.assertEqual(SE.format_of("/a/b/x.cif"), "cif")
        self.assertEqual(SE.format_of("/a/b/POSCAR"), "poscar")
        self.assertEqual(SE.format_of("C:\\run\\CONTCAR_final"), "poscar")
        self.assertEqual(SE.format_of("/a/si.vasp"), "poscar")
        self.assertEqual(SE.format_of("/a/si", "VASP POSCAR (POSCAR *.vasp)"), "poscar")
        self.assertEqual(SE.format_of("/a/si", "CIF (*.cif)"), "cif")

    def test_no_cell_or_atoms(self):
        with self.assertRaises(ValueError):
            SE.to_cif(["Si"], [[0, 0, 0]], [], "x")
        with self.assertRaises(ValueError):
            SE.to_poscar([], [], [[1, 0, 0], [0, 1, 0], [0, 0, 1]], "x")

    def test_ask_and_save_writes_the_chosen_format(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        out = os.path.join(tmp.name, "POSCAR")
        with patch.object(SE, "QFileDialog") as dialog, patch.object(SE, "notify"):
            dialog.getSaveFileName.return_value = (out, "CIF (*.cif)")
            written = SE.ask_and_save(None, "/x/si.out", self.data, "si")
        self.assertEqual(written, out)
        with open(out, encoding="utf-8") as f:
            self.assertEqual(f.readline().strip(), "si")
        with patch.object(SE, "QFileDialog") as dialog:
            dialog.getSaveFileName.return_value = ("", "")
            self.assertIsNone(SE.ask_and_save(None, "/x/si.out", self.data, "si"))


if __name__ == "__main__":
    unittest.main()
