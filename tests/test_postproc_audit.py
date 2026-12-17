"""Post-processing readers and windows: fat-band cost, path jumps, overflowed rows, slot errors."""

import math
import os
import shutil
import sys
import tempfile
import unittest
from unittest.mock import MagicMock, patch

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gui_harness

W = gui_harness.load_isolated("postproc_windows")
P = sys.modules[f"{W.__package__}.postproc"]
K = sys.modules[f"{W.__package__}.klabels"]
D = os.path.join(HERE, "sample_outputs", "postproc")


def _kline(k):
    return " k = " + "".join(f"{v:14.10f}" for v in k)


def jump_path():
    """X(1,0,0) to W(1,0.5,0) in 10 steps, then a jump to K(0.75,0.75,0), then 20 steps to G."""
    first = [[1.0, 0.05 * i, 0.0] for i in range(11)]
    second = [[0.75 * (1 - i / 20), 0.75 * (1 - i / 20), 0.0] for i in range(21)]
    return first + second


def projwfc_text(kpoints):
    """A projwfc.x output with one atomic state and one band at each k point."""
    lines = ["     state #   1: atom   1 (Si ), wfc  1 (l=0 m= 1)", ""]
    for k in kpoints:
        lines += [
            _kline(k),
            "==== e(   1) =    -5.00000 eV ==== ",
            "     psi = 0.900*[#   1]",
            "    |psi|^2 = 0.900",
        ]
    return "\n".join(lines) + "\n"


class Folder(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.dir, True)

    def write(self, name, text):
        path = os.path.join(self.dir, name)
        with open(path, "w", encoding="utf-8") as f:
            f.write(text)
        return path

    def copy(self, name):
        target = os.path.join(self.dir, name)
        shutil.copy(os.path.join(D, name), target)
        return target


class _CountingBand(dict):
    """A band's {state: weight} that counts how often it is scanned."""

    scans = 0

    def items(self):
        type(self).scans += 1
        return super().items()


class TestFatWeights(unittest.TestCase):
    """F7 / postproc 5: grouping scans each band once, whatever the number of labels."""

    def test_each_band_scanned_once(self):
        proj = P.read_projwfc(os.path.join(D, "si_fatbands.out"))
        _CountingBand.scans = 0
        proj["weights"] = [
            [_CountingBand(b) for b in per_k] for per_k in proj["weights"]
        ]
        out = P.fat_weights(proj, "atom_l")
        n_bands = sum(len(per_k) for per_k in proj["weights"])
        self.assertEqual(len(out), 6)  # Si1 s/p/d, Si2 s/p/d
        self.assertEqual(_CountingBand.scans, n_bands)

    def test_groups_add_up_to_the_printed_components(self):
        proj = P.read_projwfc(os.path.join(D, "si_fatbands.out"))
        for by in ("element", "atom", "element_l", "atom_l"):
            with self.subTest(by=by):
                out = P.fat_weights(proj, by)
                for k, per_k in enumerate(proj["weights"]):
                    for b, band in enumerate(per_k):
                        total = sum(group[k][b] for group in out.values())
                        self.assertAlmostEqual(total, sum(band.values()), places=9)

    def test_atom_orbital_groups_by_hand(self):
        proj = P.read_projwfc(os.path.join(D, "si_fatbands.out"))
        out = P.fat_weights(proj, "atom_l")
        # First k point, first band: "psi = 0.498*[#   1]+0.498*[#  10]" (s of each atom).
        self.assertAlmostEqual(out["Si1 s"][0][0], 0.498, places=9)
        self.assertAlmostEqual(out["Si2 s"][0][0], 0.498, places=9)
        self.assertEqual(out["Si1 p"][0][0], 0.0)


class TestPathJumps(Folder):
    """postproc 8: fat bands, bands.x and matdyn paths keep their jumps."""

    def test_path_axis_detects_the_jump(self):
        xs, jumps = W.path_axis(jump_path())
        self.assertEqual(jumps, {10})
        self.assertAlmostEqual(xs[10], 0.5, places=9)
        self.assertAlmostEqual(xs[11], 0.5, places=9)
        self.assertAlmostEqual(xs[-1], 0.5 + 0.75 * math.sqrt(2), places=9)

    def test_input_jumps_are_kept_when_long(self):
        self.assertEqual(K.path_jumps(jump_path(), {10}), {10})
        self.assertEqual(K.path_jumps(jump_path(), set()), set())

    def test_grid_gets_no_jumps(self):
        grid = [[0.25 * i, 0.25 * j, 0.0] for i in range(4) for j in range(4)]
        xs, jumps = W.path_axis(grid)
        self.assertEqual(jumps, set())
        self.assertEqual(xs, W.path_distances(grid))

    def _fat_dialog(self, path):
        proj = P.read_projwfc(path)
        dialog = object.__new__(W.FatBandsDialog)
        dialog.proj = proj
        dialog.hub = MagicMock(parser=None, file_path=None)
        dialog.fermi = None
        dialog.input_labels, dialog.input_jumps = dialog._input_path()
        dialog.weights = P.fat_weights(proj, "element")
        dialog.combo_spin = MagicMock(currentData=MagicMock(return_value=0))
        dialog.chk_shift = MagicMock(isChecked=MagicMock(return_value=False))
        dialog.spin_scale = MagicMock(value=MagicMock(return_value=60))
        dialog.combo_labels = MagicMock(currentData=MagicMock(return_value="names"))
        dialog.list = MagicMock()
        dialog.ibrav = dialog.axes = None
        dialog.ax = MagicMock()
        dialog.figure = MagicMock()
        dialog.canvas = MagicMock()
        dialog.lbl_info = MagicMock()
        return dialog

    def test_fat_bands_window(self):
        path = self.write("x_projwfc.out", projwfc_text(jump_path()))
        dialog = self._fat_dialog(path)
        with patch.object(W, "checked_labels", lambda _w: ["Si"]):
            dialog.update_plot()
        xs = dialog.table[1][0]
        self.assertAlmostEqual(xs[10], xs[11], places=9)
        self.assertAlmostEqual(xs[-1], 0.5 + 0.75 * math.sqrt(2), places=9)
        # The one band is drawn as two lines, none across the jump.
        drawn = [c.args for c in dialog.ax.plot.call_args_list]
        self.assertEqual([len(x) for x, _y in drawn], [11, 21])

    def test_matdyn_q_path_jumps(self):
        self.write(
            "x_matdyn.in",
            "&input\n  flfrc = 'x.fc'\n  flfrq = 'x.freq'\n  q_in_band_form = .true.\n/\n"
            " 4\n 0.0 0.0 0.0 10 ! G\n 1.0 0.0 0.0 1 ! X\n 0.75 0.75 0.0 10 ! K\n"
            " 0.0 0.0 0.0 1 ! G\n",
        )
        freq = os.path.join(self.dir, "x.freq")
        self.assertEqual(P.matdyn_jumps(freq, 22), {10})
        self.assertIsNone(P.matdyn_jumps(freq, 21))
        self.assertEqual(P.matdyn_labels(freq, 22), {0: "Γ", 10: "X", 11: "K", 21: "Γ"})

    def test_ticks_mark_both_ends_of_the_jump(self):
        kpoints = jump_path()
        xs, jumps = W.path_axis(kpoints)
        ticks = W.path_ticks(kpoints, xs, "coordinates", jumps=jumps)
        self.assertIn((0.5, "(1, 0.5, 0)|(0.75, 0.75, 0)"), ticks)


if __name__ == "__main__":
    unittest.main()
