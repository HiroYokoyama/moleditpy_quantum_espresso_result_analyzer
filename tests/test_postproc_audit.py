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


if __name__ == "__main__":
    unittest.main()
