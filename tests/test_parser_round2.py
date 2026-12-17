"""
tests/test_parser_round2.py

A damaged ``k =`` line of the eigenvalue listing (a coordinate lost, as the
VASP analyzer's mutation fuzzing found for vasprun.xml) keeps its k point in
place with unknown coordinates, so that the other spin's points and the
k-point list stay aligned with it. Expected counts are taken from the output
text with regular expressions, not from the parser.
"""

import math
import os
import re
import sys
import unittest

sys.path.insert(0, os.path.dirname(__file__))
from _parser_loader import load_standalone_parser

P = load_standalone_parser("qe_parser_round2")
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")
_K_LINE = re.compile(r"^\s*k =(.*?)\(\s*\d+ PWs\)\s+bands \(ev\):", re.MULTILINE)


def read(name):
    with open(os.path.join(SAMPLES, name), encoding="utf-8") as f:
        return f.read()


def parse(text, name="run.out"):
    parser = P.QEParser()
    parser.load_from_memory(text, name)
    return parser.data


def damage(text, n):
    """*text* with the last coordinate of the n-th (from 0) ``k =`` line removed."""
    m = list(_K_LINE.finditer(text))[n]
    field = m.group(1)
    kept = re.sub(r"-?\d+\.\d+\s*$", " ", field)
    return text[: m.start(1)] + kept + text[m.end(1) :]


class TestDamagedKLine(unittest.TestCase):
    def test_spin_down_point_keeps_its_place(self):
        text = read("postproc/fe_pdos_scf.out")
        n_listed = len(_K_LINE.findall(text))  # spin up, then spin down
        per_spin = n_listed // 2
        good = parse(text)["bands"]
        with self.assertLogs(level="WARNING") as logs:
            bands = parse(damage(text, per_spin + 2))["bands"]
        down = bands["eigenvalues"]["down"]
        self.assertEqual(len(down), per_spin)
        self.assertEqual(len(bands["eigenvalues"]["up"]), per_spin)
        # Every down point after the damaged one is still at its own index.
        self.assertEqual(down, good["eigenvalues"]["down"])
        self.assertEqual(bands["kpoints"], good["kpoints"])
        self.assertIn("k point 3 of the down eigenvalue listing", logs.output[0])

    def test_point_of_a_band_path_keeps_its_place(self):
        text = read("si_bands.out")
        listing = text[text.rindex("End of band structure calculation") :]
        n_k = len(_K_LINE.findall(listing))
        first = len(_K_LINE.findall(text)) - n_k
        good = parse(text)["bands"]
        with self.assertLogs(level="WARNING"):
            bands = parse(damage(text, first + 4))["bands"]
        self.assertEqual(len(bands["kpoints"]), n_k)
        self.assertTrue(all(math.isnan(v) for v in bands["kpoints"][4]))
        self.assertEqual(bands["kpoints"][5:], good["kpoints"][5:])
        self.assertEqual(bands["eigenvalues"], good["eigenvalues"])


if __name__ == "__main__":
    unittest.main()
