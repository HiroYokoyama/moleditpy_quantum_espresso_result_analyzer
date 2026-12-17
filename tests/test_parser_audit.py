"""
tests/test_parser_audit.py

Regressions for the parser findings of the 1.1.1 audit, which compared this
analyzer with the VASP one: outputs read while pw.x is still writing a line
or a block.
"""

import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(__file__))
from _parser_loader import load_standalone_parser

P = load_standalone_parser("qe_audit_parser")
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")


def read(name):
    with open(os.path.join(SAMPLES, name), encoding="utf-8") as f:
        return f.read()


def parse(text, name="run.out"):
    parser = P.QEParser()
    parser.load_from_memory(text, name)
    return parser.data


class TestReadWhileWriting(unittest.TestCase):
    """A file read while pw.x writes it ends inside a line or a block."""

    def test_final_block_with_one_of_two_atoms_is_not_shown(self):
        text = read("si_vcrelax.out")
        start = text.index("Begin final coordinates")
        row = text.index("\nSi ", start) + 1
        cut = text.index("\n", row) + 1  # the first atom's row, whole
        data = parse(text[:cut])
        self.assertEqual(data["atoms"], ["Si", "Si"])
        self.assertTrue(all(s["atoms"] == ["Si", "Si"] for s in data["structures"]))

    def test_starting_positions_cut_short(self):
        text = read("h2o_relax.out")
        start = text.index("positions (alat units)")
        cut = text.index("\n", text.index("tau(   1)", start)) + 1
        data = parse(text[:cut])
        self.assertEqual(data["atoms"], [])
        self.assertEqual(data["structures"], [])

    def test_stress_row_cut_inside_a_number(self):
        text = read("si_vcrelax.out")
        row = "  -0.00003533   0.00000317  -0.00069222           -5.20        0.47     -101.83"
        self.assertIn(row + "\n", text)
        cut = text.index(row) + len(row) - 3  # "... -101" of "-101.83"
        data = parse(text[:cut])
        stress = data["scan_steps"][0].get("stress_kbar")
        self.assertIsNone(stress)
        self.assertEqual(data["scan_steps"][0]["pressure_kbar"], -101.73)

    def test_force_row_cut_inside_its_line(self):
        text = read("h2o_relax.out")
        start = text.index("Forces acting on atoms")
        row = text.index("     atom    3 type  2", start)
        data = parse(text[: row + len("     atom    3 type  2   force =     0.0")])
        forces = data["scan_steps"][0].get("forces_ry")
        self.assertIn(forces, (None, []))

    def test_complete_file_ends_with_its_last_line(self):
        text = read("si_scf.out")
        self.assertEqual(
            parse(text.rstrip("\n"))["termination_status"], "Terminated normally"
        )


if __name__ == "__main__":
    unittest.main()
