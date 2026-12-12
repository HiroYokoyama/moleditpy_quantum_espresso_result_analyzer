"""
tests/test_regression_wrong_results.py

Regressions for the wrong results found in the review after 0.3.2: forces on
atoms that if_pos fixes, and the k-point list of a vc-relax, which pw.x
prints again for the final SCF in the new cell. The damped relax and the
band-path fixes have their tests beside the windows they change.
"""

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

P = load_standalone_parser("qe_wrong_results_parser")
P_STEPS = sys.modules[P.__package__ + ".parser_steps"]
FORCES = gui_harness.load_isolated("force_analysis")
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")


def read(name):
    with open(os.path.join(SAMPLES, name), encoding="utf-8") as f:
        return f.read()


def parse(text, name="run.out"):
    parser = P.QEParser()
    parser.load_from_memory(text, name)
    return parser.data


def with_flags(text, atom, flags):
    """*text* with if_pos *flags* after *atom* in each ATOMIC_POSITIONS block, as pw.x prints them."""
    return re.sub(
        rf"^({atom}\s+\S+\s+\S+\s+\S+)$", rf"\1    {flags}", text, flags=re.M
    )


class TestFixedAtoms(unittest.TestCase):
    """pw.x zeroes fixed components before the total force and the optimizer."""

    def setUp(self):
        self.plain = parse(read("h2o_relax.out"))
        self.fixed = parse(with_flags(read("h2o_relax.out"), "O", "0   0   0"))

    def test_flags_are_read(self):
        self.assertIsNone(self.plain["free_axes"])
        self.assertEqual(
            self.fixed["free_axes"],
            [[False, False, False], [True, True, True], [True, True, True]],
        )

    def test_rms_counts_free_atoms_only(self):
        for step in self.fixed["scan_steps"]:
            free = [v for force in step["forces_ry"][1:] for v in force]
            rms = math.sqrt(sum(v * v for v in free) / len(free))
            self.assertAlmostEqual(
                step["convergence"]["rms gradient"]["value"], rms, places=12
            )
        # Without flags every atom counts, as before.
        step = self.plain["scan_steps"][0]
        every = [v for force in step["forces_ry"] for v in force]
        self.assertAlmostEqual(
            step["convergence"]["rms gradient"]["value"],
            math.sqrt(sum(v * v for v in every) / len(every)),
            places=12,
        )

    def test_largest_force_without_bfgs_error_skips_fixed_atoms(self):
        point = {"forces_ry": [[0.0, 0.0, 0.5], [0.0, 0.1, 0.0]]}
        free = [[False, False, False], [True, True, True]]
        conv = P_STEPS._convergence(point, free)
        self.assertAlmostEqual(conv["max gradient"]["value"], 0.1)
        self.assertAlmostEqual(conv["rms gradient"]["value"], math.sqrt(0.01 / 3))

    def test_fixed_atom_has_no_force_vector(self):
        record = self.fixed["gradients"][0]
        self.assertEqual(record["vector"], [0.0, 0.0, 0.0])
        self.assertEqual(record["fixed_axes"], ["x", "y", "z"])
        self.assertNotIn("fixed_axes", self.fixed["gradients"][1])
        self.assertEqual(
            self.fixed["gradients"][1]["vector"], self.plain["gradients"][1]["vector"]
        )

    def test_one_fixed_axis(self):
        data = parse(with_flags(read("h2o_relax.out"), "O", "1   1   0"))
        self.assertEqual(data["free_axes"][0], [True, True, False])
        record = data["gradients"][0]
        self.assertEqual(record["fixed_axes"], ["z"])
        self.assertEqual(record["vector"][2], 0.0)
        step = data["scan_steps"][0]
        free = [v for force in step["forces_ry"] for v in force]
        del free[2]  # O's z
        self.assertAlmostEqual(
            step["convergence"]["rms gradient"]["value"],
            math.sqrt(sum(v * v for v in free) / len(free)),
            places=12,
        )

    def test_table_marks_fixed_atoms(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        # Settings go beside the module; keep them out of the repository.
        with patch.object(FORCES, "__file__", os.path.join(tmp.name, "force.py")):
            parser = MagicMock()
            parser.data = parse(with_flags(read("h2o_relax.out"), "O", "1   1   0"))
            hub = MagicMock()
            hub.attach_cell = True
            viewer = FORCES.ForceViewerDialog(
                hub, parser.data["gradients"], parser=parser
            )
            viewer.populate_force_table()
        table = viewer.force_table
        self.assertEqual(table.item(0, 0).text(), "O1 (z fixed)")
        self.assertEqual(table.item(0, 6).text(), "0.00000000")  # Fz
        self.assertEqual(table.item(1, 0).text(), "H2")


class TestVcRelaxKPoints(unittest.TestCase):
    """The k points of the final SCF, in the new cell, go with its eigenvalues."""

    def test_final_list_is_used(self):
        data = parse(read("si_vcrelax.out"), "si_vcrelax.out")
        first = data["kpoint_list"][0]["k"]
        self.assertAlmostEqual(first[0], 0.0924404, places=7)
        listed = data["bands"]["kpoints"]
        self.assertEqual(len(data["kpoint_list"]), len(listed))
        for row, k in zip(data["kpoint_list"], listed):
            for a, b in zip(row["k"], k):
                self.assertAlmostEqual(a, b, delta=6e-5)

    def test_list_cut_short_falls_back(self):
        text = read("si_vcrelax.out")
        lines = text.splitlines()
        last = max(i for i, l in enumerate(lines) if "number of k points=" in l)
        # The final list stops after five rows, as in a run still being written.
        cut = "\n".join(lines[: last + 7])
        data = parse(cut, "si_vcrelax.out")
        self.assertEqual(len(data["kpoint_list"]), 72)
        self.assertAlmostEqual(data["kpoint_list"][1]["k"][0], 0.2651650, places=7)


if __name__ == "__main__":
    unittest.main()
