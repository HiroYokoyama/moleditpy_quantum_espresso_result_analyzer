"""
tests/test_parser.py

QEParser on real pw.x 7.4.1 outputs of textbook systems (tests/sample_outputs,
inputs beside them). Expected values are worked out independently of the
parser: lattice vectors and distances from the input geometry, energies and
levels copied from the output text.
"""

import math
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(__file__))
from _parser_loader import load_standalone_parser

P = load_standalone_parser()
BOHR = 0.529177210903
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")


def parse(name):
    """Data of the sample *name*."""
    with open(os.path.join(SAMPLES, name), encoding="utf-8") as f:
        parser = P.QEParser()
        parser.load_from_memory(f.read(), name)
    return parser.data


def length(vector):
    return math.sqrt(sum(v * v for v in vector))


class TestSiliconScf(unittest.TestCase):
    """Diamond Si, ibrav=2, celldm(1)=10.20 bohr, 2 atoms."""

    @classmethod
    def setUpClass(cls):
        cls.d = parse("si_scf.out")

    def test_program_and_status(self):
        self.assertEqual(self.d["program"], "PWSCF")
        self.assertEqual(self.d["version"], "7.4.1")
        self.assertEqual(self.d["termination_status"], "Terminated normally")
        self.assertEqual(self.d["calculation"], "scf")

    def test_fcc_primitive_cell(self):
        a = 10.20 * BOHR
        self.assertEqual(len(self.d["lattice"]), 3)
        for vector in self.d["lattice"]:
            self.assertAlmostEqual(length(vector), a / math.sqrt(2), places=4)

    def test_atoms_at_the_diamond_positions(self):
        a = 10.20 * BOHR
        self.assertEqual(self.d["atoms"], ["Si", "Si"])
        self.assertAlmostEqual(
            math.dist(*self.d["coords"]), a * math.sqrt(3) / 4, places=4
        )
        self.assertFalse(self.d["isolated_molecule"])

    def test_energy_and_highest_level(self):
        self.assertAlmostEqual(self.d["final_energy_ry"], -15.88456802)
        self.assertAlmostEqual(
            self.d["final_energy_ev"], -15.88456802 * 13.605693122990
        )
        self.assertAlmostEqual(self.d["homo_ev"], 5.8860)
        self.assertIsNone(self.d["lumo_ev"])
        self.assertIsNone(self.d["fermi_energy_ev"])

    def test_scf_trace_ends_with_the_converged_energy(self):
        (trace,) = self.d["scf_traces"]
        iters = trace["iterations"]
        self.assertEqual([d["iter"] for d in iters], [1, 2, 3, 4, 5, 6])
        self.assertAlmostEqual(iters[0]["energy"], -15.88117075)
        self.assertAlmostEqual(iters[0]["accuracy"], 0.06142754)
        self.assertAlmostEqual(iters[-1]["energy"], -15.88456802)
        self.assertAlmostEqual(iters[-1]["accuracy"], 2.3e-10)


class TestGoldMetal(unittest.TestCase):
    """fcc Au with Marzari-Vanderbilt smearing: a Fermi energy, no HOMO."""

    @classmethod
    def setUpClass(cls):
        cls.d = parse("au_scf.out")

    def test_fermi_energy(self):
        self.assertAlmostEqual(self.d["fermi_energy_ev"], 15.6891)
        self.assertIsNone(self.d["homo_ev"])

    def test_one_atom_cell(self):
        self.assertEqual(self.d["atoms"], ["Au"])
        for vector in self.d["lattice"]:
            self.assertAlmostEqual(length(vector), 7.70 * BOHR / math.sqrt(2), places=4)

    def test_energy(self):
        self.assertAlmostEqual(self.d["final_energy_ry"], -66.84229297)


class TestNitrogenRelax(unittest.TestCase):
    """N2 in a 12 bohr cubic box, started at 1.200 A."""

    @classmethod
    def setUpClass(cls):
        cls.d = parse("n2_relax.out")

    def test_calculation_and_status(self):
        self.assertEqual(self.d["calculation"], "relax")
        self.assertEqual(self.d["termination_status"], "Terminated normally")

    def test_final_bond_from_the_final_coordinates(self):
        self.assertEqual(self.d["atoms"], ["N", "N"])
        self.assertAlmostEqual(
            math.dist(*self.d["coords"]), 1.1746822834 - 0.0253177166, places=8
        )

    def test_box_kept_and_molecule_recognised(self):
        for vector in self.d["lattice"]:
            self.assertAlmostEqual(length(vector), 12.0 * BOHR, places=6)
        self.assertTrue(self.d["isolated_molecule"])

    def test_first_structure_is_the_input(self):
        first = self.d["structures"][0]
        self.assertAlmostEqual(math.dist(*first["coords"]), 1.200, places=5)

    def test_optimisation_result(self):
        self.assertEqual(self.d["optimized_quantity"], "energy")
        self.assertAlmostEqual(self.d["optimized_energy_ry"], -40.9095626781)
        self.assertEqual(self.d["bfgs"], {"scf_cycles": 5, "steps": 3})
        self.assertEqual(len(self.d["scf_traces"]), 5)
        self.assertEqual(len(self.d["energies_ry"]), 5)

    def test_highest_level_is_the_last_printed(self):
        self.assertAlmostEqual(self.d["homo_ev"], -9.3639, places=4)


class TestSiliconVcRelax(unittest.TestCase):
    """Si started from a 2.80 A fcc cell with one atom displaced; the cell shrinks."""

    @classmethod
    def setUpClass(cls):
        cls.d = parse("si_vcrelax.out")

    def test_calculation(self):
        self.assertEqual(self.d["calculation"], "vc-relax")
        self.assertEqual(self.d["termination_status"], "Terminated normally")

    def test_final_cell_is_the_printed_final_cell(self):
        expected = [
            [-0.001959668, 2.679044428, 2.679044428],
            [2.678246164, -0.001061656, 2.678144927],
            [2.678246164, 2.678144927, -0.001061656],
        ]
        for got, want in zip(self.d["lattice"], expected):
            for g, w in zip(got, want):
                self.assertAlmostEqual(g, w, places=9)

    def test_final_atoms_from_crystal_coordinates(self):
        lattice = self.d["lattice"]
        frac = [0.2552696565, 0.2500024745, 0.2500024745]
        want = [sum(frac[i] * lattice[i][k] for i in range(3)) for k in range(3)]
        for g, w in zip(self.d["coords"][1], want):
            self.assertAlmostEqual(g, w, places=9)

    def test_first_cell_is_the_input_cell(self):
        first = self.d["structures"][0]
        for vector in first["lattice"]:
            self.assertAlmostEqual(length(vector), 2.8 * math.sqrt(2), places=4)

    def test_every_structure_and_cell_change_is_kept(self):
        # Input and five BFGS steps; the final block repeats the last one.
        self.assertEqual(len(self.d["structures"]), 6)
        volumes = [
            abs(
                s["lattice"][0][0]
                * (
                    s["lattice"][1][1] * s["lattice"][2][2]
                    - s["lattice"][1][2] * s["lattice"][2][1]
                )
                - s["lattice"][0][1]
                * (
                    s["lattice"][1][0] * s["lattice"][2][2]
                    - s["lattice"][1][2] * s["lattice"][2][0]
                )
                + s["lattice"][0][2]
                * (
                    s["lattice"][1][0] * s["lattice"][2][1]
                    - s["lattice"][1][1] * s["lattice"][2][0]
                )
            )
            for s in self.d["structures"]
        ]
        self.assertAlmostEqual(volumes[-1], 38.46142, places=3)

    def test_enthalpy_and_the_last_scf_are_both_kept(self):
        self.assertEqual(self.d["optimized_quantity"], "enthalpy")
        self.assertAlmostEqual(self.d["optimized_energy_ry"], -15.8861415732)
        # The final SCF on the relaxed cell recomputes the G-vectors.
        self.assertAlmostEqual(self.d["final_energy_ry"], -15.88483295)
        self.assertEqual(self.d["bfgs"], {"scf_cycles": 6, "steps": 5})


class TestFailures(unittest.TestCase):
    def test_unconverged_scf_is_not_reported_as_normal(self):
        d = parse("si_scf_unconverged.out")
        self.assertEqual(d["termination_status"], "SCF not converged")
        self.assertIsNone(d["final_energy_ry"])
        (trace,) = d["scf_traces"]
        self.assertEqual(len(trace["iterations"]), 3)

    def test_error_block(self):
        d = parse("si_error.out")
        self.assertEqual(
            d["error"],
            {
                "routine": "readpp",
                "code": 1,
                "message": "file ./Si_missing.UPF not found",
            },
        )
        self.assertEqual(
            d["termination_status"],
            "Error termination (readpp: file ./Si_missing.UPF not found)",
        )
        self.assertEqual(d["atoms"], [])

    def test_unfinished_output_is_running(self):
        with open(os.path.join(SAMPLES, "si_scf.out"), encoding="utf-8") as f:
            text = f.read()
        parser = P.QEParser()
        parser.load_from_memory(text[: text.index("End of self-consistent")], "x")
        self.assertEqual(parser.data["termination_status"], "Running")


class TestHelpers(unittest.TestCase):
    def test_element_of_species_labels(self):
        element_of = sys.modules[P.__package__ + ".parser_structure"].element_of
        self.assertEqual(element_of("Fe1"), "Fe")
        self.assertEqual(element_of("O_h"), "O")
        self.assertEqual(element_of("SI"), "Si")
        self.assertEqual(element_of("X1", {"X1": "Cu"}), "Cu")

    def test_progress_reports_every_step_and_can_cancel(self):
        seen = []
        parser = P.QEParser()
        parser.load_from_memory("", "x", progress=lambda d, t, l: seen.append((d, t)))
        total = len(P.QEParser.PARSE_STEPS)
        self.assertEqual(seen[-1], (total, total))

        def cancel(done, total, label):
            raise P.ParseCancelled(label)

        with self.assertRaises(P.ParseCancelled):
            P.QEParser().load_from_memory("", "x", progress=cancel)


if __name__ == "__main__":
    unittest.main()
