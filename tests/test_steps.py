"""
tests/test_steps.py

Ionic steps, forces, stress, energy terms, run settings, magnetization and
eigenvalues, checked against the pw.x 7.4.1 samples.
"""

import math
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(__file__))
from _parser_loader import load_standalone_parser

P = load_standalone_parser("qe_steps_parser")
STEPS = sys.modules[P.__package__ + ".parser_steps"]
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")


def parsed(name):
    parser = P.QEParser()
    with open(os.path.join(SAMPLES, name), encoding="utf-8") as f:
        parser.load_from_memory(f.read(), name)
    return parser.data


class TestRelaxSteps(unittest.TestCase):
    def setUp(self):
        self.d = parsed("n2_relax.out")
        self.steps = self.d["scan_steps"]

    def test_one_step_per_converged_scf(self):
        self.assertEqual(len(self.steps), 5)
        self.assertEqual([s["step"] for s in self.steps], [1, 2, 3, 4, 5])

    def test_energies_in_ry_and_hartree(self):
        self.assertAlmostEqual(self.steps[0]["energy_ry"], -40.89864184)
        self.assertAlmostEqual(self.steps[-1]["energy_ry"], -40.90956268)
        self.assertAlmostEqual(self.steps[-1]["energy"], -40.90956268 / 2)

    def test_each_step_has_the_structure_its_scf_ran_on(self):
        first = self.steps[0]["coords"]
        self.assertAlmostEqual(math.dist(first[0], first[1]), 1.2, places=6)
        last = self.steps[-1]["coords"]
        self.assertAlmostEqual(
            math.dist(last[0], last[1]), 1.1746822834 - 0.0253177166, places=6
        )

    def test_forces_and_gradients(self):
        first = self.steps[0]
        self.assertEqual(
            first["forces_ry"], [[0.0, 0.0, 0.22036574], [0.0, 0.0, -0.22036574]]
        )
        self.assertAlmostEqual(first["total_force_ry"], 0.311644)
        grad = first["gradients"][0]
        self.assertEqual(grad["atom_idx"], 0)
        self.assertAlmostEqual(grad["vector"][2], -0.22036574)  # Ry/Bohr, as printed

    def test_bfgs_errors_become_the_convergence_values(self):
        conv = self.steps[0]["convergence"]
        self.assertAlmostEqual(conv["energy change"]["value"], 9.7e-02)  # Ry
        self.assertAlmostEqual(conv["max gradient"]["value"], 2.2e-01)  # Ry/Bohr
        self.assertIn("rms gradient", conv)
        self.assertNotIn("cell gradient", conv)

    def test_final_forces_are_the_last_steps(self):
        self.assertEqual(self.d["forces_ry"], self.steps[-1]["forces_ry"])
        self.assertEqual(self.d["gradients"], self.steps[-1]["gradients"])
        self.assertIsNone(self.d["pressure_kbar"])


class TestVariableCell(unittest.TestCase):
    def setUp(self):
        self.d = parsed("si_vcrelax.out")
        self.steps = self.d["scan_steps"]

    def test_every_step_has_its_own_cell(self):
        self.assertEqual(len(self.steps), 7)
        volumes = [s["volume"] for s in self.steps]
        self.assertAlmostEqual(volumes[1], 41.66588, places=3)
        self.assertAlmostEqual(volumes[-1], 38.46142, places=3)
        self.assertEqual(self.steps[-1]["lattice"], self.d["lattice"])

    def test_stress_and_cell_error(self):
        first = self.steps[0]
        self.assertAlmostEqual(first["pressure_kbar"], -101.73)
        self.assertEqual(first["stress_kbar"][0], [-101.54, -5.20, -5.20])
        self.assertAlmostEqual(first["stress_ry_bohr3"][0][0], -0.00069027)
        self.assertAlmostEqual(first["convergence"]["cell gradient"]["value"], 1.0e2)
        self.assertAlmostEqual(self.d["pressure_kbar"], -3.03)


class TestMolecularDynamics(unittest.TestCase):
    def setUp(self):
        self.d = parsed("si_md.out")
        self.steps = self.d["scan_steps"]

    def test_md_steps(self):
        self.assertEqual(self.d["calculation"], "md")
        self.assertEqual(len(self.steps), 8)
        self.assertEqual({s["type"] for s in self.steps}, {"md_step"})
        self.assertEqual([s["md_step"] for s in self.steps], list(range(1, 9)))

    def test_temperature_time_and_conserved_energy(self):
        second = self.steps[1]
        self.assertAlmostEqual(second["time_ps"], 0.0019)
        self.assertAlmostEqual(second["temperature_k"], 8.63741980)
        self.assertAlmostEqual(second["ekin_ry"], 0.00008206)
        self.assertAlmostEqual(second["constant_ry"], -15.68340969)

    def test_atoms_move_from_step_to_step(self):
        self.assertNotEqual(self.steps[0]["coords"], self.steps[-1]["coords"])


class TestEnergyTerms(unittest.TestCase):
    def test_metal_terms(self):
        terms = {
            t["label"]: t["value"] for t in parsed("au_scf.out")["energy_components"]
        }
        self.assertAlmostEqual(terms["one-electron contribution"], 8.35089760)
        self.assertAlmostEqual(terms["hartree contribution"], 7.29599361)
        self.assertAlmostEqual(terms["xc contribution"], -10.44095092)
        self.assertAlmostEqual(terms["ewald contribution"], -72.04783263)
        self.assertAlmostEqual(terms["smearing contrib. (-TS)"], -0.00040063)
        self.assertAlmostEqual(terms["internal energy E=F+TS"], -66.84189234)
        self.assertNotIn("estimated scf accuracy", terms)

    def test_md_prints_none(self):
        self.assertEqual(parsed("si_md.out")["energy_components"], [])


class TestSettingsAndMagnetization(unittest.TestCase):
    def test_settings(self):
        settings = dict(parsed("au_scf.out")["settings"])
        self.assertEqual(settings["Bravais-lattice index"], "2")
        self.assertEqual(settings["Electrons"], "11.00")
        self.assertEqual(settings["Kinetic-energy cutoff"], "25.0000  Ry")
        self.assertEqual(settings["Exchange-correlation"], "LDA")
        self.assertTrue(settings["k points"].startswith("28"))

    def test_spin_polarized_iron(self):
        d = parsed("fe_scf.out")
        self.assertAlmostEqual(d["total_magnetization"], 1.96)
        self.assertAlmostEqual(d["absolute_magnetization"], 2.05)
        self.assertEqual(len(d["site_moments"]), 1)
        self.assertEqual(d["site_moments"][0]["atom_idx"], 0)
        self.assertAlmostEqual(d["fermi_energy_ev"], 13.37)

    def test_no_magnetization_when_not_spin_polarized(self):
        d = parsed("si_scf.out")
        self.assertIsNone(d["total_magnetization"])
        self.assertEqual(d["site_moments"], [])


class TestBands(unittest.TestCase):
    def test_band_path(self):
        d = parsed("si_bands.out")
        self.assertEqual(d["calculation"], "nscf/bands")
        bands = d["bands"]
        self.assertEqual(len(bands["kpoints"]), 26)
        self.assertEqual(bands["kpoints"][0], [0.5, 0.5, 0.5])
        values = bands["eigenvalues"]["none"]
        self.assertEqual(len(values[0]), 8)
        self.assertAlmostEqual(values[0][0], -3.5008)
        self.assertAlmostEqual(values[0][-1], 13.7508)

    def test_spin_channels(self):
        bands = parsed("fe_scf.out")["bands"]
        self.assertEqual(set(bands["eigenvalues"]), {"up", "down"})
        self.assertEqual(len(bands["eigenvalues"]["up"]), len(bands["kpoints"]))
        self.assertEqual(len(bands["eigenvalues"]["down"]), len(bands["kpoints"]))

    def test_glued_k_coordinates(self):
        # pw.x prints "k = 0.3750-0.3750 0.6250" with no space before a minus sign.
        kpoints = parsed("si_scf.out")["bands"]["kpoints"]
        self.assertIn([0.375, -0.375, 0.625], kpoints)

    def test_failed_run_has_none(self):
        self.assertIsNone(parsed("si_error.out")["bands"])


class TestHelpers(unittest.TestCase):
    def test_cell_volume(self):
        self.assertAlmostEqual(STEPS.cell_volume([[2, 0, 0], [0, 3, 0], [0, 0, 4]]), 24)
        self.assertIsNone(STEPS.cell_volume([]))

    def test_gradient_is_minus_the_force_in_ry_per_bohr(self):
        records = STEPS.gradient_records([[0.2, -0.4, 0.0]])
        self.assertEqual(records, [{"atom_idx": 0, "vector": [-0.2, 0.4, -0.0]}])

    def test_steps_without_a_structure_are_skipped(self):
        parser = P.QEParser()
        parser.load_from_memory("!    total energy              =     -1.0 Ry\n", "x")
        self.assertEqual(parser.data["scan_steps"], [])


if __name__ == "__main__":
    unittest.main()


class TestRunDetails(unittest.TestCase):
    def test_magnetization_per_iteration(self):
        iterations = parsed("fe_scf.out")["scf_traces"][0]["iterations"]
        self.assertEqual(iterations[0]["magnetization"], 2.76)
        self.assertEqual(iterations[0]["abs_magnetization"], 2.76)
        self.assertEqual(iterations[1]["magnetization"], 2.61)
        self.assertEqual(iterations[-1]["magnetization"], 1.96)
        self.assertEqual(iterations[-1]["abs_magnetization"], 2.05)

    def test_no_magnetization_without_spin(self):
        iterations = parsed("si_scf.out")["scf_traces"][0]["iterations"]
        self.assertNotIn("magnetization", iterations[0])

    def test_kpoint_weights(self):
        points = parsed("si_scf.out")["kpoint_list"]
        self.assertEqual(len(points), 10)
        self.assertEqual(points[0], {"k": [-0.125, 0.125, 0.125], "weight": 0.0625})
        self.assertAlmostEqual(sum(p["weight"] for p in points), 2.0, places=5)
        fe = parsed("fe_scf.out")["kpoint_list"]
        self.assertAlmostEqual(sum(p["weight"] for p in fe), 1.0, places=5)

    def test_symmetry(self):
        self.assertEqual(
            parsed("si_scf.out")["symmetry"],
            "48 Sym. Ops., with inversion, found (24 have fractional translation)",
        )
        self.assertEqual(parsed("si_md.out")["symmetry"], "No symmetry found")
        self.assertEqual(
            parsed("n2_relax.out")["symmetry"], "8 Sym. Ops. (no inversion) found"
        )

    def test_timing(self):
        rows = parsed("si_scf.out")["timing"]
        self.assertEqual(len(rows), 24)
        self.assertEqual(
            rows[0],
            {
                "routine": "init_run",
                "cpu": "0.08s",
                "wall": "0.11s",
                "calls": 1,
                "group": "",
            },
        )
        by_name = {(r["group"], r["routine"]): r for r in rows}
        self.assertEqual(by_name[("called by h_psi", "h_psi:calbec")]["calls"], 248)
        self.assertEqual(by_name[("General routines", "fftw")]["calls"], 2190)
        self.assertEqual(rows[-1]["routine"], "PWSCF")
        self.assertEqual(rows[-1]["wall"], "0.19s")
        self.assertIsNone(rows[-1]["calls"])

    def test_failed_run_has_no_timing(self):
        self.assertEqual(parsed("si_error.out")["timing"], [])
