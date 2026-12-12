"""
tests/test_steps.py

Ionic steps, forces, stress, energy terms, run settings, magnetization and
eigenvalues, checked against the pw.x 7.4.1 samples.
"""

import importlib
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
        # Computed one 20 a.u. (0.9676 fs) time step after the start.
        self.assertAlmostEqual(second["time_ps"], 0.0009676)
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
        # E = F + TS is a total, not an addend: the terms sum to the final energy.
        self.assertNotIn("internal energy E=F+TS", terms)
        self.assertAlmostEqual(sum(terms.values()), -66.84229297, places=7)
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
        self.assertEqual(d["calculation"], "bands")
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


STRUCT = sys.modules[P.__package__ + ".parser_structure"]
RESULTS = importlib.import_module(P.__package__ + ".results")


class TestReviewFixes(unittest.TestCase):
    """Findings of an outside review of the parser."""

    def test_every_key_exists_before_parsing(self):
        keys = set(P.QEParser().data)
        for name in (
            "si_scf.out",
            "fe_scf.out",
            "si_vcrelax.out",
            "si_md.out",
            "si_error.out",
        ):
            with self.subTest(name=name):
                self.assertEqual(set(parsed(name)), keys)
        self.assertIsNone(parsed("si_scf.out")["fermi_energies_ev"])
        # One Fermi level per spin only with a fixed tot_magnetization.
        parser = P.QEParser()
        parser.load_from_memory(
            "     the spin up/dw Fermi energies are    13.1000   13.5000 ev\n", "x.out"
        )
        self.assertEqual(parser.data["fermi_energies_ev"], [13.1, 13.5])
        self.assertIsNone(parser.data["fermi_energy_ev"])

    def test_nscf_and_bands_told_apart(self):
        self.assertEqual(parsed("si_bands.out")["calculation"], "bands")
        nscf = parsed(os.path.join("postproc", "si_pdos_nscf.out"))
        self.assertEqual(nscf["calculation"], "nscf")
        # An nscf grid has real k-point weights, so the DOS is available.
        self.assertTrue(RESULTS.dos_available(nscf))
        self.assertFalse(RESULTS.dos_available(parsed("si_bands.out")))
        self.assertEqual(
            parsed(os.path.join("postproc", "si_eps_nscf.out"))["calculation"], "nscf"
        )

    def test_eigenvalues_touching_overflowing_and_exponent(self):
        parser = P.QEParser()
        text = "\n".join(
            [
                "     End of band structure calculation",
                "",
                "          k = 0.0000 0.0000 0.0000 (  100 PWs)   bands (ev):",
                "",
                "  -100.1234-99.8765*********   1.0E+00   2.5000",
                "",
                "     Writing all to output data dir",
            ]
        )
        parser.load_from_memory(text, "x.out")
        values = parser.data["bands"]["eigenvalues"]["none"][0]
        self.assertEqual(len(values), 5)
        self.assertEqual(values[:2], [-100.1234, -99.8765])
        self.assertTrue(math.isnan(values[2]))
        self.assertEqual(values[3:], [1.0, 2.5])

    def test_isolation_in_a_sheared_cell(self):
        # A strongly sheared cell: b leans over a, so the Cartesian x extent
        # says nothing about the vacuum between images along a.
        lattice = [[10.0, 0.0, 0.0], [9.0, 10.0, 0.0], [0.0, 0.0, 10.0]]
        molecule = [[0.0, 0.0, 0.0], [1.1, 0.0, 0.0], [5.5, 4.0, 0.0]]
        # Measured between lattice planes, several Angstrom of vacuum remain
        # along every vector: isolated.
        self.assertTrue(STRUCT.is_isolated(molecule, lattice))
        # A chain running along a, its atoms 2 A apart: never isolated.
        chain = [[2.0 * i, 0.0, 0.0] for i in range(5)]
        self.assertFalse(STRUCT.is_isolated(chain, lattice))
        # The old rule's failure: every vector is 10 A or longer, so comparing
        # lengths called a lone atom isolated, but the planes along a are only
        # 1 A apart: there is no vacuum.
        thin = [[10.0, 0.0, 0.0], [9.95, 1.0, 0.0], [0.0, 0.0, 10.0]]
        self.assertFalse(STRUCT.is_isolated([[0.0, 0.0, 0.0]], thin))

    def test_isolated_molecule_cut_by_the_cell_boundary(self):
        lattice = [[10.0, 0.0, 0.0], [0.0, 10.0, 0.0], [0.0, 0.0, 10.0]]
        # N2 straddling x = 0: one atom at 9.45, its partner at 0.0 (wrapped).
        n2 = [[9.45, 5.0, 5.0], [0.0, 5.0, 5.0]]
        self.assertTrue(STRUCT.is_isolated(n2, lattice))
        self.assertTrue(parsed("n2_relax.out")["isolated_molecule"])
        self.assertFalse(parsed("si_scf.out")["isolated_molecule"])


if __name__ == "__main__":
    unittest.main()
