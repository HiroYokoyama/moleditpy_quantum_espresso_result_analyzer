"""
tests/test_regression_real_outputs.py

Regression tests built on real pw.x / projwfc.x 7.4.1 outputs: SCF cycles
stopped at electron_maxstep with scf_must_converge = .false., hybrid
functionals ("!!"), noncollinear magnetization (with and without
spin-orbit), the noncollinear PDOS without spin-orbit and k-resolved PDOS.
The QE 6.x lines are copied from the QE test-suite benchmarks of 6.1.
"""

import math
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
from _parser_loader import load_standalone_parser

P = load_standalone_parser("qe_real_outputs_parser")
PROPS = gui_harness.load_isolated("property_analysis")
G = gui_harness.load_isolated("gui")
PP = gui_harness.load_isolated("postproc")
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")


def read(name):
    with open(os.path.join(SAMPLES, name), encoding="utf-8") as f:
        return f.read()


def parse_text(text, name="x.out"):
    parser = P.QEParser()
    parser.load_from_memory(text, name)
    return parser.data


def parse(name):
    return parse_text(read(name), name)


class TestForcedScfConvergence(unittest.TestCase):
    """pw.x 7.4.1 prints "convergence has been achieved" for an SCF it stopped."""

    def test_relax(self):
        data = parse("si_relax_unconverged.out")
        self.assertEqual(data["termination_status"], "Terminated (SCF not converged)")
        self.assertEqual(data["unconverged_scf"], [1, 2, 3, 4])
        self.assertEqual(G.status_kind(data["termination_status"]), "warn")
        rows = dict(PROPS.property_rows(data))
        self.assertIn("cycles 1, 2, 3, 4", rows["SCF above conv_thr"])

    def test_md(self):
        data = parse("si_md_unconverged.out")
        self.assertEqual(data["termination_status"], "Terminated (SCF not converged)")
        self.assertEqual(data["unconverged_scf"], [1, 2, 3, 4])

    def test_converged_runs_unchanged(self):
        for name in (
            "si_scf.out",
            "fe_scf.out",
            "au_scf.out",
            "h2o_relax.out",
            "n2_relax.out",
            "si_vcrelax.out",
            "si_md.out",
            "fe_noncolin_scf.out",
            "au_noncolin_so_scf.out",
            "si_pbe0_scf.out",
        ):
            with self.subTest(name=name):
                data = parse(name)
                self.assertEqual(data["termination_status"], "Terminated normally")
                self.assertEqual(data["unconverged_scf"], [])

    def test_only_an_earlier_cycle(self):
        lines = read("si_relax_unconverged.out").splitlines()
        # The relax has tightened conv_thr to 1.9E-14 by its last SCF
        # ("new conv_thr"): 5.0E-13 still misses it, 1.0E-14 reaches it.
        last = max(i for i, line in enumerate(lines) if line.startswith("!"))
        lines[last + 1] = "     estimated scf accuracy    <          5.0E-13 Ry"
        self.assertEqual(
            parse_text("\n".join(lines) + "\n")["unconverged_scf"], [1, 2, 3, 4]
        )
        lines[last + 1] = "     estimated scf accuracy    <          1.0E-14 Ry"
        data = parse_text("\n".join(lines) + "\n")
        self.assertEqual(data["unconverged_scf"], [1, 2, 3])
        self.assertEqual(
            data["termination_status"],
            "Terminated (SCF not converged in 3 of 4 steps)",
        )
        self.assertEqual(G.status_kind(data["termination_status"]), "warn")

    def test_rounded_print_is_not_a_miss(self):
        text = read("si_scf.out")
        lines = text.splitlines()
        thr = next(i for i, l in enumerate(lines) if "scf convergence threshold" in l)
        lines[thr] = "     scf convergence threshold =      1.0E-08"
        bang = next(i for i, l in enumerate(lines) if l.startswith("!"))
        acc = next(
            i for i in range(bang + 1, bang + 6) if "estimated scf accuracy" in lines[i]
        )
        # 9.96E-09 < 1.0E-08 converges, and prints as 1.0E-08.
        lines[acc] = "     estimated scf accuracy    <          1.0E-08 Ry"
        self.assertEqual(parse_text("\n".join(lines) + "\n")["unconverged_scf"], [])
        lines[acc] = "     estimated scf accuracy    <       0.00000002 Ry"
        self.assertEqual(parse_text("\n".join(lines) + "\n")["unconverged_scf"], [1])

    def test_tightened_threshold_of_a_relax(self):
        """A relax lowers conv_thr ("new conv_thr"); later cycles use the new one."""
        data = parse("h2o_relax.out")
        self.assertEqual(data["unconverged_scf"], [])


class TestHybrid(unittest.TestCase):
    def test_pbe0(self):
        data = parse("si_pbe0_scf.out")
        self.assertAlmostEqual(data["final_energy_ry"], -15.65248801)
        self.assertEqual(data["energies_ry"], [-15.65248801])
        self.assertAlmostEqual(data["homo_ev"], 5.0053)
        self.assertEqual(data["termination_status"], "Terminated normally")


class TestNoncollinearMoments(unittest.TestCase):
    def test_fe_without_spin_orbit(self):
        data = parse("fe_noncolin_scf.out")
        self.assertEqual(data["total_magnetization_vector"], [1.20, 0.69, 1.39])
        self.assertAlmostEqual(
            data["total_magnetization"], math.sqrt(1.20**2 + 0.69**2 + 1.39**2)
        )
        self.assertEqual(data["absolute_magnetization"], 2.05)
        (site,) = data["site_moments"]
        self.assertEqual(site["atom_idx"], 0)
        self.assertAlmostEqual(site["charge"], 6.462694)
        self.assertEqual(site["vector"], [1.220917, 0.704860, 1.409836])
        self.assertAlmostEqual(
            site["magnetization"], math.sqrt(1.220917**2 + 0.704860**2 + 1.409836**2)
        )
        self.assertIsNone(data["site_moments_warning"])
        last = data["scf_traces"][-1]["iterations"][-1]
        self.assertAlmostEqual(last["magnetization"], data["total_magnetization"])
        rows = dict(PROPS.property_rows(data))
        self.assertIn("|m| 1.9938 (1.2209, 0.7049, 1.4098)", rows["Moment of Fe1"])
        self.assertIn("charge 6.4627", rows["Moment of Fe1"])
        self.assertIn("length of 1.20 0.69 1.39", rows["Total magnetization"])

    def test_au_with_spin_orbit(self):
        data = parse("au_noncolin_so_scf.out")
        (site,) = data["site_moments"]
        self.assertAlmostEqual(site["charge"], 17.332722)
        self.assertEqual(site["vector"], [0.0, 0.0, -0.000006])

    def test_qe6_block_without_radius(self):
        """QE 6.1 prints the charge without "(integrated on a sphere ..)"."""
        lines = read("fe_noncolin_scf.out").splitlines()
        i = max(k for k, l in enumerate(lines) if l.strip().startswith("charge :"))
        lines[i] = "     charge :     6.412621"
        data = parse_text("\n".join(lines) + "\n")
        self.assertAlmostEqual(data["site_moments"][0]["charge"], 6.412621)

    def test_collinear_unchanged(self):
        data = parse("fe_scf.out")
        self.assertIsNone(data["total_magnetization_vector"])
        self.assertTrue(data["site_moments"])
        self.assertNotIn("vector", data["site_moments"][0])


QE6_SITES = (
    "\n"
    "     Magnetic moment per site:\n"
    "     atom:    1    charge:    2.4546    magn:    0.1000    constr:    0.0000\n"
    "     atom:    2    charge:    2.4546    magn:   -0.1000    constr:    0.0000\n"
    "     atom:    3    charge:    0.4018    magn:    0.0000    constr:    0.0000\n"
)


class TestQe6RelaxMoments(unittest.TestCase):
    """pw.x before 6.6 integrated the moments around the starting positions."""

    def relax(self, version):
        text = read("h2o_relax.out")
        bang = text.rindex("\n!")
        text = text[:bang] + "\n" + QE6_SITES + text[bang:]
        text = text.replace("Program PWSCF v.7.4.1", f"Program PWSCF v.{version}", 1)
        return parse_text(text)

    def test_old_relax_warns(self):
        for version in ("6.1", "6.5", "5.4.0"):
            with self.subTest(version=version):
                data = self.relax(version)
                self.assertEqual(len(data["site_moments"]), 3)
                self.assertIn("fixed in QE 6.6", data["site_moments_warning"])
                rows = dict(PROPS.property_rows(data))
                self.assertIn("starting positions", rows["Moments note"])

    def test_fixed_versions_do_not(self):
        for version in ("6.6", "6.7MaX", "6.8", "7.4.1"):
            with self.subTest(version=version):
                self.assertIsNone(self.relax(version)["site_moments_warning"])

    def test_old_scf_does_not(self):
        text = read("fe_scf.out").replace("v.7.4.1", "v.6.4", 1)
        self.assertIsNone(parse_text(text)["site_moments_warning"])


class TestNoncollinearPdosReal(unittest.TestCase):
    """projwfc.x 7.4.1, Fe noncollinear without spin-orbit."""

    def test_projection_sums_both_spinor_components(self):
        pdos = PP.read_pdos(os.path.join(SAMPLES, "postproc", "fe_nc.pdos_tot"))
        self.assertFalse(pdos["spin"])
        n = len(pdos["energies"])
        for i in range(0, n, 97):
            total = sum(p["none"][i] for p in pdos["projections"])
            # The pdos_tot sum column, to the 3 digits projwfc.x prints
            # in each of the files added up.
            self.assertAlmostEqual(
                total, pdos["sum"]["none"][i], delta=0.01 * max(0.01, total)
            )
        # The d projection is ldosup + ldosdw of its file, not ldosup alone.
        d = next(p for p in pdos["projections"] if p["l"] == "d")
        name = "fe_nc.pdos_atm#1(Fe)_wfc#2(d)"
        with open(os.path.join(SAMPLES, "postproc", name), encoding="utf-8") as f:
            raw = [line.split() for line in f if not line.startswith("#")]
        i = pdos["energies"].index(12.371)
        row = next(r for r in raw if r and float(r[0]) == 12.371)
        self.assertAlmostEqual(d["none"][i], float(row[1]) + float(row[2]))
        self.assertGreater(float(row[2]), 0.1)

    def test_projwfc_weights(self):
        proj = PP.read_projwfc(
            os.path.join(SAMPLES, "postproc", "fe_noncolin_projwfc.out")
        )
        self.assertFalse(proj["spin"])
        weights = PP.fat_weights(proj, "element_l")
        self.assertAlmostEqual(weights["Fe s"][0][0], 0.557 + 0.095)
        self.assertAlmostEqual(weights["Fe p"][0][0], 0.293 + 0.050)


class TestKResolvedReal(unittest.TestCase):
    def test_refused_with_reason(self):
        path = os.path.join(SAMPLES, "postproc_kresolved", "si_kres.pdos_tot")
        with self.assertRaises(ValueError) as ctx:
            PP.read_pdos(path)
        self.assertIn("kresolveddos", str(ctx.exception))


if __name__ == "__main__":
    unittest.main()
