"""
tests/test_regression_parser.py

Regression tests for parser fixes: several runs in one file, alat precision,
energy terms, the species table, SCF blocks without a "!" line, hybrid
functionals, the termination status, the calculation type of a run in its
first SCF, fixed-width eigenvalues, truncated stress and k-point headers,
site moments, the cost of long MD runs and the final structure.

Each input is a pw.x 7.4.1 sample from tests/sample_outputs, edited in the
test where a case needs output the samples do not have.
"""

import math
import os
import sys
import time
import unittest

sys.path.insert(0, os.path.dirname(__file__))
from _parser_loader import load_standalone_parser

P = load_standalone_parser("qe_regression_parser")
STRUCTURE = sys.modules[P.__package__ + ".parser_structure"]
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")


def read(name):
    with open(os.path.join(SAMPLES, name), encoding="utf-8") as f:
        return f.read()


def parse_text(text, name="x.out"):
    parser = P.QEParser()
    parser.load_from_memory(text, name)
    return parser


def parse(text):
    return parse_text(text).data


def replace_once(text, old, new):
    assert old in text, old
    return text.replace(old, new, 1)


#: A hybrid-functional SCF as pw.x prints it: inner "!" SCFs, then "!!".
EXX_BLOCK = """

     EXX: now go back to refine exchange calculation

     total energy              =     -15.81000000 Ry
     Harris-Foulkes estimate   =     -15.81000000 Ry
     est. exchange err (dexx)  =       0.00120000 Ry
     - averaged Fock potential =       5.60000000 Ry
     + Fock energy             =      -2.80000000 Ry

     Self-consistent Calculation

     iteration #  1     ecut=    12.00 Ry     beta= 0.70
     total energy              =     -15.82000000 Ry
     estimated scf accuracy    <       0.00010000 Ry

     iteration #  2     ecut=    12.00 Ry     beta= 0.70

     End of self-consistent calculation

     highest occupied level (ev):     6.5000

!    total energy              =     -15.83000000 Ry
     estimated scf accuracy    <       0.00000010 Ry

     convergence has been achieved in   2 iterations

!!   total energy              =     -15.83000000 Ry
     Harris-Foulkes estimate   =     -15.83000000 Ry
     est. exchange err (dexx)  =       0.00000001 Ry

     EXX self-consistency reached
"""

#: Forces and a BFGS step after the "!!" energy of EXX_BLOCK.
EXX_BFGS = """
     Forces acting on atoms (cartesian axes, Ry/au):

     atom    1 type  1   force =     0.00000000    0.00000000    0.01000000
     atom    2 type  1   force =     0.00000000    0.00000000   -0.01000000

     Total force =     0.014142     Total SCF correction =     0.000001

     BFGS Geometry Optimization
     Energy error            =      9.7E-02 Ry
     Gradient error          =      2.2E-01 Ry/Bohr

     number of scf cycles    =   1
     number of bfgs steps    =   0

     energy             new  =     -15.8300000000 Ry

     new trust radius        =       0.2203657384 bohr
     new conv_thr            =       0.0000001000 Ry

"""


def si_with_exx(tail=""):
    """si_scf.out with a hybrid outer loop after its first SCF."""
    si = read("si_scf.out")
    i = si.index("     convergence has been achieved")
    j = si.index("\n", i)
    if tail:
        return si[:j] + EXX_BLOCK + tail
    return si[:j] + EXX_BLOCK + si[j:]


def n2_with_unconverged_second_scf():
    """n2_relax.out whose second SCF ends without "!" (scf_must_converge=.false.)."""
    n2 = read("n2_relax.out")
    bang = "!    total energy              =     -40.70522261 Ry"
    n2 = replace_once(n2, bang, " " + bang[1:])
    return replace_once(
        n2,
        "convergence has been achieved in   6 iterations\n\n"
        "     Forces acting on atoms (cartesian axes, Ry/au):\n\n"
        "     atom    1 type  1   force =     0.00000000    0.00000000   -1.41513817",
        "convergence NOT achieved after   6 iterations: proceeding\n\n"
        "     Forces acting on atoms (cartesian axes, Ry/au):\n\n"
        "     atom    1 type  1   force =     0.00000000    0.00000000   -1.41513817",
    )


def n2_at_step_limit():
    """n2_relax.out stopped at nstep: a last BFGS move, no final coordinates."""
    n2 = read("n2_relax.out")
    start = n2.index("     bfgs converged in")
    end = n2.index("End final coordinates\n") + len("End final coordinates\n")
    stop = (
        "\nATOMIC_POSITIONS (angstrom)\n"
        "N                0.0000000000        0.0000000000        0.0300000000\n"
        "N                0.0000000000        0.0000000000        1.1700000000\n"
        "\n     The maximum number of steps has been reached.\n\n"
        "     End of BFGS Geometry Optimization\n"
    )
    return n2[:start] + stop + n2[end:]


class TestSeveralRunsInOneFile(unittest.TestCase):
    """Item 1: only the last pw.x run of a file is read."""

    def test_vcrelax_then_scf_reads_the_scf(self):
        parser = parse_text(read("si_vcrelax.out") + read("si_scf.out"))
        d = parser.data
        self.assertEqual(d["calculation"], "scf")
        self.assertIsNone(d["bfgs"])
        self.assertIsNone(d["optimized_energy_ry"])
        self.assertEqual(len(d["structures"]), 1)
        self.assertEqual(d["energies_ry"], [-15.88456802])
        self.assertEqual(len(d["scan_steps"]), 1)
        self.assertEqual(len(d["scf_traces"]), 1)
        self.assertEqual(len(d["kpoint_list"]), 10)
        self.assertTrue(parser.lines[0].strip().startswith("Program PWSCF v."))
        self.assertEqual(parser.raw_content.count("Program PWSCF v."), 1)

    def test_error_in_an_earlier_run_is_not_this_runs_status(self):
        d = parse(read("si_error.out") + read("si_scf.out"))
        self.assertEqual(d["termination_status"], "Terminated normally")
        self.assertIsNone(d["error"])

    def test_error_in_the_last_run_is_reported(self):
        d = parse(read("n2_relax.out") + read("si_error.out"))
        self.assertIsNotNone(d["error"])
        self.assertTrue(d["termination_status"].startswith("Error termination"))
        self.assertEqual(d["scan_steps"], [])
        self.assertIsNone(d["final_energy_ry"])

    def test_unconverged_earlier_run_is_not_this_runs_status(self):
        d = parse(read("si_scf_unconverged.out") + read("si_scf.out"))
        self.assertEqual(d["termination_status"], "Terminated normally")

    def test_a_just_started_last_run_is_the_current_one(self):
        si = read("si_scf.out")
        started = si[: si.index("     Self-consistent Calculation")]
        d = parse(read("n2_relax.out") + started)
        self.assertEqual(d["termination_status"], "Running")
        self.assertEqual(d["energies_ry"], [])
        self.assertIsNone(d["bfgs"])
        self.assertIsNone(d["optimized_energy_ry"])
        self.assertEqual(d["timing"], [])


class TestAlatFromCelldm(unittest.TestCase):
    """Item 2: alat with the six decimals of celldm(1)."""

    def test_alat_has_six_decimals(self):
        d = parse(read("si_vcrelax.out"))
        self.assertAlmostEqual(d["alat_bohr"], 7.482934, places=9)

    def test_initial_cell_and_alat_positions_use_it(self):
        d = parse(read("si_vcrelax.out"))
        bohr = 0.529177210903
        first = d["structures"][0]
        a1 = first["lattice"][0]
        self.assertAlmostEqual(a1[1], 0.707107 * 7.482934 * bohr, places=9)
        lines = read("si_vcrelax.out").splitlines()
        tau = next(l for l in lines if "tau(   2)" in l)
        z = float(tau.split("(")[2].split()[2])
        self.assertAlmostEqual(first["coords"][1][2], z * 7.482934 * bohr, places=9)


class TestEnergyTermsAreAdditive(unittest.TestCase):
    """Item 3: only additive terms, and nothing after the list."""

    def test_metal_terms_add_up_to_the_free_energy(self):
        for name in ("au_scf.out", "fe_scf.out"):
            d = parse(read(name))
            labels = [t["label"] for t in d["energy_components"]]
            self.assertNotIn("internal energy E=F+TS", labels)
            self.assertIn("smearing contrib. (-TS)", labels)
            self.assertIn("ewald contribution", labels)
            total = sum(t["value"] for t in d["energy_components"])
            self.assertAlmostEqual(total, d["final_energy_ry"], places=6)

    def test_paw_breakdown_and_all_electron_energy_are_skipped(self):
        si = read("si_scf.out")
        i = si.index("!    total energy")
        j = si.index("\n", i)
        extra = "\n     total all-electron energy =      -1157.123456 Ry"
        text = si[:j] + extra + si[j:]
        text = replace_once(
            text,
            "     ewald contribution        =     -16.89975867 Ry",
            "     ewald contribution        =     -16.89975867 Ry\n"
            "     one-center paw contrib.   =      -2.50000000 Ry\n"
            "      -> PAW hartree energy AE =       1.00000000 Ry\n"
            "      -> PAW xc energy AE      =      -3.00000000 Ry",
        )
        labels = [t["label"] for t in parse(text)["energy_components"]]
        self.assertIn("one-center paw contrib.", labels)
        self.assertFalse(any(l.startswith("->") for l in labels))
        self.assertNotIn("total all-electron energy", labels)

    def test_makov_payne_energy_is_kept_apart(self):
        si = read("si_scf.out")
        corrected = "\n!    Total+Makov-Payne energy  =     -15.50382666 Ry"
        end = si.index("\n", si.index("!    total energy"))
        d = parse(si[:end] + "\n" + corrected + si[end:])
        self.assertEqual(d["makov_payne_energy_ry"], -15.50382666)
        self.assertEqual(d["final_energy_ry"], parse(si)["final_energy_ry"])
        # One printed before the last converged SCF belongs to an older step.
        start = si.index("!    total energy")
        d = parse(si[:start] + corrected[1:] + "\n" + si[start:])
        self.assertIsNone(d["makov_payne_energy_ry"])

    def test_bfgs_lines_after_the_energy_are_not_terms(self):
        d = parse(si_with_exx(EXX_BFGS))
        labels = [t["label"] for t in d["energy_components"]]
        for label in labels:
            self.assertFalse(label.startswith(("Energy error", "energy", "new")), label)
        self.assertNotIn("est. exchange err (dexx)", labels)


class TestSpeciesTable(unittest.TestCase):
    """Item 4: lowercase pseudopotential names and labels such as Hw or Nx."""

    def test_element_of_validates_two_letters(self):
        element_of = STRUCTURE.element_of
        self.assertEqual(element_of("Hw"), "H")
        self.assertEqual(element_of("Ow"), "O")
        self.assertEqual(element_of("OW"), "O")
        self.assertEqual(element_of("Ndw"), "Nd")
        self.assertEqual(element_of("Fe1"), "Fe")
        self.assertEqual(element_of("Fe_up"), "Fe")
        self.assertEqual(element_of("Cl1"), "Cl")

    def test_lowercase_psd_and_rows_that_do_not_match(self):
        n2 = read("n2_relax.out")
        n2 = replace_once(
            n2,
            "     N                 5.00    14.00700     N ( 1.00)\n",
            "     Q                 6.00    ********     O ( 1.00)\n"
            "     Nx                5.00    14.00700     n ( 1.00)\n",
        )
        n2 = n2.replace("        N      tau(", "        Nx     tau(")
        n2 = "\n".join(
            "Nx" + line[1:] if line.startswith("N   ") else line
            for line in n2.splitlines()
        )
        d = parse(n2)
        self.assertEqual(d["species"].get("Nx"), "N")
        self.assertEqual(d["atoms"], ["N", "N"])
        for structure in d["structures"]:
            self.assertEqual(structure["atoms"], ["N", "N"])


class TestScfWithoutBangLine(unittest.TestCase):
    """Item 5: an SCF without "!" keeps its forces away from the last step."""

    def test_forces_stay_with_their_step(self):
        d = parse(n2_with_unconverged_second_scf())
        steps = d["scan_steps"]
        self.assertEqual(len(steps), 4)
        self.assertEqual(
            steps[0]["forces_ry"], [[0.0, 0.0, 0.22036574], [0.0, 0.0, -0.22036574]]
        )
        self.assertAlmostEqual(steps[0]["total_force_ry"], 0.311644)
        self.assertAlmostEqual(
            steps[0]["convergence"]["energy change"]["value"], 9.7e-02
        )
        self.assertAlmostEqual(steps[1]["energy_ry"], -40.90895314)


class TestHybridFunctional(unittest.TestCase):
    """Item 6: with "!!" lines, only they are ionic-step energies."""

    def test_only_double_bang_energies_count(self):
        d = parse(si_with_exx())
        self.assertEqual(d["energies_ry"], [-15.83])
        self.assertAlmostEqual(d["final_energy_ry"], -15.83)
        self.assertEqual([s["energy_ry"] for s in d["scan_steps"]], [-15.83])

    def test_scf_trace_energy_stops_at_its_bang_line(self):
        d = parse(si_with_exx())
        first = d["scf_traces"][0]
        self.assertAlmostEqual(first["converged_energy"], -15.88456802)
        self.assertAlmostEqual(first["iterations"][-1]["energy"], -15.88456802)
        second = d["scf_traces"][1]
        self.assertAlmostEqual(second["converged_energy"], -15.83)

    def test_energy_terms_follow_the_double_bang_line(self):
        d = parse(si_with_exx())
        labels = [t["label"] for t in d["energy_components"]]
        self.assertNotIn("est. exchange err (dexx)", labels)
        self.assertNotIn("one-electron contribution", labels)


class TestTerminationStatus(unittest.TestCase):
    """Item 7: the status describes how the run ended."""

    def test_earlier_unconverged_scf_with_a_converged_last_one(self):
        d = parse(n2_with_unconverged_second_scf())
        self.assertEqual(d["termination_status"], "Terminated normally")

    def test_unconverged_last_scf(self):
        d = parse(read("si_scf_unconverged.out"))
        self.assertEqual(d["termination_status"], "SCF not converged")

    def test_relax_at_the_step_limit(self):
        d = parse(n2_at_step_limit())
        self.assertEqual(d["termination_status"], "Terminated (geometry not converged)")

    def test_bfgs_failure(self):
        n2 = read("n2_relax.out")
        start = n2.index("     bfgs converged in")
        end = n2.index("End final coordinates\n") + len("End final coordinates\n")
        n2 = (
            n2[:start]
            + "     bfgs failed after   5 scf cycles and   3 bfgs steps,"
            " convergence not achieved\n"
            + n2[end:]
        )
        d = parse(n2)
        self.assertEqual(d["termination_status"], "Terminated (geometry not converged)")

    def test_md_reaching_its_steps_is_normal(self):
        self.assertEqual(
            parse(read("si_md.out"))["termination_status"], "Terminated normally"
        )


class TestCalculationInFirstScf(unittest.TestCase):
    """Item 8: a run still in its first SCF is typed from its header."""

    def test_running_first_scf(self):
        for name, cut, kind in (
            ("n2_relax.out", "     BFGS Geometry Optimization", "relax"),
            ("si_md.out", "     Molecular Dynamics Calculation", "md"),
            ("si_vcrelax.out", "     BFGS Geometry Optimization", "vc-relax"),
            ("si_scf.out", "     End of self-consistent calculation", "scf"),
        ):
            text = read(name)
            d = parse(text[: text.index(cut)])
            self.assertEqual(d["calculation"], kind, name)

    def test_finished_runs_keep_their_type(self):
        self.assertEqual(parse(read("si_scf.out"))["calculation"], "scf")
        self.assertEqual(parse(read("si_md.out"))["calculation"], "md")


class TestFixedWidthEigenvalues(unittest.TestCase):
    """Item 9: eigenvalues are 9-character fields."""

    def test_values_of_1000_ev_touch_their_neighbour(self):
        si = read("si_scf.out")
        text = replace_once(
            si,
            "    -5.6782   4.5690   5.8860   5.8860\n",
            "    -5.6782   4.5690   5.88601234.5678\n",
        )
        values = parse(text)["bands"]["eigenvalues"]["none"][0]
        self.assertEqual(values, [-5.6782, 4.569, 5.886, 1234.5678])

    def test_asterisk_fields_keep_their_place(self):
        si = read("si_scf.out")
        text = replace_once(
            si,
            "    -5.6782   4.5690   5.8860   5.8860\n",
            "  *********1234.56782345.6789   5.8860\n",
        )
        values = parse(text)["bands"]["eigenvalues"]["none"][0]
        self.assertTrue(math.isnan(values[0]))
        self.assertEqual(values[1:], [1234.5678, 2345.6789, 5.886])


class TestTruncatedStress(unittest.TestCase):
    """Item 10: a stress row cut short does not stop the parse."""

    def test_cut_after_a_minus_sign(self):
        vc = read("si_vcrelax.out")
        i = vc.index("total   stress")
        row = vc.index("\n", vc.index("\n", i) + 1)  # end of the first row
        cut = vc.index("-", row)
        d = parse(vc[: cut + 1])
        self.assertAlmostEqual(d["pressure_kbar"], -101.73)
        self.assertIsNone(d["stress_kbar"])


class TestKpointHeaderOverflow(unittest.TestCase):
    """Item 11: a plane-wave count printed as asterisks."""

    def test_overflowed_pw_count(self):
        si = read("si_scf.out")
        d0 = parse(si)
        d = parse(si.replace("(   335 PWs)", "(****** PWs)"))
        self.assertEqual(len(d["bands"]["kpoints"]), len(d0["bands"]["kpoints"]))
        self.assertEqual(d["bands"]["kpoints"][0], [-0.125, 0.125, 0.125])


class TestMagnetizationForms(unittest.TestCase):
    """Item 12: the QE 6.x site moments and a noncollinear total."""

    def test_qe6_site_moments(self):
        fe = replace_once(
            read("fe_scf.out"),
            "     Magnetic moment per site  (integrated on atomic sphere of radius R)\n"
            "     atom   1 (R=0.357)  charge=  6.4627  magn=  1.9942",
            "     Magnetic moment per site:\n"
            "     atom:    1    charge:    6.4627    magn:    1.9942"
            "    constr:    0.0000",
        )
        self.assertEqual(
            parse(fe)["site_moments"],
            [{"atom_idx": 0, "charge": 6.4627, "magnetization": 1.9942}],
        )

    def test_noncollinear_total_is_its_length(self):
        lines = []
        for line in read("fe_scf.out").splitlines():
            if line.strip().startswith("total magnetization"):
                value = line.split("=")[1].split()[0]
                line = (
                    "     total magnetization       =     0.00     0.00"
                    f"     {value} Bohr mag/cell"
                )
            lines.append(line)
        d = parse("\n".join(lines))
        self.assertAlmostEqual(d["total_magnetization"], 1.96)


class TestLongMdIsLinear(unittest.TestCase):
    """Item 13: thousands of MD steps parse in seconds."""

    def test_4000_steps(self):
        lines = read("si_md.out").splitlines()
        bangs = [i for i, l in enumerate(lines) if l.startswith("!")]
        head, block, tail = (
            lines[: bangs[1]],
            lines[bangs[1] : bangs[2]],
            lines[bangs[2] :],
        )

        def timed(steps):
            text = "\n".join(head + block * steps + tail)
            start = time.perf_counter()
            data = parse(text)
            return data, time.perf_counter() - start

        _small, t_1000 = timed(1000)
        d, t_4000 = timed(4000)
        self.assertGreater(len(d["scan_steps"]), 4000)
        # Four times the steps: about four times the time when the parse is
        # linear, sixteen when quadratic. A ratio, not a wall-clock limit,
        # so a slow or busy runner (coverage on) does not fail it.
        self.assertLess(t_4000, 8 * t_1000)


class TestFinalStructureIsTheLastEvaluated(unittest.TestCase):
    """Item 14: the shown structure matches the final energy and forces."""

    def test_md(self):
        d = parse(read("si_md.out"))
        last = d["scan_steps"][-1]
        self.assertEqual(d["coords"], last["coords"])
        self.assertEqual(d["lattice"], last["lattice"])
        self.assertNotEqual(d["coords"], d["structures"][-1]["coords"])

    def test_relax_without_final_coordinates(self):
        d = parse(n2_at_step_limit())
        last = d["scan_steps"][-1]
        self.assertEqual(d["coords"], last["coords"])
        self.assertNotEqual(d["coords"], d["structures"][-1]["coords"])

    def test_converged_relax_keeps_the_final_block(self):
        d = parse(read("n2_relax.out"))
        self.assertAlmostEqual(d["coords"][1][2], 1.1746822834)


if __name__ == "__main__":
    unittest.main()
