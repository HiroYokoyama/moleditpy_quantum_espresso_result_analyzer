"""
tests/test_parser_audit.py

Regressions for the parser findings of the 1.1.1 audit, which compared this
analyzer with the VASP one: runs that pw.x stops early on purpose
(max_seconds, the exit file), relaxations by FIRE and by damped cell
dynamics (vcsmd), and outputs read while pw.x is still writing a block.

The synthetic outputs are real 7.4.1 samples with the lines that pw.x 7.4.1
prints in those cases (check_stop.f90, dynamics_module.f90 ``fire``,
vcsmd.f90) put in place of the original ones.
"""

import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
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


def tail_from(text, marker="     Writing all"):
    """The end of *text* from the restart-writing line on (timings, JOB DONE)."""
    return text[text.index(marker) :]


class TestStoppedOnPurpose(unittest.TestCase):
    """pw.x prints why it stopped, saves a restart and still prints JOB DONE."""

    MAX_SECONDS = (
        "\n     Maximum CPU time exceeded\n\n"
        "     max_seconds     =      60.00\n"
        "     elapsed seconds =      61.32\n\n"
    )
    EXIT_FILE = "\n     Program stopped by user request\n\n"

    def relax_stopped_after_two_steps(self, message):
        text = read("h2o_relax.out")
        lines = text.split("\n")
        blocks = [
            i for i, line in enumerate(lines) if line.startswith("ATOMIC_POSITIONS")
        ]
        end = blocks[1] + 1
        while lines[end].strip():
            end += 1
        return "\n".join(lines[:end]) + "\n" + message + tail_from(text)

    def test_relax_at_max_seconds_is_not_terminated_normally(self):
        data = parse(self.relax_stopped_after_two_steps(self.MAX_SECONDS))
        self.assertEqual(data["calculation"], "relax")
        self.assertEqual(
            data["termination_status"], "Terminated (stopped at max_seconds)"
        )
        self.assertFalse(data["converged"])
        self.assertEqual(len(data["scan_steps"]), 2)

    def test_relax_stopped_by_the_exit_file(self):
        data = parse(self.relax_stopped_after_two_steps(self.EXIT_FILE))
        self.assertEqual(
            data["termination_status"], "Terminated (stopped by user request)"
        )
        self.assertFalse(data["converged"])

    def test_scf_stopped_inside_the_scf(self):
        text = read("si_scf.out")
        cut = text.index("     iteration #  4")
        data = parse(text[:cut] + self.MAX_SECONDS + tail_from(text))
        self.assertEqual(
            data["termination_status"], "Terminated (stopped at max_seconds)"
        )
        self.assertIsNone(data["final_energy_ry"])

    def test_hub_colours_a_stop_as_a_warning(self):
        gui = gui_harness.load_isolated("gui")
        for status in (
            "Terminated (stopped at max_seconds)",
            "Terminated (stopped by user request)",
        ):
            self.assertEqual(gui.status_kind(status), "warn")

    def test_an_error_still_comes_first(self):
        text = read("si_error.out")
        index = text.index(" %%%%")
        data = parse(text[:index] + self.MAX_SECONDS + text[index:])
        self.assertTrue(data["termination_status"].startswith("Error termination"))


def as_fire(text):
    """A damped-dynamics relax rewritten with the lines FIRE prints instead."""
    for old, new in (
        (
            "     Damped Dynamics Calculation\n",
            "     Minimization using the FIRE algorithm\n",
        ),
        ("     Entering Dynamics:    iteration", "     Entering FIRE :    iteration"),
        (
            "     Damped Dynamics: convergence achieved in",
            "     FIRE: convergence achieved in",
        ),
        ("     End of damped dynamics calculation", "     End of FIRE minimization"),
        ("     End of molecular dynamics calculation", "     End of FIRE minimization"),
    ):
        text = text.replace(old, new)
    return text


class TestFireRelax(unittest.TestCase):
    """ion_dynamics = 'fire' (QE 7): its own section and convergence line."""

    def test_converged_fire_relax(self):
        text = as_fire(read("si_damp_relax.out"))
        self.assertNotIn("Damped Dynamics", text)
        data = parse(text)
        self.assertEqual(data["calculation"], "relax")
        self.assertTrue(data["converged"])
        self.assertEqual(data["termination_status"], "Terminated normally")

    def test_fire_relax_at_nstep(self):
        text = as_fire(read("si_damp_relax_nstep.out"))
        self.assertNotIn("Begin final coordinates", text)
        data = parse(text)
        self.assertEqual(data["calculation"], "relax")
        self.assertFalse(data["converged"])
        self.assertEqual(
            data["termination_status"], "Terminated (geometry not converged)"
        )


def as_damped_vc_relax(converged):
    """The vc-md sample turned into a vc-relax by Parrinello-Rahman damped dynamics.

    vcsmd checks convergence on each step before it moves the atoms; a
    converged run prints the result and the final coordinates there instead
    of the next "Entering Dynamics" step.
    """
    text = read("si_vcmd.out")
    for name, value in (
        ("energy", "1.0E-04"),
        ("force", "1.0E-03"),
        ("press", "5.0E-01"),
    ):
        old = f"     {name} convergence thresh."
        start = text.index(old)
        end = text.index("\n", start)
        text = text[:start] + text[start:end].replace("0.0E+00", value) + text[end:]
    first = text.index("     Entering Dynamics;  it =     1")
    text = (
        text[:first]
        + "     Parrinello-Rahman Damped Cell Dynamics Minimization:\n"
        + "     convergence thresholds EPSE = 1.00E-04  EPSF = 1.00E-03\n\n"
        + text[first:]
    )
    if not converged:
        return text
    lines = text.split("\n")
    cells = [i for i, line in enumerate(lines) if line.startswith("CELL_PARAMETERS")]
    positions = [
        i for i, line in enumerate(lines) if line.startswith("ATOMIC_POSITIONS")
    ]
    cell = lines[cells[-2] : cells[-2] + 4]
    atoms = lines[positions[-2] : positions[-2] + 3]
    start = text.index("     Entering Dynamics;  it =     4")
    end = text.index("     Writing all")
    final = "\n".join(
        [
            "     Parrinello-Rahman Damped Cell Dynamics Minimization:",
            "     convergence achieved, Efinal=   -15.86582087",
            "",
            "-" * 72,
            "",
            "Begin final coordinates",
            "     new unit-cell volume =    265.03505 a.u.^3 (    39.27414 Ang^3 )",
            "",
            *cell,
            "",
            *atoms,
            "End final coordinates",
            "",
            "",
        ]
    )
    return text[:start] + final + text[end:]


class TestDampedCellDynamicsRelax(unittest.TestCase):
    """cell_dynamics = 'damp-pr' / 'damp-w': vcsmd prints its own result line."""

    def test_converged(self):
        data = parse(as_damped_vc_relax(converged=True))
        self.assertEqual(data["calculation"], "vc-relax")
        self.assertTrue(data["converged"])
        self.assertEqual(data["termination_status"], "Terminated normally")

    def test_at_nstep(self):
        data = parse(as_damped_vc_relax(converged=False))
        self.assertEqual(data["calculation"], "vc-relax")
        self.assertFalse(data["converged"])
        self.assertEqual(
            data["termination_status"], "Terminated (geometry not converged)"
        )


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


class TestRealOutputs(unittest.TestCase):
    """The same cases in outputs pw.x 7.4.1 really wrote (sample_outputs/si_*.out).

    The classes above rewrite other samples; these files are the runs
    themselves: FIRE and damped-cell-dynamics relaxations that converged or
    reached nstep, and runs stopped by max_seconds and by the exit file.
    """

    def run_of(self, name):
        return parse(read(name), name)

    def test_fire_relax_converged(self):
        data = self.run_of("si_fire_relax.out")
        self.assertEqual(data["calculation"], "relax")
        self.assertTrue(data["converged"])
        self.assertEqual(data["termination_status"], "Terminated normally")
        # "FIRE: convergence achieved in 14 steps": 15 SCF steps in all.
        self.assertEqual(len(data["scan_steps"]), 15)
        self.assertAlmostEqual(data["final_energy_ry"], -15.87229456, places=8)

    def test_fire_relax_at_nstep(self):
        data = self.run_of("si_fire_nstep.out")
        self.assertIn(
            "The maximum number of steps has been reached.", read("si_fire_nstep.out")
        )
        self.assertEqual(data["calculation"], "relax")
        self.assertFalse(data["converged"])
        self.assertEqual(
            data["termination_status"], "Terminated (geometry not converged)"
        )
        self.assertEqual(len(data["scan_steps"]), 2)

    def test_damped_cell_dynamics_converged(self):
        data = self.run_of("si_vcrelax_damp.out")
        self.assertEqual(data["calculation"], "vc-relax")
        self.assertTrue(data["converged"])
        self.assertEqual(data["termination_status"], "Terminated normally")
        self.assertEqual(len(data["scan_steps"]), 67)
        # vcsmd's "convergence achieved, Efinal=   -15.88608531".
        self.assertAlmostEqual(data["final_energy_ry"], -15.88608531, places=8)

    def test_damped_cell_dynamics_at_nstep(self):
        text = read("si_vcrelax_damp_nstep.out")
        self.assertIn("Maximum number of iterations reached, stopping", text)
        data = self.run_of("si_vcrelax_damp_nstep.out")
        self.assertEqual(data["calculation"], "vc-relax")
        self.assertFalse(data["converged"])
        self.assertEqual(
            data["termination_status"], "Terminated (geometry not converged)"
        )
        self.assertEqual(len(data["scan_steps"]), 60)

    def test_stopped_at_max_seconds(self):
        data = self.run_of("si_max_seconds.out")
        self.assertEqual(
            data["termination_status"], "Terminated (stopped at max_seconds)"
        )
        self.assertFalse(data["converged"])
        # Stopped before the first SCF ended: no energy to show.
        self.assertIsNone(data["final_energy_ry"])

    def test_stopped_by_the_exit_file(self):
        data = self.run_of("si_exit_file.out")
        self.assertEqual(
            data["termination_status"], "Terminated (stopped by user request)"
        )
        self.assertFalse(data["converged"])
        self.assertIsNone(data["final_energy_ry"])
