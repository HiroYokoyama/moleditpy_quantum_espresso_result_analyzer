"""
tests/test_parser_issue16.py

Regressions for the pw.x parser findings of issue #16. Each case edits a
real 7.4.1 sample into the shape pw.x prints in that situation (the QE
source line is named in each test), since no such real output is in the
repository yet.
"""

import os
import re
import sys
import unittest

sys.path.insert(0, os.path.dirname(__file__))
from _parser_loader import load_standalone_parser

P = load_standalone_parser("qe_issue16_parser")
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")


def read(name):
    with open(os.path.join(SAMPLES, name), encoding="utf-8") as f:
        return f.read()


def parse(text, name="run.out"):
    parser = P.QEParser()
    parser.load_from_memory(text, name)
    return parser.data


class TestOldBanner(unittest.TestCase):
    """Before 6.2 the banner names the svn revision before "starts"."""

    def test_version_read_past_the_svn_revision(self):
        text = re.sub(
            r"Program PWSCF v\.\S+ starts on",
            "Program PWSCF v.6.1 (svn rev. 13369) starts on",
            read("si_scf.out"),
            count=1,
        )
        self.assertEqual(parse(text)["version"], "6.1")

    def test_current_banner_unchanged(self):
        self.assertEqual(parse(read("si_scf.out"))["version"], "7.4.1")


class TestEnergyTouchingEquals(unittest.TestCase):
    """electrons.f90 prints the total energy as F17.8 (FORMAT 9081)."""

    def test_energy_of_a_million_rydberg_read(self):
        text = re.sub(
            r"^(!?\s+total energy\s+)=\s+-?\d+\.\d+ Ry",
            r"\1=-1234567.12345678 Ry",
            read("h2o_relax.out"),
            flags=re.M,
        )
        self.assertIn("=-1234567.12345678 Ry", text)
        data = parse(text)
        self.assertEqual(data["final_energy_ry"], -1234567.12345678)
        energies = [s.get("energy_ry") for s in data["scan_steps"]]
        self.assertTrue(energies)
        self.assertTrue(all(e == -1234567.12345678 for e in energies), energies)


class TestTenThousandAtoms(unittest.TestCase):
    """summary.f90 prints the site number and tau index as I4."""

    def test_sites_past_9999_read(self):
        lines = [
            "     Program PWSCF v.7.4.1 starts on 10Dec2026 at 16:58:21 ",
            "",
            "     bravais-lattice index     =            1",
            "     lattice parameter (alat)  =     100.0000  a.u.",
            "     number of atoms/cell      =        10001",
            "",
            "     crystal axes: (cart. coord. in units of alat)",
            "               a(1) = (   1.000000   0.000000   0.000000 )  ",
            "               a(2) = (   0.000000   1.000000   0.000000 )  ",
            "               a(3) = (   0.000000   0.000000   1.000000 )  ",
            "",
            "     atomic species   valence    mass     pseudopotential",
            "     H                 1.00     1.00800     H ( 1.00)",
            "",
            "     site n.     atom                  positions (alat units)",
        ]
        for na in range(1, 10002):
            idx = "%4d" % na if na < 10000 else "****"
            lines.append(
                "      %s        H      tau(%s) = (%12.7f%12.7f%12.7f  )"
                % (idx, idx, (na % 100) / 100, (na // 100) / 101, 0.5)
            )
        lines += ["", "     number of k points=     1", ""]
        self.assertEqual(len(parse("\n".join(lines))["atoms"]), 10001)


class TestGluedCellRow(unittest.TestCase):
    """output_tau.f90 prints CELL_PARAMETERS rows as 3F14.9."""

    def test_value_below_minus_100_read(self):
        text = read("si_vcrelax.out")
        first = text.index("CELL_PARAMETERS (angstrom)")
        row = "   2.749208214  -0.002251267   2.749071379"
        self.assertGreater(text.index(row, first), 0)
        glued = text[:first] + text[first:].replace(
            row, "   2.749208214-100.002251267   2.749071379", 1
        )
        lattice = parse(glued)["structures"][1]["lattice"]
        self.assertEqual(
            [round(v, 6) for v in lattice[1]], [2.749208, -100.002251, 2.749071]
        )


class TestGrandCanonicalScf(unittest.TestCase):
    """electrons.f90 prints "!    total charge of GC-SCF" after each GC-SCF."""

    def test_charge_line_not_counted_as_an_scf(self):
        text = read("si_relax_unconverged.out")
        out, after_bang = [], False
        for line in text.splitlines(keepends=True):
            out.append(line)
            if line.startswith("!    total energy"):
                after_bang = True
            elif after_bang and "estimated scf accuracy" in line:
                out.append("\n!    total charge of GC-SCF    =       8.00000000 e\n")
                after_bang = False
        plain, gcscf = parse(text), parse("".join(out))
        self.assertIn("GC-SCF", "".join(out))
        self.assertEqual(gcscf["unconverged_scf"], plain["unconverged_scf"])
        self.assertEqual(gcscf["termination_status"], plain["termination_status"])


class TestSecondFinalBlock(unittest.TestCase):
    """An lsda relax reaching zero magnetization prints final coordinates twice.

    run_pwscf.f90 (lsda reset_magn) re-checks the first final structure with
    a new SCF; the relax can then move on and print a second final block.
    """

    def test_last_final_block_shown(self):
        lines = read("h2o_relax.out").splitlines(keepends=True)
        last_scf = max(
            i for i, l in enumerate(lines) if "Self-consistent Calculation" in l
        )
        end = max(
            i for i, l in enumerate(lines) if l.startswith("End final coordinates")
        )
        again = "".join(lines[last_scf : end + 1])
        self.assertIn("0.0110223211", again)
        second = (
            again.replace("-34.40431810", "-34.40500000")
            .replace("-34.4043180952", "-34.4050000000")
            .replace("0.0110223211", "0.0200000000")
        )
        notice = (
            "\n     lsda relaxation :  a final configuration with zero\n"
            "                        absolute magnetization has been found\n\n"
            "     the program is checking if it is really the minimum energy"
            " structure\n     by performing a new scf iteration without any"
            ' "electronic" history\n\n'
        )
        text = "".join(lines[: end + 1]) + notice + second + "".join(lines[end + 1 :])
        data = parse(text)
        self.assertEqual(data["coords"][0][2], 0.02)
        self.assertEqual(data["final_energy_ry"], -34.405)


class TestRestartedRelax(unittest.TestCase):
    """bfgs_module.f90 skips "BFGS Geometry Optimization" when restarted."""

    def test_restarted_bfgs_stopped_at_max_seconds_is_relax(self):
        text = read("si_relax_bfgs_nstep.out")
        cut = text.index("     The maximum number of steps has been reached.")
        self.assertIn("     BFGS Geometry Optimization\n", text[:cut])
        stopped = (
            text[:cut].replace("     BFGS Geometry Optimization\n", "")
            + "\n     Maximum CPU time exceeded\n\n"
            "     max_seconds     =    3600.00\n"
            "     elapsed seconds =    3601.20\n"
            + text[text.index("     Writing", cut) :]
        )
        data = parse(stopped)
        self.assertEqual(data["calculation"], "relax")
        self.assertEqual(
            data["termination_status"], "Terminated (stopped at max_seconds)"
        )


class TestRestartedMd(unittest.TestCase):
    """dynamics_module.f90 verlet skips md_init when its restart file exists."""

    MD_HEADER = (
        "     Molecular Dynamics Calculation\n"
        "     mass Si               =    28.09\n"
        "     Time step             =    20.00 a.u.,  0.9676 femto-seconds\n"
    )

    def test_restarted_md_is_md(self):
        text = read("si_md.out")
        self.assertIn(self.MD_HEADER, text)
        reference = parse(text)
        data = parse(text.replace(self.MD_HEADER, ""))
        self.assertEqual(data["calculation"], "md")
        self.assertEqual({s["type"] for s in data["scan_steps"]}, {"md_step"})
        self.assertEqual(data["coords"], reference["coords"])
        for step, ref in zip(data["scan_steps"], reference["scan_steps"]):
            self.assertAlmostEqual(step["time_ps"], ref["time_ps"], delta=1e-4)


def _load_bandgap():
    """bandgap.py from the package mounted by the parser loader."""
    import importlib

    return importlib.import_module(P.__name__.rsplit(".", 1)[0] + ".bandgap")


class TestFixedMagnetizationGap(unittest.TestCase):
    """nspin=2, fixed occupations and tot_magnetization (summary.f90 FORMAT 101).

    pw.x then fills each spin channel with its own count and prints one
    HOMO/LUMO over both channels (print_ks_energies.f90), which can put the
    LUMO below the HOMO.
    """

    DATA = {
        "bands": {
            "kpoints": [[0.0, 0.0, 0.0]],
            "eigenvalues": {
                "up": [[-20.0, -15.0, -12.0, -10.0, -9.0, -8.0, -6.0, -1.0]],
                "down": [[-19.0, -14.0, -11.0, -9.5, -8.5, -7.0, -2.0, 0.0]],
            },
        },
        "settings": [["Electrons", "12.00 (up:   7.00, down:   5.00)"]],
        "homo_ev": -6.0,
        "lumo_ev": -7.0,
        "fermi_energy_ev": None,
        "fermi_energies_ev": None,
        "noncollinear": False,
    }

    def test_each_channel_filled_with_its_own_count(self):
        result = _load_bandgap().band_gap(self.DATA)
        self.assertEqual(result["method"], "electron count")
        down = result["channels"]["down"]
        self.assertEqual((down["vbm"]["energy"], down["cbm"]["energy"]), (-8.5, -7.0))
        self.assertAlmostEqual(down["gap"], 1.5)
        self.assertAlmostEqual(result["channels"]["up"]["gap"], 5.0)

    def test_not_reported_as_a_metal(self):
        bandgap = _load_bandgap()
        result = bandgap.band_gap(self.DATA)
        self.assertFalse(result["metal"])
        self.assertTrue(result["inverted"])
        rows = dict(bandgap.gap_rows(self.DATA))
        self.assertNotIn("metal", rows["Band gap"])
        self.assertEqual(rows["Band gap (spin down)"], "1.5000 eV (direct)")

    def test_unpolarized_count_unchanged(self):
        data = dict(self.DATA, settings=[["Electrons", "8.00"]])
        data["bands"] = {
            "kpoints": [[0.0, 0.0, 0.0]],
            "eigenvalues": {"none": [[-5.0, -4.0, -3.0, -2.0, 1.0]]},
        }
        result = _load_bandgap().band_gap(data)
        self.assertEqual(result["vbm"]["energy"], -2.0)
        self.assertAlmostEqual(result["gap"], 3.0)
