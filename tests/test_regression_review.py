"""
tests/test_regression_review.py

Regressions for wrong or confusing results found in the pw.x and
post-processing reviews after 0.3.0: atom fields past 9999, the time of an
MD step, files paired by guess, settings that kept their first value, the
repeated final geometry of a relax and step names with gaps.
"""

import math
import os
import re
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
from _parser_loader import load_standalone_parser

P = load_standalone_parser("qe_review_parser")
PP = gui_harness.load_isolated("postproc")
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")
POSTPROC = os.path.join(SAMPLES, "postproc")

#: si_md.in: dt = 20 a.u., printed as 0.9676 femto-seconds.
DT_PS = 0.0009676


def read(name):
    with open(os.path.join(SAMPLES, name), encoding="utf-8") as f:
        return f.read()


def parse_text(text, name="x.out"):
    parser = P.QEParser()
    parser.load_from_memory(text, name)
    return parser.data


def parse(name):
    return parse_text(read(name), name)


def settings(data):
    return dict(data["settings"])


class TestOverflowedAtomFields(unittest.TestCase):
    """pw.x writes the atom number as I4: past 9999 it is asterisks."""

    def test_forces_keep_every_atom(self):
        text = read("n2_relax.out")
        text = text.replace("atom    2 type  1   force", "atom **** type **   force")
        text = text.replace("tau(   2)", "tau(****)")
        data = parse_text(text)
        expected = parse("n2_relax.out")
        self.assertEqual(len(data["structures"][0]["atoms"]), 2)
        self.assertEqual(len(data["scan_steps"]), len(expected["scan_steps"]))
        for step, reference in zip(data["scan_steps"], expected["scan_steps"]):
            self.assertEqual(step["forces_ry"], reference["forces_ry"])
            self.assertEqual(step["gradients"], reference["gradients"])
        self.assertAlmostEqual(data["scan_steps"][0]["forces_ry"][1][2], -0.22036574)

    def test_site_moment(self):
        text = read("fe_scf.out").replace("atom   1 (R=", "atom **** (R=")
        moments = parse_text(text)["site_moments"]
        self.assertEqual(len(moments), 1)
        self.assertEqual(moments[0]["atom_idx"], 0)
        self.assertAlmostEqual(moments[0]["magnetization"], 1.9942)


class TestMdStepTime(unittest.TestCase):
    """The time pw.x prints after an SCF is that of the next geometry."""

    def test_first_step_is_at_zero(self):
        steps = parse("si_md.out")["scan_steps"]
        for n, step in enumerate(steps):
            self.assertAlmostEqual(step["time_ps"], n * DT_PS, places=9)

    def test_forced_convergence_run(self):
        steps = parse("si_md_unconverged.out")["scan_steps"]
        self.assertEqual([s["time_ps"] for s in steps][:2], [0.0, DT_PS])

    def test_continued_run_keeps_its_offset(self):
        def later(match):
            return f"time      = {float(match.group(1)) + 0.05:8.4f} pico-seconds"

        text = re.sub(r"time      =\s+(\S+) pico-seconds", later, read("si_md.out"))
        steps = parse_text(text)["scan_steps"]
        for n, step in enumerate(steps):
            self.assertAlmostEqual(step["time_ps"], 0.05 + n * DT_PS, delta=1e-4)

    def test_without_the_time_step_line(self):
        # A restarted MD prints no "Time step"; the printed times give it.
        text = re.sub(r"(?m)^\s*Time step\s+=.*\n", "", read("si_md.out"))
        steps = parse_text(text)["scan_steps"]
        for n, step in enumerate(steps):
            self.assertAlmostEqual(step["time_ps"], n * DT_PS, delta=1e-4)


class TestSettingsOfTheLastSummary(unittest.TestCase):
    """vc-relax prints the summary again for its final SCF, with the new cell."""

    def test_vc_relax(self):
        rows = settings(parse("si_vcrelax.out"))
        self.assertEqual(rows["Unit-cell volume"], "259.5505 (a.u.)^3")
        self.assertEqual(rows["SCF convergence threshold"], "1.0E-10")
        self.assertEqual(rows["MPI processes"], "4")

    def test_vc_relax_stopped_before_its_final_scf(self):
        text = read("si_vcrelax.out")
        text = text[: text.index("Begin final coordinates")]
        rows = settings(parse_text(text))
        self.assertEqual(rows["Unit-cell volume"], "259.55055 (a.u.)^3")

    def test_scf_unchanged(self):
        rows = settings(parse("si_scf.out"))
        self.assertEqual(rows["Unit-cell volume"], "265.3020 (a.u.)^3")
        self.assertEqual(rows["k points"], "10")
        self.assertEqual(list(rows)[0], "MPI processes")


class TestFinalGeometryNotRepeated(unittest.TestCase):
    """A converged relax prints its last geometry again as the final block."""

    def test_relax(self):
        for name in ("n2_relax.out", "h2o_relax.out"):
            with self.subTest(name=name):
                data = parse(name)
                self.assertEqual(len(data["structures"]), len(data["scan_steps"]))
                self.assertEqual(data["coords"], data["structures"][-1]["coords"])
                self.assertEqual(data["coords"], data["scan_steps"][-1]["coords"])

    def test_vc_relax_final_scf_keeps_the_relaxed_cell(self):
        data = parse("si_vcrelax.out")
        self.assertEqual(len(data["scan_steps"]), 7)
        self.assertAlmostEqual(data["scan_steps"][-1]["volume"], 38.46142, places=3)
        self.assertEqual(data["scan_steps"][-1]["coords"], data["coords"])

    def test_md_keeps_every_geometry(self):
        data = parse("si_md.out")
        self.assertEqual(len(data["structures"]), 9)


class TestStepNamesWithoutGaps(unittest.TestCase):
    def test_scan_steps_are_numbered_in_order(self):
        # No starting positions: the first SCF has no structure to go with.
        text = re.sub(r"(?m)^.*tau\(.*\n", "", read("si_md.out"))
        steps = parse_text(text)["scan_steps"]
        self.assertEqual(len(steps), 7)
        self.assertEqual([s["step"] for s in steps], list(range(1, 8)))
        self.assertEqual(steps[0]["md_step"], 2)

    def test_scf_traces_named_in_order(self):
        text = read("n2_relax.out")
        header = "     Self-consistent Calculation\n"
        second = text.index(header, text.index(header) + 1)
        text = text[:second] + header + "\n" + text[second:]
        data = parse_text(text)
        names = [t["step"] for t in data["scf_traces"]]
        self.assertEqual(names, [f"SCF {n}" for n in range(1, len(names) + 1)])
        self.assertEqual(len(names), len(parse("n2_relax.out")["scf_traces"]))


class Folder(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.dir, True)

    def copy(self, sample, name=None):
        target = os.path.join(self.dir, name or sample)
        shutil.copy(os.path.join(POSTPROC, sample), target)
        return target


class TestNoPairingByGuess(Folder):
    """Without the inputs, a companion file is taken only when it is the only one."""

    def test_bands_output_with_two_filbands(self):
        for prefix in ("a", "b"):
            self.copy("si.bands", f"{prefix}.bands")
            self.copy("si_bandsx.out", f"{prefix}_bandsx.out")
        filband, stdout = PP.bands_companion(os.path.join(self.dir, "b_bandsx.out"))
        self.assertIsNone(filband)
        self.assertEqual(os.path.basename(stdout), "b_bandsx.out")
        _filband, stdout = PP.bands_companion(os.path.join(self.dir, "a.bands"))
        self.assertIsNone(stdout)

    def test_bands_output_with_one_filband(self):
        self.copy("si.bands", "a.bands")
        self.copy("si_bandsx.out", "a_bandsx.out")
        filband, _stdout = PP.bands_companion(os.path.join(self.dir, "a_bandsx.out"))
        self.assertEqual(os.path.basename(filband), "a.bands")
        _filband, stdout = PP.bands_companion(os.path.join(self.dir, "a.bands"))
        self.assertEqual(os.path.basename(stdout), "a_bandsx.out")

    def test_phdos_of_two(self):
        freq = self.copy("si.freq")
        self.copy("si.phdos", "a.phdos")
        self.copy("si.phdos", "b.phdos")
        self.assertIsNone(PP.phdos_beside(freq))

    def test_phdos_of_one(self):
        freq = self.copy("si.freq")
        self.copy("si.phdos", "a.phdos")
        self.assertEqual(os.path.basename(PP.phdos_beside(freq)), "a.phdos")


if __name__ == "__main__":
    unittest.main()
