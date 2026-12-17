"""
tests/test_cli.py

Covers quantum_espresso_result_analyzer/cli.py:
``moleditpy -r quantum_espresso_result_analyzer parse`` and ``xyz``.
"""

import contextlib
import io
import json
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness

M = gui_harness.load_isolated("cli")

SAMPLES = os.path.join(os.path.dirname(__file__), "sample_outputs")


def _run(*argv):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        try:
            code = M.main(list(argv))
        except SystemExit as exc:
            code = exc.code
    return code, out.getvalue(), err.getvalue()


def _sample(name):
    return os.path.join(SAMPLES, name)


class TestParseSummary(unittest.TestCase):
    def test_scf_summary(self):
        code, out, err = _run("parse", _sample("si_scf.out"))
        self.assertEqual(code, 0, err)
        self.assertIn("Program:     PWSCF", out)
        self.assertIn("Status:      Terminated normally", out)
        self.assertIn("Structure:   Si2, 2 atoms", out)
        self.assertIn("Cell:", out)
        self.assertIn("Energy:", out)
        self.assertIn("Sections:", out)

    def test_vcrelax_summary_shows_steps_and_convergence(self):
        code, out, err = _run("parse", _sample("si_vcrelax.out"))
        self.assertEqual(code, 0, err)
        self.assertIn("Calculation: vc-relax", out)
        self.assertIn("Steps:", out)
        self.assertIn("(converged)", out)

    def test_spin_polarized_metal_summary(self):
        code, out, err = _run("parse", _sample("fe_scf.out"))
        self.assertEqual(code, 0, err)
        self.assertIn("Fermi:", out)
        self.assertIn("Magnetization:", out)

    def test_error_output_reports_error_status(self):
        code, out, err = _run("parse", _sample("si_error.out"))
        self.assertEqual(code, 0, err)
        self.assertIn("Status:", out)
        self.assertIn("Error", out)


class TestParseJson(unittest.TestCase):
    def test_json_full_and_filtered_sections(self):
        code, out, err = _run("parse", _sample("si_scf.out"), "--json")
        self.assertEqual(code, 0, err)
        payload = json.loads(out)
        self.assertEqual(payload["atoms"], ["Si", "Si"])
        self.assertIsNotNone(payload["final_energy_ry"])

        code, out, err = _run(
            "parse",
            _sample("si_scf.out"),
            "--json",
            "-s",
            "atoms",
            "-s",
            "final_energy_ry",
        )
        self.assertEqual(code, 0, err)
        filtered = json.loads(out)
        self.assertEqual(set(filtered), {"atoms", "final_energy_ry"})

    def test_write_to_output_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            dest = os.path.join(tmp, "si.json")
            code, out, err = _run(
                "parse", _sample("si_scf.out"), "--json", "-s", "atoms", "-o", dest
            )
            self.assertEqual(code, 0, err)
            self.assertEqual(out, "")
            with open(dest, encoding="utf-8") as handle:
                self.assertEqual(json.load(handle), {"atoms": ["Si", "Si"]})

    def test_section_without_json_exits_2(self):
        code, _, err = _run("parse", _sample("si_scf.out"), "-s", "atoms")
        self.assertEqual(code, 2)
        self.assertIn("--section needs --json", err)

    def test_unknown_section_exits_2(self):
        code, _, err = _run("parse", _sample("si_scf.out"), "--json", "-s", "nope")
        self.assertEqual(code, 2)
        self.assertIn("no section nope", err)


class TestXyz(unittest.TestCase):
    def test_single_frame_xyz(self):
        code, out, err = _run("xyz", _sample("si_scf.out"))
        self.assertEqual(code, 0, err)
        lines = out.strip().splitlines()
        self.assertEqual(lines[0], "2")
        self.assertIn("si_scf.out", lines[1])
        self.assertIn("Ry", lines[1])
        self.assertEqual(len(lines), 4)
        self.assertTrue(lines[2].startswith("Si"))

    def test_multi_frame_xyz_all_steps(self):
        code, out, err = _run("xyz", _sample("si_vcrelax.out"), "--all")
        self.assertEqual(code, 0, err)
        lines = out.strip().splitlines()
        # 2 atoms -> 4 lines per frame, multiple relaxation steps
        self.assertEqual(len(lines) % 4, 0)
        self.assertGreater(len(lines) // 4, 1)

    def test_xyz_write_to_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            dest = os.path.join(tmp, "si.xyz")
            code, out, err = _run("xyz", _sample("si_scf.out"), "-o", dest)
            self.assertEqual(code, 0, err)
            self.assertEqual(out, "")
            with open(dest, encoding="utf-8") as handle:
                self.assertTrue(handle.read().startswith("2\n"))


class TestErrors(unittest.TestCase):
    def test_non_qe_file_exits_1(self):
        with tempfile.NamedTemporaryFile(
            "w", suffix=".out", delete=False, encoding="utf-8"
        ) as handle:
            handle.write("Just some plain text, not QE.\n")
            path = handle.name
        try:
            code, _, err = _run("parse", path)
            self.assertEqual(code, 1)
            self.assertIn("does not look like Quantum ESPRESSO output", err)
        finally:
            os.remove(path)

    def test_missing_file_exits_1(self):
        code, _, err = _run("parse", os.path.join(SAMPLES, "does_not_exist.out"))
        self.assertEqual(code, 1)
        self.assertIn("cannot read", err)

    def test_no_subcommand_exits_2(self):
        code, out, _ = _run()
        self.assertEqual(code, 2)
        self.assertIn("usage:", out.lower())


if __name__ == "__main__":
    unittest.main()


class TestOtherProgramsDeclined(unittest.TestCase):
    """ph.x and dos.x print no PWSCF banner; ph.x repeats pw.x's summary."""

    def test_ph_and_dos_outputs_rejected(self):
        for name in ("postproc/sic_ph.out", "postproc/si_ph.out", "postproc/si_dos.out"):
            with self.subTest(name=name):
                code, out, err = _run("parse", _sample(name))
                self.assertEqual(code, 1)
                self.assertEqual(out, "")
                self.assertIn("does not look like", err)

    def test_pw_output_still_read(self):
        code, _out, _err = _run("parse", _sample("postproc/sic_scf.out"))
        self.assertEqual(code, 0)
