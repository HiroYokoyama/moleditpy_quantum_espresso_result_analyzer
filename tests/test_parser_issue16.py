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
