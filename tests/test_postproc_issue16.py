"""
tests/test_postproc_issue16.py

Regressions for the post-processing findings of issue #16. The files are
real samples edited into the shape the QE program writes in that case
(the source line is named in each test).
"""

import importlib.util
import os
import re
import shutil
import sys
import tempfile
import types
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
PKG_DIR = os.path.join(HERE, "..", "quantum_espresso_result_analyzer")
D = os.path.join(HERE, "sample_outputs", "postproc")


def _load():
    pkg = types.ModuleType("qe_pp_issue16_pkg")
    pkg.__path__ = [PKG_DIR]
    sys.modules["qe_pp_issue16_pkg"] = pkg
    for name in ("klabels", "postproc"):
        spec = importlib.util.spec_from_file_location(
            f"qe_pp_issue16_pkg.{name}", os.path.join(PKG_DIR, f"{name}.py")
        )
        module = importlib.util.module_from_spec(spec)
        sys.modules[f"qe_pp_issue16_pkg.{name}"] = module
        spec.loader.exec_module(module)
    return sys.modules["qe_pp_issue16_pkg.postproc"]


P = _load()


def _sample(name):
    with open(os.path.join(D, name), encoding="utf-8") as f:
        return f.read()


class _Folder(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.dir)

    def write(self, name, text):
        path = os.path.join(self.dir, name)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w", encoding="utf-8") as f:
            f.write(text)
        return path


class TestTwoFermiEnergies(_Folder):
    """tot_magnetization fixed: dos.f90 writes " EFermi = ",2f8.3 (up, down)."""

    def spin_dos(self):
        rows = _sample("si.dos").splitlines()[1:]
        header = "#  E (eV)   dosup(E)     dosdw(E)   Int dos(E) EFermi =    6.570   5.900 eV"
        body = [
            f"{r.split()[0]:>8}{float(r.split()[1]):12.4E}"
            f"{float(r.split()[1]):12.4E}{float(r.split()[2]):12.4E}"
            for r in rows
        ]
        return self.write("fe.dos", "\n".join([header] + body) + "\n")

    def test_both_levels_read(self):
        data = P.read_dosx(self.spin_dos())
        self.assertEqual(data["fermi_spin"], {"up": 6.57, "down": 5.9})
        self.assertEqual(data["fermi"], 6.57)
        self.assertEqual(set(data["dos"]), {"up", "down"})

    def test_one_level_unchanged(self):
        data = P.read_dosx(os.path.join(D, "si.dos"))
        self.assertEqual(data["fermi"], 6.57)
        self.assertIsNone(data["fermi_spin"])

    def test_pw_two_levels_found(self):
        # print_ks_energies.f90: "the spin up/dw Fermi energies are",2F10.4," ev"
        self.write("fe.in", "&control\n  calculation = 'scf'\n  prefix = 'fe'\n/\n")
        out = self.write(
            "fe.out", "     the spin up/dw Fermi energies are    13.4000   12.9000 ev\n"
        )
        self.assertEqual(P.fermi_for(self.dir, "fe"), (13.4, out))
        self.assertEqual(P.spin_fermi_levels(out), {"up": 13.4, "down": 12.9})

    def test_spin_levels_of_a_dos_file(self):
        self.assertEqual(P.spin_fermi_levels(self.spin_dos()), {"up": 6.57, "down": 5.9})
        self.assertIsNone(P.spin_fermi_levels(os.path.join(D, "si.dos")))


class TestFermiOfTheSameOutdir(_Folder):
    """Two systems run with the default prefix (pwscf) into different outdirs."""

    def copy_without_prefix(self, name):
        text = _sample(name)
        return self.write(name, re.sub(r"(?m)^\s*prefix\s*=.*\n", "", text))

    def setUp(self):
        super().setUp()
        for name in os.listdir(D):
            if name.startswith("fe.pdos") or name in (
                "si.dos",
                "fe_pdos_nscf.out",
                "fe_pdos_scf.out",
            ):
                shutil.copy(os.path.join(D, name), self.dir)
        for name in ("fe_projwfc.in", "fe_pdos_nscf.in", "fe_pdos_scf.in", "si_dos.in"):
            self.copy_without_prefix(name)

    def test_fe_pdos_zeroed_at_the_fe_run(self):
        pdos = os.path.join(self.dir, "fe.pdos_tot")
        prefix, outdir = P.run_for(pdos)
        self.assertEqual(prefix, "pwscf")
        level, source = P.fermi_for(self.dir, prefix, outdir)
        self.assertEqual(os.path.basename(source), "fe_pdos_nscf.out")
        self.assertAlmostEqual(level, 13.3594)

    def test_dos_x_of_its_own_outdir_still_first(self):
        dos = os.path.join(self.dir, "si.dos")
        prefix, outdir = P.run_for(dos)
        self.assertEqual(P.fermi_for(self.dir, prefix, outdir), (6.57, dos))

    def test_prefix_alone_without_an_outdir(self):
        self.assertEqual(P.fermi_for(self.dir, "pwscf")[0], 6.57)
