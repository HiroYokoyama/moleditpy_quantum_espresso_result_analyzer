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


def _writemodes(freqs_vectors):
    """A dynmat.x ``filout`` in writemodes' format (write_eigenvectors.f90, FORMATs 9010 and 9020)."""
    lines = ["     diagonalizing the dynamical matrix ...", ""]
    lines.append(" q = " + "".join(f"{0.0:12.4f}" for _ in range(3)))
    lines.append(" " + "*" * 74)
    for i, (cm1, vector) in enumerate(freqs_vectors, 1):
        lines.append(f"     freq ({i:5d}) ={cm1 / 33.35641:15.6f} [THz] ={cm1:15.6f} [cm-1]")
        for atom in vector:
            lines.append(" (" + "".join(f"{c:10.6f} {0.0:10.6f}   " for c in atom) + ")")
    lines.append(" " + "*" * 74)
    return "\n".join(lines) + "\n"


SIC_ROWS = [0.0, 0.0, 0.0, 775.0, 775.0, 960.0]
LO = [[0.0, 0.0, 0.53], [0.0, 0.0, -0.85]]


class TestDynmatDisplacements(_Folder):
    """dynmat.f90:186-207: dynmat.x diagonalizes after ASR and LO-TO and writes filout."""

    def setUp(self):
        super().setUp()
        shutil.copy(os.path.join(D, "sic.dynG"), self.dir)
        shutil.copy(os.path.join(D, "sic_dynmat.in"), self.dir)
        text = _sample("sic_dynmat.out")
        text = text.replace(
            "A direction for q was not specified:TO-LO splitting will be absent\n", ""
        ).replace(
            "    6    775.00   23.2339   20.5537        10.4375    0.7500",
            "    6    960.00   28.7801   20.5537        10.4375    0.7500",
        )
        self.out = self.write("sic_dynmat.out", text)
        other = [[1.0, 0.0, 0.0], [1.0, 0.0, 0.0]]
        self.modes = [(cm1, other) for cm1 in SIC_ROWS[:5]] + [(960.0, LO)]

    def rows(self):
        return P.read_dynmat_out(self.out)["modes"]

    def test_lo_mode_from_filout(self):
        filout = self.write("dynmat.out", _writemodes(self.modes))
        block, source = P.dynmat_modes(self.out, self.rows())
        self.assertEqual(source, filout)
        self.assertAlmostEqual(block["modes"][5]["cm1"], 960.0)
        self.assertAlmostEqual(block["modes"][5]["vector"][1][2].real, -0.85)

    def test_filout_named_in_the_input(self):
        self.write("sic_dynmat.in", "&input\n fildyn='sic.dynG', asr='crystal', filout='sic.modes'\n/\n")
        filout = self.write("sic.modes", _writemodes(self.modes))
        self.assertEqual(P.dynmat_modes(self.out, self.rows())[1], filout)

    def test_stale_filout_not_used(self):
        stale = [(cm1, LO) for cm1 in SIC_ROWS[:5]] + [(775.0, LO)]
        self.write("dynmat.out", _writemodes(stale))
        self.assertEqual(P.dynmat_modes(self.out, self.rows()), (None, None))

    def test_filout_opened_with_its_run(self):
        filout = self.write("dynmat.out", _writemodes(self.modes))
        self.assertEqual(P.detect_kind(filout), "dyn")
        dyn, dynmat = P.dyn_companion(filout)
        self.assertEqual(os.path.basename(dyn), "sic.dynG")
        self.assertEqual(dynmat, self.out)

    def test_without_a_dynmat_input_still_matdyn_modes(self):
        os.remove(os.path.join(self.dir, "sic_dynmat.in"))
        filout = self.write("dynmat.out", _writemodes(self.modes))
        self.assertEqual(P.detect_kind(filout), "modes")


K = sys.modules["qe_pp_issue16_pkg.klabels"]


class TestPathJumpOfWeightZero(unittest.TestCase):
    """generate_k_along_lines.f90:39-46: a point of weight 0 is followed at once by the next."""

    BLOCK = [
        "5",
        "0.0 0.0 0.0 20 ! G",
        "0.5 0.0 0.5 10 ! X",
        "0.375 0.375 0.75 0 ! K",
        "0.625 0.25 0.625 20 ! U",
        "0.0 0.0 0.0 1 ! G",
    ]

    def test_count_labels_and_jump(self):
        path = K._path_from_block(self.BLOCK, 20 + 10 + 1 + 20 + 1)
        self.assertEqual(path["labels"], {0: "Γ", 20: "X", 30: "K", 31: "U", 51: "Γ"})
        self.assertEqual(path["jumps"], {30})

    def test_jump_kept_however_short_the_step(self):
        jumps = K._path_from_block(self.BLOCK, 52)["jumps"]
        kpoints = [[i * 0.01, 0.0, 0.0] for i in range(52)]
        self.assertEqual(K.long_jumps(kpoints, jumps), {30})
        self.assertEqual(K.path_jumps(kpoints, jumps), {30})


class TestLetterLabelledPath(unittest.TestCase):
    """matdyn.f90:505-535 and read_cards.f90: a point may be a label letter and its weight."""

    def test_letters_read(self):
        block = ["4", " gG 20", " X 10", " K 0", " L 1"]
        path = K._path_from_block(block, 20 + 10 + 1 + 1)
        self.assertEqual(path["labels"], {0: "Γ", 20: "X", 30: "K", 31: "L"})
        self.assertEqual(path["jumps"], {30})


class TestRepeatedRepresentation(_Folder):
    """sym_band.f90:283-291: "--> ",i3," ",a15 when a representation occurs more than once."""

    def test_count_not_read_as_a_notation(self):
        old = "     e(  2 -  4) =      6.17756  eV     3   --> T_2g G_25' G_5+"
        text = _sample("si_bandsx.out")
        self.assertIn(old, text)
        new = (
            "     e(  2 -  5) =      6.17756  eV     4   -->   2 E_g  G_12  G_3+\n"
            "     e(  2 -  5) =      6.17756  eV     4   --> A_1g G_1   G_1+"
        )
        path = self.write("si_bandsx.out", text.replace(old, new))
        levels = P.read_bands_symmetry(path)[0]["levels"]
        self.assertEqual(levels[1][3], ["2×E_g", "2×G_12", "2×G_3+"])
        self.assertEqual(levels[2][3], ["A_1g", "G_1", "G_1+"])


class TestSigmaFiles(_Folder):
    """bands.f90:196-203: lsigma writes <filband>.1-.4 in the &plot layout, with spin values."""

    def test_not_listed_as_bands(self):
        bands = _sample("si.bands")
        self.write("si.bands", bands)
        sigma = self.write("si.bands.3", re.sub(r"-?\d+\.\d+", "0.5000", bands))
        self.assertIsNone(P.detect_kind(sigma))
        self.assertEqual(
            [os.path.basename(p) for _kind, p in P.find_files(self.dir)], ["si.bands"]
        )

    def test_a_filband_named_like_one_alone(self):
        path = self.write("run.1", _sample("si.bands"))
        self.assertEqual(P.detect_kind(path), "filband")
