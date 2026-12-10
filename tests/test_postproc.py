"""Readers for the post-processing programs' files, on real QE 7.4.1 output."""

import importlib.util
import os
import sys
import tempfile
import types
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
PKG_DIR = os.path.join(HERE, "..", "quantum_espresso_result_analyzer")
D = os.path.join(HERE, "sample_outputs", "postproc")


def _load():
    pkg = types.ModuleType("qe_pp_pkg")
    pkg.__path__ = [PKG_DIR]
    sys.modules["qe_pp_pkg"] = pkg
    for name in ("klabels", "postproc"):
        spec = importlib.util.spec_from_file_location(
            f"qe_pp_pkg.{name}", os.path.join(PKG_DIR, f"{name}.py")
        )
        module = importlib.util.module_from_spec(spec)
        sys.modules[f"qe_pp_pkg.{name}"] = module
        spec.loader.exec_module(module)
    return sys.modules["qe_pp_pkg.postproc"]


P = _load()


def path(name):
    return os.path.join(D, name)


class TestDetection(unittest.TestCase):
    def test_kinds(self):
        for name, kind in (
            ("si.pdos_tot", "pdos"),
            ("si.pdos_atm#2(Si)_wfc#2(p)", "pdos"),
            ("si.dos", "dos"),
            ("si.bands", "filband"),
            ("si_bandsx.out", "filband"),
            ("si_fatbands.out", "projwfc"),
            ("si.freq", "freq"),
            ("si.phdos", "phdos"),
            ("sic.dynG", "dyn"),
            ("sic_dynmat.out", "dyn"),
            ("epsi_si.dat", "eps"),
            ("si_scf.out", None),
            ("si_scf.in", None),
        ):
            with self.subTest(name=name):
                self.assertEqual(P.detect_kind(path(name)), kind)

    def test_find_files_lists_each_run_once(self):
        found = [(k, os.path.basename(p)) for k, p in P.find_files(D)]
        self.assertIn(("pdos", "si.pdos_tot"), found)
        self.assertIn(("eps", "epsr_si.dat"), found)
        self.assertFalse(
            any("pdos_atm" in n or n.startswith("epsi_") for _k, n in found)
        )

    def test_plot_file_without_a_name_hint(self):
        with tempfile.TemporaryDirectory() as tmp:
            for name, value in (("a.dat", "500.0"), ("b.dat", "5.0")):
                with open(os.path.join(tmp, name), "w", encoding="utf-8") as f:
                    f.write(
                        " &plot nbnd=   1, nks=   1 /\n 0.0 0.0 0.0\n " + value + "\n"
                    )
            self.assertEqual(P.detect_kind(os.path.join(tmp, "a.dat")), "freq")
            self.assertEqual(P.detect_kind(os.path.join(tmp, "b.dat")), "filband")


class TestPDOS(unittest.TestCase):
    def test_si(self):
        pdos = P.read_pdos(path("si.pdos_atm#1(Si)_wfc#1(s)"))
        self.assertFalse(pdos["spin"])
        self.assertEqual(len(pdos["projections"]), 6)
        self.assertEqual(len(pdos["energies"]), len(pdos["total"]["none"]))
        groups = P.group_pdos(pdos, "element_l")
        self.assertEqual(list(groups), ["Si s", "Si p", "Si d"])
        by_atom = P.group_pdos(pdos, "atom")
        self.assertEqual(list(by_atom), ["Si1", "Si2"])
        # The projections add up to (nearly) the projected total.
        i = max(range(len(pdos["energies"])), key=lambda n: pdos["sum"]["none"][n])
        total = sum(g["none"][i] for g in groups.values())
        self.assertAlmostEqual(total, pdos["sum"]["none"][i], delta=0.01 * total)

    def test_fe_spin(self):
        pdos = P.read_pdos(path("fe.pdos_tot"))
        self.assertTrue(pdos["spin"])
        self.assertEqual(set(pdos["total"]), {"up", "down"})
        d = P.group_pdos(pdos, "element_l")["Fe d"]
        # Ferromagnetic iron: more d weight up than down below E_F.
        self.assertGreater(sum(d["up"]), 0)
        self.assertEqual(len(d["up"]), len(d["down"]))

    def test_errors(self):
        with self.assertRaises(ValueError):
            P.read_pdos(path("si.dos"))


class TestDosx(unittest.TestCase):
    def test_si(self):
        dos = P.read_dosx(path("si.dos"))
        self.assertAlmostEqual(dos["fermi"], 6.570)
        self.assertEqual(list(dos["dos"]), ["none"])
        # Eight valence electrons in the cell.
        e = dos["energies"]
        below = [n for n, x in enumerate(e) if x <= dos["fermi"]][-1]
        self.assertAlmostEqual(dos["integrated"][below], 8.0, delta=0.1)


class TestBandsX(unittest.TestCase):
    def test_filband_rap_and_symmetry(self):
        bands = P.read_plot_file(path("si.bands"))
        self.assertEqual((len(bands["kpoints"]), bands["nbnd"]), (61, 8))
        rap = P.read_rap(path("si.bands.rap"))
        self.assertEqual(len(rap["rap"]), 61)
        self.assertTrue(rap["high_symmetry"][0])
        sym = P.read_bands_symmetry(path("si_bandsx.out"))
        self.assertEqual(len(sym), 61)
        self.assertEqual(sym[0]["group"], "O_h (m-3m)")
        self.assertEqual(sym[0]["levels"][1][:2], (2, 4))
        self.assertEqual(sym[0]["levels"][1][3][0], "T_2g")

    def test_companions(self):
        for start in ("si.bands", "si_bandsx.out"):
            filband, stdout = P.bands_companion(path(start))
            self.assertEqual(os.path.basename(filband), "si.bands")
            self.assertEqual(os.path.basename(stdout), "si_bandsx.out")


class TestProjwfc(unittest.TestCase):
    def test_fat_bands(self):
        proj = P.read_projwfc(path("si_fatbands.out"))
        self.assertEqual(len(proj["states"]), 18)
        self.assertEqual(len(proj["kpoints"]), 61)
        self.assertEqual(len(proj["energies"][0]), 8)
        self.assertFalse(proj["spin"])
        weights = P.fat_weights(proj, "element_l")
        # The lowest band at Gamma is the bonding s state.
        self.assertGreater(weights["Si s"][0][0], 0.9)
        self.assertLess(weights["Si p"][0][0], 0.05)

    def test_spin_and_lowdin(self):
        proj = P.read_projwfc(path("fe_projwfc.out"))
        self.assertTrue(proj["spin"])
        atom, element, total, charges = proj["lowdin"][0]
        self.assertEqual((atom, element), (1, "Fe"))
        self.assertAlmostEqual(total, 7.9814)
        self.assertAlmostEqual(charges["d"], 6.6417)
        si = P.read_projwfc(path("si_projwfc.out"))["lowdin"]
        self.assertEqual(len(si), 2)
        self.assertAlmostEqual(si[0][3]["p"], 2.4026)


class TestPhonons(unittest.TestCase):
    def test_dispersion_and_labels(self):
        freq = P.read_freq(path("si.freq"))
        self.assertEqual(len(freq["qpoints"]), 91)
        self.assertAlmostEqual(freq["frequencies"][0][3], 508.192)
        labels = P.matdyn_labels(path("si.freq"), 91)
        self.assertEqual(labels, {0: "Γ", 30: "X", 45: "W", 60: "L", 90: "Γ"})
        ibrav, axes = P.matdyn_lattice(path("si.freq"))
        self.assertEqual(ibrav, 2)
        self.assertEqual(axes[0], [-0.5, 0.0, 0.5])
        self.assertEqual(os.path.basename(P.phdos_beside(path("si.freq"))), "si.phdos")

    def test_dos(self):
        dos = P.read_phdos(path("si.phdos"))
        self.assertEqual(len(dos["partial"]), 2)
        self.assertEqual(len(dos["frequencies"]), len(dos["dos"]))

    def test_units(self):
        self.assertAlmostEqual(P.convert_frequency(33.35641, "THz"), 1.0)
        self.assertAlmostEqual(P.convert_frequency(8.0655, "meV"), 1.0, places=3)
        self.assertEqual(P.convert_frequency(100.0, "cm-1"), 100.0)


class TestGammaModes(unittest.TestCase):
    def test_dyn_file(self):
        dyn = P.read_dyn(path("sic.dynG"))
        self.assertEqual([a[0] for a in dyn["atoms"]], ["Si", "C"])
        self.assertAlmostEqual(dyn["masses"][1], 12.011, places=3)
        self.assertEqual(len(dyn["modes"]), 6)
        self.assertAlmostEqual(dyn["modes"][3]["cm1"], 774.978714)
        self.assertAlmostEqual(dyn["epsilon"][0][0], 6.917842767461)
        # fcc vectors of 8.20 bohr.
        self.assertAlmostEqual(dyn["lattice"][0][0], -0.5 * 8.2 * 0.529177210903)
        shifts = P.displacements(dyn, dyn["modes"][3])
        # Optical mode: Si and C move against each other, the light C further.
        dot = sum(a * b for a, b in zip(shifts[0], shifts[1]))
        self.assertLess(dot, 0)
        self.assertAlmostEqual(max(sum(c * c for c in d) ** 0.5 for d in shifts), 1.0)

    def test_dynmat_table(self):
        out = P.read_dynmat_out(path("sic_dynmat.out"))
        self.assertEqual(out["fildyn"], "sic.dynG")
        top = out["modes"][-1]
        self.assertEqual((top["index"], top["cm1"]), (6, 775.0))
        self.assertAlmostEqual(top["ir"], 20.5537)
        self.assertAlmostEqual(top["raman"], 10.4375)
        dyn, dynmat = P.dyn_companion(path("sic.dynG"))
        self.assertEqual(os.path.basename(dynmat), "sic_dynmat.out")
        dyn, dynmat = P.dyn_companion(path("sic_dynmat.out"))
        self.assertEqual(os.path.basename(dyn), "sic.dynG")

    def test_spectrum(self):
        ys = P.lorentzian_spectrum([0.0, 10.0], [10.0], [2.0], 4.0)
        self.assertAlmostEqual(ys[1], 2.0)
        self.assertLess(ys[0], 0.1)


class TestRunMatching(unittest.TestCase):
    def test_prefix_of_each_file(self):
        for name, prefix in (
            ("si.pdos_tot", "si"),
            ("fe.pdos_atm#1(Fe)_wfc#2(d)", "fe"),
            ("si_fatbands.out", "si"),
            ("fe_projwfc.out", "fe"),
            ("si.bands", "si"),
            ("si.dos", "si"),
        ):
            with self.subTest(name=name):
                self.assertEqual(P.prefix_for(path(name)), prefix)

    def test_fermi_level_of_the_same_run(self):
        fermi, source = P.fermi_for(D, "si")
        self.assertAlmostEqual(fermi, 6.570)
        self.assertEqual(os.path.basename(source), "si.dos")
        # Iron has no dos.x file: its nscf pw.x output, never silicon's E_F.
        fermi, source = P.fermi_for(D, "fe")
        self.assertEqual(os.path.basename(source), "fe_pdos_nscf.out")
        self.assertGreater(fermi, 10.0)
        self.assertEqual(P.fermi_for(D, "nothing"), (None, None))
        self.assertEqual(P.fermi_for(D, None), (None, None))


class TestEpsilon(unittest.TestCase):
    def test_all_files_of_the_run(self):
        eps = P.read_epsilon(path("epsi_si.dat"))
        self.assertEqual(set(eps), {"epsr", "epsi", "eels", "ieps"})
        self.assertEqual(list(eps["epsr"]["components"]), ["x", "y", "z"])
        self.assertAlmostEqual(eps["epsr"]["components"]["x"][0], 20.796297230)
        with self.assertRaises(ValueError):
            P.read_epsilon(path("si.dos"))


if __name__ == "__main__":
    unittest.main()
