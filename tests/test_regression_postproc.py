"""Regressions in the post-processing readers (postproc.py) and the phonon window."""

import importlib.util
import os
import re
import shutil
import sys
import tempfile
import types
import unittest
from unittest.mock import MagicMock

HERE = os.path.dirname(os.path.abspath(__file__))
PKG_DIR = os.path.join(HERE, "..", "quantum_espresso_result_analyzer")
D = os.path.join(HERE, "sample_outputs", "postproc")


def _load():
    pkg = types.ModuleType("qe_pp_reg_pkg")
    pkg.__path__ = [PKG_DIR]
    sys.modules["qe_pp_reg_pkg"] = pkg
    for name in ("klabels", "postproc"):
        spec = importlib.util.spec_from_file_location(
            f"qe_pp_reg_pkg.{name}", os.path.join(PKG_DIR, f"{name}.py")
        )
        module = importlib.util.module_from_spec(spec)
        sys.modules[f"qe_pp_reg_pkg.{name}"] = module
        spec.loader.exec_module(module)
    return sys.modules["qe_pp_reg_pkg.postproc"]


P = _load()
qpath_labels = P._qpath_labels  # pylint: disable=protected-access


def trapezoid(ys, xs):
    return sum(
        (xs[i + 1] - xs[i]) * (ys[i] + ys[i + 1]) / 2 for i in range(len(xs) - 1)
    )


class Folder(unittest.TestCase):
    """Each test gets an empty folder to write its files in."""

    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.dir, True)

    def write(self, name, text):
        path = os.path.join(self.dir, name)
        with open(path, "w", encoding="utf-8") as f:
            f.write(text)
        return path

    def copy(self, sample, name=None):
        target = os.path.join(self.dir, name or sample)
        shutil.copy(os.path.join(D, sample), target)
        return target


FREQ_LOW = (
    " &plot nbnd=   3, nks=     2 /\n"
    "            0.000000  0.000000  0.000000\n"
    "    0.0000    0.0000    0.0000\n"
    "            0.500000  0.000000  0.000000\n"
    "   45.1000   45.1000   72.3000\n"
)


class TestNoncollinearPDOS(Folder):
    """1: pdosup / pdosdw of a noncollinear run without SOC are not spin channels."""

    def test_single_channel(self):
        tot = self.write(
            "fe.pdos_tot",
            "# E (eV)  dos(E)    pdosup(E)   pdosdw(E)\n"
            "   1.000  0.300E+01  0.200E+01  0.900E+00\n"
            "   1.100  0.400E+01  0.250E+01  0.140E+01\n",
        )
        self.write(
            "fe.pdos_atm#1(Fe)_wfc#1(s)",
            "# E (eV) ldos(E)   pdos1up(E) pdos1dw(E)\n"
            "   1.000  0.500E+00  0.300E+00  0.200E+00\n"
            "   1.100  0.600E+00  0.400E+00  0.200E+00\n",
        )
        pdos = P.read_pdos(tot)
        self.assertFalse(pdos["spin"])
        self.assertEqual(pdos["total"], {"none": [3.0, 4.0]})
        self.assertEqual(list(pdos["sum"]), ["none"])
        for got, want in zip(pdos["sum"]["none"], [2.9, 3.9]):
            self.assertAlmostEqual(got, want)
        self.assertEqual(pdos["projections"][0]["none"], [0.5, 0.6])
        self.assertEqual(P.group_pdos(pdos, "element")["Fe"], {"none": [0.5, 0.6]})

    def test_collinear_spin_still_two_channels(self):
        pdos = P.read_pdos(os.path.join(D, "fe.pdos_tot"))
        self.assertTrue(pdos["spin"])
        self.assertEqual(set(pdos["total"]), {"up", "down"})

    def test_dosx_spin_by_column_name(self):
        spin = self.write(
            "fe.dos",
            "#  E (eV)   dosup(E)   dosdw(E)  Int dos(E) EFermi =   12.000 eV\n"
            "  1.0  0.1  0.2  0.3\n",
        )
        self.assertEqual(P.read_dosx(spin)["dos"], {"up": [0.1], "down": [0.2]})
        self.assertEqual(P.read_dosx(spin)["integrated"], [0.3])
        single = P.read_dosx(os.path.join(D, "si.dos"))
        self.assertEqual(list(single["dos"]), ["none"])


class TestKResolvedPDOS(Folder):
    """2: the first column of a kresolveddos file is ik, never the energy."""

    def test_refused_clearly(self):
        tot = self.write(
            "si.pdos_tot",
            "# ik    E (eV)  dos(E)    pdos(E)\n"
            "    1   -5.886  0.000E+00  0.000E+00\n"
            "    1   -5.866  0.158E-02  0.157E-02\n\n"
            "    2   -5.886  0.100E-02  0.090E-02\n"
            "    2   -5.866  0.200E-02  0.190E-02\n",
        )
        with self.assertRaises(ValueError) as caught:
            P.read_pdos(tot)
        self.assertIn("kresolveddos", str(caught.exception))


class TestPhononOrBands(Folder):
    """3: a matdyn flfrq file is told from a bands.x filband by the inputs."""

    def test_matdyn_input_names_a_band_file_with_low_frequencies(self):
        path = self.write("pb_band.disp", FREQ_LOW)
        self.write(
            "pb_matdyn.in",
            "&input\n  flfrc = 'pb.fc', flfrq = 'pb_band.disp'\n/\n",
        )
        self.assertEqual(P.detect_kind(path), "freq")

    def test_default_flfrq(self):
        path = self.write("matdyn.freq", FREQ_LOW)
        self.write("matdyn.in", "&input\n  flfrc = 'pb.fc'\n/\n")
        self.assertEqual(P.detect_kind(path), "freq")

    def test_bands_input_names_the_file(self):
        path = self.write("si_freq.dat", FREQ_LOW.replace("72.3000", "520.300"))
        self.write("si_bandsx.in", "&bands\n  filband = 'si_freq.dat'\n/\n")
        self.assertEqual(P.detect_kind(path), "filband")

    def test_band_in_name_does_not_override_phonon_values(self):
        path = self.write("si_phonon_bands.dat", FREQ_LOW.replace("72.3000", "520.300"))
        self.assertEqual(P.detect_kind(path), "freq")

    def test_q2r_input_is_not_a_matdyn_input(self):
        path = self.write("x_band.dat", FREQ_LOW)
        self.write("q2r.in", "&input\n  fildyn = 'x.dyn', flfrc = 'x.fc'\n/\n")
        self.assertEqual(P.detect_kind(path), "filband")


class TestPhononDOSUnits(unittest.TestCase):
    """4: the phonon DOS is a density, rescaled with the frequency axis."""

    def test_integral_is_unit_independent(self):
        data = P.read_phdos(os.path.join(D, "si.phdos"))
        reference = trapezoid(data["dos"], data["frequencies"])
        self.assertAlmostEqual(reference, 6.0, delta=0.05)  # 3 nat, nat = 2
        for unit in ("cm-1", "THz", "meV"):
            with self.subTest(unit=unit):
                fs = [P.convert_frequency(v, unit) for v in data["frequencies"]]
                dos = [P.convert_phonon_dos(v, unit) for v in data["dos"]]
                self.assertAlmostEqual(trapezoid(dos, fs), reference, places=6)

    def test_window_exports_rescaled_dos_with_its_unit(self):
        try:
            sys.path.insert(0, HERE)
            import gui_harness  # pylint: disable=import-outside-toplevel

            W = gui_harness.load_isolated("postproc_windows")
        except ImportError as e:
            self.skipTest(f"window module not loadable: {e}")
        finally:
            sys.path.remove(HERE)
        data = P.read_phdos(os.path.join(D, "si.phdos"))
        for unit in ("THz", "meV"):
            with self.subTest(unit=unit):
                dialog = object.__new__(W.PhononDialog)
                dialog.freq = None
                dialog.phdos = data
                dialog.combo_unit = MagicMock(currentData=MagicMock(return_value=unit))
                dialog.chk_dos = MagicMock(isChecked=MagicMock(return_value=True))
                dialog.chk_partial = MagicMock(isChecked=MagicMock(return_value=True))
                dialog.figure = MagicMock()
                dialog.canvas = MagicMock()
                dialog.update_plot()
                headers, columns = dialog.table
                self.assertEqual(
                    headers[:2],
                    [f"DOS frequency ({unit})", f"Phonon DOS (states/{unit})"],
                )
                self.assertIn(f"Phonon DOS atom 1 (states/{unit})", headers)
                self.assertAlmostEqual(
                    trapezoid(columns[1], columns[0]), 6.0, delta=0.05
                )


class TestCompanions(Folder):
    """5: the bands.x and matdyn DOS files of the same run, not the first found."""

    def _two_bands_runs(self):
        for prefix in ("a", "b"):
            self.copy("si.bands", f"{prefix}.bands")
            self.copy("si.bands.rap", f"{prefix}.bands.rap")
            self.copy("si_bandsx.out", f"{prefix}_bandsx.out")
            self.write(
                f"{prefix}_bandsx.in",
                f"&bands\n  prefix = 'si'\n  filband = '{prefix}.bands'\n/\n",
            )

    def test_bands_from_the_output(self):
        self._two_bands_runs()
        filband, stdout = P.bands_companion(os.path.join(self.dir, "b_bandsx.out"))
        self.assertEqual(os.path.basename(filband), "b.bands")
        self.assertEqual(os.path.basename(stdout), "b_bandsx.out")

    def test_output_from_the_bands(self):
        self._two_bands_runs()
        filband, stdout = P.bands_companion(os.path.join(self.dir, "b.bands"))
        self.assertEqual(os.path.basename(filband), "b.bands")
        self.assertEqual(os.path.basename(stdout), "b_bandsx.out")
        _filband, stdout = P.bands_companion(os.path.join(self.dir, "a.bands"))
        self.assertEqual(os.path.basename(stdout), "a_bandsx.out")

    def test_bands_input_and_output_of_other_extensions(self):
        self.copy("si.bands")
        out = self.copy("si_bandsx.out", "si_bandsx.log")
        self.write("si_bandsx.inp", "&bands\n  filband = 'si.bands'\n/\n")
        for path in (out, os.path.join(self.dir, "si.bands")):
            filband, stdout = P.bands_companion(path)
            self.assertEqual(os.path.basename(filband or ""), "si.bands")
            self.assertEqual(os.path.basename(stdout or ""), "si_bandsx.log")

    def test_phdos_of_the_same_force_constants(self):
        freq = self.copy("si.freq")
        self.copy("si_matdyn.in")
        self.copy("si_matdyn_dos.in")
        self.copy("si.phdos")
        self.copy("si.phdos", "aaa_other.phdos")
        self.write(
            "aaa_other_dos.in",
            "&input\n  flfrc = 'other.fc', dos = .true., fldos = 'aaa_other.phdos'\n/\n",
        )
        self.assertEqual(os.path.basename(P.phdos_beside(freq)), "si.phdos")

    def test_phdos_default_fldos(self):
        freq = self.copy("si.freq")
        self.copy("si_matdyn.in")
        self.copy("si.phdos", "aaa.phdos")
        self.copy("si.phdos", "matdyn.dos")
        self.write("dos.in", "&input\n  flfrc = 'si444.fc', dos = .true.\n/\n")
        self.assertEqual(os.path.basename(P.phdos_beside(freq)), "matdyn.dos")


class TestTouchingFrequencies(Folder):
    """6: 6f10.4 frequencies below -1000 cm^-1 touch their neighbour."""

    def test_read(self):
        path = self.write(
            "x.freq",
            " &plot nbnd=   6, nks=     2 /\n"
            "            0.000000  0.000000  0.000000\n"
            "-1203.4567-1203.4567 -512.0000  100.0000  200.0000  300.0000\n"
            "            0.500000  0.000000  0.000000\n"
            "-1100.0000-1100.0000 -400.0000  110.0000  210.0000  310.0000\n",
        )
        freq = P.read_freq(path)
        self.assertEqual(
            freq["frequencies"][0],
            [-1203.4567, -1203.4567, -512.0, 100.0, 200.0, 300.0],
        )
        self.assertEqual(freq["qpoints"][1], [0.5, 0.0, 0.0])
        self.assertEqual(P.detect_kind(path), "freq")


class TestInputs(Folder):
    """7: matdyn and pw.x defaults, and a namelist closed on its last line."""

    def test_matdyn_default_flfrq(self):
        freq = self.copy("si.freq", "matdyn.freq")
        self.copy("si444.fc")
        with open(os.path.join(D, "si_matdyn.in"), encoding="utf-8") as f:
            text = f.read().replace("  flfrq = 'si.freq'\n", "")
        self.write("m.in", text)
        self.assertEqual(os.path.basename(P.matdyn_input_for(freq)[0]), "m.in")
        self.assertEqual(
            P.matdyn_labels(freq, 91), {0: "Γ", 30: "X", 45: "W", 60: "L", 90: "Γ"}
        )
        self.assertEqual(P.matdyn_lattice(freq)[0], 2)

    def test_namelist_end_on_the_last_setting(self):
        text = (
            "&input\n flfrc='./fc/si444.fc', flfrq='si.freq', q_in_band_form=.true. /\n"
            " 2\n 0 0 0 10 ! G\n 1 0 0 1 ! X\n"
        )
        self.assertEqual(qpath_labels(text, 11), {0: "Γ", 10: "X"})
        own_line = text.replace(" /\n", "\n/\n")
        self.assertEqual(qpath_labels(own_line, 11), {0: "Γ", 10: "X"})

    def test_prefix_defaults_to_pwscf(self):
        dos = self.write(
            "x.dos",
            "#  E (eV)   dos(E)     Int dos(E) EFermi =    7.250 eV\n  1.0  0.1  0.2\n",
        )
        self.write("x_dos.in", "&dos\n  fildos = 'x.dos'\n/\n")
        self.assertEqual(P.prefix_for(dos), "pwscf")
        self.assertEqual(P.fermi_for(self.dir, "pwscf"), (7.25, dos))

    def test_fermi_from_pw_without_prefix(self):
        self.write(
            "scf.in", "&control\n  calculation = 'scf'\n/\n&system\n  ibrav = 2\n/\n"
        )
        out = self.write("scf.out", "     the Fermi energy is     6.5000 ev\n")
        self.assertEqual(P.fermi_for(self.dir, "pwscf"), (6.5, out))

    def test_commented_out_settings_are_ignored(self):
        """A setting after ``!`` is not one; a ``!`` in quotes is no comment."""
        self.write(
            "b.in",
            "&bands\n ! prefix='old', filband='si.bands'\n prefix='a!b' ! don't\n"
            " filband='si.bands'\n !spin_component = 1\n spin_component = 2\n/\n",
        )
        filband = self.copy("si.bands")
        self.assertEqual(P.prefix_for(filband), "a!b")
        self.assertEqual(P.bands_spin(filband), "down")
        cube = self.write("rho.cube", "")
        self.write(
            "pp.in",
            "&inputpp\n ! plot_num = 11\n plot_num = 0\n/\n&plot\n fileout='rho.cube'\n/\n",
        )
        self.assertEqual(P.volumetric.pp_source(cube)["plot_num"], 0)


class RunOfAPostProcessingFile(Folder):
    def test_the_scf_level_comes_before_a_relaxations(self):
        with open(self.copy("fe_pdos_scf.in"), encoding="utf-8") as f:
            pw_input = f.read()
        with open(self.copy("fe_pdos_scf.out"), encoding="utf-8") as f:
            output = f.read()
        self.assertIn("'scf'", pw_input)
        self.write("fe_1relax.in", pw_input.replace("'scf'", "'vc-relax'"))
        self.write(
            "fe_1relax.out",
            re.sub(r"(the Fermi energy is\s+)\S+", r"\g<1>17.0000", output),
        )
        prefix = P.prefix_for(self.copy("fe_projwfc.in"))
        level, source = P.fermi_for(self.dir, prefix)
        self.assertEqual((level, os.path.basename(source)), (13.3699, "fe_pdos_scf.out"))
        # With nothing else, the relaxation's own level.
        os.remove(source)
        self.assertEqual(P.fermi_for(self.dir, prefix)[0], 17.0)

    def test_the_lattice_is_that_of_the_files_own_run(self):
        ibrav, axes = P.pw_lattice(os.path.join(D, "si_fatbands.out"))
        self.assertEqual(ibrav, 2)
        self.assertEqual(axes, [[-0.5, 0.0, 0.5], [0.0, 0.5, 0.5], [-0.5, 0.5, 0.0]])
        self.assertEqual(P.pw_lattice(os.path.join(D, "si.bands"))[0], 2)

    def test_no_run_gives_no_lattice(self):
        self.copy("si_fatbands.in")
        self.assertEqual(P.pw_lattice(self.copy("si_fatbands.out")), (None, None))


class DynmatCorrections(Folder):
    BLANK = os.path.join(D, "..", "postproc_dynmat_blank", "sic_dynmat_blank.out")

    def test_no_direction_for_q(self):
        self.assertEqual(
            P.dynmat_corrections(self.BLANK, True),
            "acoustic sum rule applied, no LO-TO term",
        )

    def test_no_sum_rule(self):
        with open(self.BLANK, encoding="utf-8") as f:
            lines = [l for l in f if "Acoustic Sum Rule" not in l]
        path = self.write("dynmat.out", "".join(lines))
        self.assertIn("sum rule not applied", P.dynmat_corrections(path, True))

    def test_both(self):
        path = os.path.join(D, "..", "postproc_dynmat", "sic_dynmat_lo.out")
        self.assertEqual(
            P.dynmat_corrections(path, True),
            "acoustic sum rule applied, LO-TO term applied",
        )
        self.assertNotIn("LO-TO", P.dynmat_corrections(path, False))



if __name__ == "__main__":
    unittest.main()
