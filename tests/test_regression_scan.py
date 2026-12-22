"""
tests/test_regression_scan.py

The findings of the 2026-12-22 scan of the whole plugin, most on real
Quantum ESPRESSO 7.4.1 output: the ID in each docstring is the one in the issue.
"""

import math
import os
import shutil
import sys
import tempfile
import unittest
from unittest.mock import MagicMock, patch

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
from _parser_loader import load_standalone_parser

P = load_standalone_parser("qe_scan_parser")
GAP = gui_harness.load_isolated("bandgap")
MASS = gui_harness.load_isolated("effective_mass")
BANDS = gui_harness.load_isolated("bands_analysis")
PP = gui_harness.load_isolated("postproc")
PW = gui_harness.load_isolated("postproc_windows")
VOL = gui_harness.load_isolated("volumetric")
G = gui_harness.load_isolated("gui")
FA = gui_harness.load_isolated("force_analysis")
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")


def text_of(name):
    with open(os.path.join(SAMPLES, name), encoding="utf-8") as f:
        return f.read()


def parse_text(text, name="run.out"):
    parser = P.QEParser()
    parser.load_from_memory(text, name)
    return parser


def parse(name):
    return parse_text(text_of(name), os.path.join(SAMPLES, name)).data


class _TempCase(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = tmp.name

    def write(self, name, text):
        path = os.path.join(self.dir, name)
        with open(path, "w", encoding="utf-8") as f:
            f.write(text)
        return path


class TestSpinTie(unittest.TestCase):
    """Q1: degenerate spin channels gave a "spin-flip" gap from the last printed digit."""

    def test_nonmagnetic_lsda_run(self):
        data = parse("h2_lsda_relax.out")
        gap = GAP.band_gap(data)
        self.assertFalse(gap["spin_flip"])
        self.assertTrue(gap["direct"])
        self.assertAlmostEqual(gap["gap"], 9.615, places=3)
        self.assertEqual(gap["vbm"]["channel"], gap["cbm"]["channel"])

    def test_real_spin_flip_is_kept(self):
        data = {
            "fermi_energy_ev": 1.0,
            "bands": {
                "kpoints": [[0.0, 0.0, 0.0]],
                "eigenvalues": {"up": [[0.9, 3.0]], "down": [[0.0, 1.5]]},
            },
        }
        gap = GAP.band_gap(data)
        self.assertTrue(gap["spin_flip"])
        self.assertAlmostEqual(gap["gap"], 0.6)


class TestVbmBandIndex(unittest.TestCase):
    """Q26: of touching valence bands the lowest was named, "band 2" of silicon."""

    def test_top_band_is_named(self):
        data = {
            "fermi_energy_ev": 1.0,
            "bands": {
                "kpoints": [[0.0, 0.0, 0.0]],
                "eigenvalues": {"none": [[-6.0, 0.5, 0.5, 0.5, 3.0]]},
            },
        }
        gap = GAP.band_gap(data)
        self.assertEqual((gap["vbm"]["band"] + 1, gap["cbm"]["band"] + 1), (4, 5))


class TestTwoFermiEnergiesInsulator(unittest.TestCase):
    """Q2: quintet O2 with a Fermi energy in each channel's own gap is no metal."""

    def test_o2_quintet(self):
        data = parse("o2_quintet_fixed_scf.out")
        fixed = GAP.band_gap(data)
        self.assertTrue(fixed["inverted"])
        levels = []
        for channel in ("up", "down"):
            part = fixed["channels"][channel]
            levels.append((part["vbm"]["energy"] + part["cbm"]["energy"]) / 2)
        data = dict(data, fermi_energy_ev=None, fermi_energies_ev=levels)
        gap = GAP.band_gap(data)
        self.assertEqual(gap["method"], "Fermi energy")
        self.assertFalse(gap["metal"])
        self.assertTrue(gap["inverted"])
        self.assertIn("none across spins", dict(GAP.gap_rows(data))["Band gap"])

    def test_one_fermi_energy_is_still_a_metal(self):
        data = {
            "fermi_energy_ev": 1.0,
            "bands": {
                "kpoints": [[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]],
                "eigenvalues": {"none": [[0.5, 0.8], [1.5, 2.0]]},
            },
        }
        self.assertTrue(GAP.band_gap(data)["metal"])


class TestJobDoneFarFromTheEnd(unittest.TestCase):
    """Q3: a line per MPI process after "JOB DONE." made a finished run "Running"."""

    def test_a_note_per_process(self):
        note = "Note: The following floating-point exceptions are signalling: IEEE_DENORMAL\n"
        data = parse_text(text_of("si_scf.out") + 128 * note).data
        self.assertEqual(data["termination_status"], "Terminated normally")


class TestTruncatedKPoint(unittest.TestCase):
    """Q4: a listing cut inside its last k point cost the others their bands."""

    def cut(self):
        lines = text_of("au_noncolin_so_scf.out").splitlines(True)
        last = max(i for i, l in enumerate(lines) if "bands (ev):" in l)
        return "".join(lines[: last + 3])  # the blank line and the first of four rows

    def test_the_cut_k_point_is_left_out(self):
        full = parse("au_noncolin_so_scf.out")["bands"]
        bands = parse_text(self.cut()).data["bands"]
        per_k = bands["eigenvalues"]["none"]
        self.assertEqual({len(v) for v in per_k}, {len(full["eigenvalues"]["none"][0])})
        self.assertEqual(len(per_k), len(full["kpoints"]) - 1)
        self.assertEqual(len(bands["kpoints"]), len(per_k))

    def test_masses_with_a_short_k_point(self):
        name = os.path.join("effmass_si", "si_em_bands.out")
        data = parse(name)
        view = data["bands"]
        whole = MASS.masses(data, view)
        per_k = view["eigenvalues"]["none"]
        per_k[-1] = per_k[-1][:4]
        short = MASS.masses(data, view)
        self.assertEqual(short["vbm"], whole["vbm"])
        self.assertTrue(all(math.isfinite(m["spread_ev"]) for m in short["cbm"]))


class TestNoncollinearStartingMoments(unittest.TestCase):
    """Q5: the starting guess of an unfinished SCF was listed as its moments."""

    def test_not_converged(self):
        lines = text_of("au_noncolin_so_scf.out").splitlines(True)
        end = next(i for i, l in enumerate(lines) if "iteration #  6" in l)
        data = parse_text(
            "".join(lines[:end])
            + "\n     convergence NOT achieved after   5 iterations: stopping\n"
        ).data
        self.assertEqual(data["termination_status"], "SCF not converged")
        self.assertEqual(data["site_moments"], [])

    def test_converged_run_unchanged(self):
        moments = parse("au_noncolin_so_scf.out")["site_moments"]
        self.assertEqual(len(moments), 1)
        self.assertLess(moments[0]["magnetization"], 1e-4)


class TestFildynWithADirectory(_TempCase):
    """Q6: fildyn = './sic.dynG' parted the dynamical matrix from dynmat.x's output."""

    def setUp(self):
        super().setUp()
        source = os.path.join(SAMPLES, "postproc_dynmat_named")
        for name in os.listdir(source):
            shutil.copy(os.path.join(source, name), self.dir)
        for name in ("sic_dynmat_named.in", "sic_dynmat_named.out"):
            path = os.path.join(self.dir, name)
            with open(path, encoding="utf-8") as f:
                text = f.read()
            changed = text.replace("sic.dynG", "./sic.dynG")
            self.assertNotEqual(text, changed)
            self.write(name, changed)
        self.dyn = os.path.join(self.dir, "sic.dynG")
        self.out = os.path.join(self.dir, "sic_dynmat_named.out")

    def test_pairs(self):
        self.assertEqual(PP.dyn_companion(self.dyn), (self.dyn, self.out))
        modes = os.path.join(self.dir, "sic_lo.modes")
        self.assertEqual(PP.dyn_companion(modes)[1], self.out)

    def test_dynmat_modes_found(self):
        rows = PP.read_dynmat_out(self.out)["modes"]
        block, source = PP.dynmat_modes(self.out, rows)
        self.assertIsNotNone(block)
        self.assertEqual(os.path.basename(source), "sic_lo.modes")


class TestAtomLabels(unittest.TestCase):
    """Q7: atom 11 of "Fe" and atom 1 of "Fe1" were summed as one "Fe11"."""

    def test_pdos(self):
        pdos = {
            "energies": [0.0],
            "spin": False,
            "projections": [
                {"atom": 1, "element": "Fe1", "wfc": 1, "l": "s", "j": None, "none": [1.0]},
                {"atom": 11, "element": "Fe", "wfc": 1, "l": "s", "j": None, "none": [2.0]},
            ],
        }
        self.assertEqual(
            {k: v["none"] for k, v in PP.group_pdos(pdos, "atom").items()},
            {"Fe1#1": [1.0], "Fe11": [2.0]},
        )
        self.assertEqual(list(PP.group_pdos(pdos, "atom_l")), ["Fe1#1 s", "Fe11 s"])

    def test_fat_bands(self):
        proj = {
            "states": {1: (1, "Fe1", 1, 0), 2: (11, "Fe", 1, 0)},
            "weights": [[{1: 0.25, 2: 0.5}]],
        }
        self.assertEqual(
            PP.fat_weights(proj, "atom"), {"Fe1#1": [[0.25]], "Fe11": [[0.5]]}
        )


class TestBandsxSpinChannel(_TempCase):
    """Q8: a spin-down filband was shifted by the higher Fermi energy, spin up's."""

    def setUp(self):
        super().setUp()
        self.filband = self.write("o2.bands", " &plot nbnd=   1, nks=     1 /\n")

    def test_spin_component(self):
        self.assertEqual(PP.bands_spin(self.filband), "up")
        self.write("b.in", " &bands\n filband='o2.bands'\n spin_component = 2\n /\n")
        self.assertEqual(PP.bands_spin(self.filband), "down")

    def test_window_uses_its_own_level(self):
        bands = {
            "kpoints": [[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]],
            "nbnd": 1,
            "values": [[1.0], [1.2]],
        }
        self.write("b.in", " &bands\n filband='o2.bands'\n spin_component = 2\n /\n")
        with patch.object(PW.postproc, "bands_companion", return_value=(self.filband, None)), \
             patch.object(PW.postproc, "read_plot_file", return_value=bands), \
             patch.object(PW, "fermi_level", return_value=(13.446, "x.out")), \
             patch.object(PW, "fermi_spin_levels", return_value={"up": 13.446, "down": 13.322}), \
             patch.object(PW.BandSymmetryDialog, "update_plot"):
            dlg = PW.BandSymmetryDialog(MagicMock(), self.filband)
        self.assertEqual(dlg.fermi, 13.322)


class TestSoftPhonons(_TempCase):
    """Q9: matdyn.x frequencies all under 100 cm^-1 were taken for eV."""

    def test_detected_by_the_q_line(self):
        lines = text_of(os.path.join("postproc", "si.freq")).splitlines()
        out = [lines[0]]
        for line in lines[1:]:
            values = line.split()
            soft = "".join(f"{float(v) / 8:10.4f}" for v in values)
            out.append(line if len(values) == 4 else soft)
        path = self.write("pb_disp.dat", "\n".join(out) + "\n")
        self.assertEqual(PP.detect_kind(path), "freq")

    def test_a_filband_stays_one(self):
        path = self.write(
            "x.dat",
            " &plot nbnd=   2, nks=     1 /\n"
            "            0.000000  0.000000  0.000000\n   -5.800    6.200\n",
        )
        self.assertEqual(PP.detect_kind(path), "filband")


class TestGluedKCoordinates(unittest.TestCase):
    """Q10: a coordinate of 10 or more touches its neighbour (3f7.4)."""

    def coordinates(self, fields):
        text = text_of("si_bands.out")
        old = next(l for l in text.splitlines() if "bands (ev):" in l)
        new = f"          k ={fields} (   180 PWs)   bands (ev):"
        return parse_text(text.replace(old, new, 1)).data["bands"]["kpoints"][0]

    def test_ten_and_more(self):
        self.assertEqual(self.coordinates(" 0.1250-1.500010.2500"), [0.125, -1.5, 10.25])

    def test_ordinary(self):
        self.assertEqual(self.coordinates(" 0.1250-1.5000 0.2500"), [0.125, -1.5, 0.25])

    def test_overflow(self):
        k = self.coordinates(" 0.1250******* 0.2500")
        self.assertEqual((k[0], k[2]), (0.125, 0.25))
        self.assertTrue(math.isnan(k[1]))


class TestStoppedBeforeTheFirstIonicStep(unittest.TestCase):
    """Q11: a relax stopped inside or before its first SCF was "scf", or nothing."""

    def test_before_any_scf(self):
        for name in ("si_max_seconds.out", "si_exit_file.out"):
            with self.subTest(name=name):
                self.assertEqual(parse(name)["calculation"], "relax")

    def test_inside_the_first_scf(self):
        lines = text_of("si_restart_bfgs_1.out").splitlines(True)
        data = parse_text("".join(lines[:130]) + "".join(lines[224:])).data
        self.assertIn("max_seconds", data["termination_status"])
        self.assertEqual(data["calculation"], "relax")

    def test_a_plain_scf_stays_one(self):
        self.assertEqual(parse("si_scf.out")["calculation"], "scf")


class TestFermiLevelOfOtherFileNames(_TempCase):
    """Q12: pw.x files named .pwi / .pwo (ASE) or .log gave no Fermi level."""

    def level(self, input_ext, output_ext):
        self.write(
            "nscf" + input_ext, "&control\n calculation='nscf'\n prefix='si'\n/\n"
        )
        shutil.copy(
            os.path.join(SAMPLES, "postproc", "si_pdos_nscf.out"),
            os.path.join(self.dir, "nscf" + output_ext),
        )
        return PP.fermi_for(self.dir, "si")

    def test_names(self):
        expected = None
        for pair in ((".in", ".out"), (".in", ".log"), (".pwi", ".pwo"), (".inp", ".out")):
            with self.subTest(pair=pair):
                level, source = self.level(*pair)
                self.assertTrue(source.endswith(pair[1]))
                expected = level if expected is None else expected
                self.assertIsNotNone(level)
                self.assertEqual(level, expected)
            for name in os.listdir(self.dir):
                os.remove(os.path.join(self.dir, name))

    def test_spin_levels_of_a_log(self):
        text = "     the spin up/dw Fermi energies are    13.4460   13.3220 ev\n"
        for ext in (".out", ".log", ".pwo"):
            with self.subTest(ext=ext):
                path = self.write("x" + ext, text)
                self.assertEqual(PP.spin_fermi_levels(path), {"up": 13.446, "down": 13.322})


class TestOldSummaryLabels(unittest.TestCase):
    """Q13: the summary lines of QE 6.5 and older."""

    def test_both_rows(self):
        text = text_of("si_scf.out")
        old = text.replace(
            "     scf convergence threshold =", "     convergence threshold     ="
        )
        line = next(l for l in text.splitlines() if "Exchange-correlation=" in l)
        old = old.replace(
            line, "     Exchange-correlation      = SLA PZ NOGX NOGC ( 1  1  0  0 0 0)"
        )
        self.assertNotEqual(old, text)
        rows = dict(parse_text(old).data["settings"])
        now = dict(parse_text(text).data["settings"])
        self.assertEqual(
            rows["SCF convergence threshold"], now["SCF convergence threshold"]
        )
        self.assertEqual(rows["Exchange-correlation"], "SLA PZ NOGX NOGC")

    def test_missed_threshold_is_seen(self):
        lines = text_of("si_scf.out").splitlines(True)
        for i, line in enumerate(lines):
            if "scf convergence threshold" in line:
                lines[i] = "     convergence threshold     =      1.0E-30\n"
        data = parse_text("".join(lines)).data
        self.assertEqual(data["termination_status"], "Terminated (SCF not converged)")


class TestXsfOfManyAtoms(_TempCase):
    """Q14: with over about 1300 atoms the grid starts past the first 64 KB."""

    def test_detected(self):
        atoms = "".join(f"C  {i * 0.01:18.9f}{1.0:18.9f}{2.0:18.9f}\n" for i in range(1400))
        head = "CRYSTAL\nPRIMVEC\n 30 0 0\n 0 30 0\n 0 0 30\nPRIMCOORD\n1400 1\n" + atoms
        path = self.write("big.xsf", head + "BEGIN_BLOCK_DATAGRID_3D\n")
        self.assertTrue(VOL.is_xsf_grid(path))
        self.assertFalse(VOL.is_xsf_grid(self.write("only_atoms.xsf", head)))


class TestMetalBandsRunHasNoVbm(unittest.TestCase):
    """Q15: a metal's bands run was zeroed at a "valence band maximum" above E_F."""

    def dialog(self, per_k):
        data = parse("si_bands.out")
        kpoints = [[0.0, 0.0, 0.1 * i] for i in range(len(per_k))]
        data["bands"] = {"kpoints": kpoints, "eigenvalues": {"none": per_k}}
        data["settings"] = [["Electrons", "2.00"]]
        fig = MagicMock()
        fig.add_subplot.return_value.plot.return_value = [MagicMock()]
        with patch.object(BANDS, "Figure", return_value=fig):
            return BANDS.BandsDialog(None, data, None)

    def test_metal(self):
        dlg = self.dialog([[0.0, 1.0], [1.5, 2.0], [0.2, 0.9]])
        self.assertTrue(dlg.gap["metal"])
        self.assertIsNone(dlg.reference)

    def test_insulator(self):
        dlg = self.dialog([[0.0, 3.0], [0.5, 2.0], [0.2, 2.9]])
        self.assertEqual(dlg.reference, 0.5)
        self.assertEqual(dlg.reference_name, "valence band maximum")


class TestModesWindowOnDocumentReset(unittest.TestCase):
    """Q16: File > New drew the old structure again through the modes window."""

    def close(self, suppress):
        hub = MagicMock()
        hub._suppress_restore = suppress
        dialog = PW.ModesDialog.__new__(PW.ModesDialog)
        dialog.timer = MagicMock()
        dialog.clear_arrows = MagicMock()
        dialog.can_3d = dialog._fitted = True
        dialog.hub = hub
        dialog.closeEvent(MagicMock())
        return hub

    def test_reset(self):
        hub = self.close(True)
        hub.redraw_structure.assert_not_called()
        hub.load_structure_3d.assert_not_called()

    def test_ordinary_close(self):
        self.close(False).redraw_structure.assert_called_once_with(fit_camera=True)


class _HubCase(_TempCase):
    def hub(self, name="h2o_relax.out"):
        with patch.object(G, "__file__", os.path.join(self.dir, "gui.py")):
            hub = G.QEResultAnalyzerDialog(
                MagicMock(),
                parse_text(text_of(name), os.path.join(SAMPLES, name)),
                os.path.join(SAMPLES, name),
                MagicMock(),
            )
        hub.redraw_structure = MagicMock()
        return hub


class TestAttachCellKeepsTheStep(_HubCase):
    """Q18: toggling Attach Unit Cell jumped to the final structure."""

    def test_trajectory(self):
        hub = self.hub()
        hub.traj_dlg = MagicMock()
        hub.traj_dlg.slider.value.return_value = 2
        hub._toggle_attach_cell(False)
        self.assertFalse(hub.traj_dlg.attach_cell)
        hub.traj_dlg.on_step_changed.assert_called_once_with(2)
        hub.redraw_structure.assert_not_called()

    def test_forces(self):
        hub = self.hub()
        hub.forces_dlg = MagicMock(current_step_idx=1)
        hub._toggle_attach_cell(False)
        hub.forces_dlg.on_trajectory_change.assert_called_once_with(1)
        hub.redraw_structure.assert_not_called()

    def test_phonon_modes_window(self):
        hub = self.hub()
        modes = MagicMock(can_3d=True)
        hub.postproc_windows = [modes, MagicMock(can_3d=False)]
        hub._toggle_attach_cell(False)
        modes.show_static.assert_called_once_with()
        hub.redraw_structure.assert_not_called()

    def test_hub_alone(self):
        hub = self.hub()
        hub._toggle_attach_cell(False)
        hub.redraw_structure.assert_called_once_with()


class TestLoadDoesNotRedrawTheOldFile(_HubCase):
    """Q21: closing the old file's windows drew its structure once more."""

    def test_suppressed_while_closing(self):
        hub = self.hub()
        seen = []
        hub.traj_dlg = MagicMock()
        hub.traj_dlg.close.side_effect = lambda: seen.append(hub._suppress_restore)
        path = os.path.join(SAMPLES, "si_scf.out")
        with patch.object(G, "is_pw_output", return_value=True), patch.object(
            G, "load_qe_parser", return_value=parse_text(text_of("si_scf.out"), path)
        ), patch.object(hub, "load_structure_3d", return_value=True) as drawn:
            hub.load_file(path)
        self.assertEqual(seen, [True])
        self.assertFalse(hub._suppress_restore)
        drawn.assert_called_once_with(fit_camera=True)

    def test_refused_close_restores_the_view(self):
        hub = self.hub()
        hub.traj_dlg = MagicMock()
        hub.traj_dlg.close.return_value = False
        old = hub.parser
        with patch.object(G, "is_pw_output", return_value=True), patch.object(
            G, "load_qe_parser", return_value=MagicMock()
        ):
            hub.load_file(os.path.join(SAMPLES, "si_scf.out"))
        self.assertIs(hub.parser, old)
        hub.redraw_structure.assert_called_once_with()


class _ForcesCase(_TempCase):
    def setUp(self):
        super().setUp()
        patcher = patch.object(FA, "__file__", os.path.join(self.dir, "force.py"))
        patcher.start()
        self.addCleanup(patcher.stop)

    def forces(self, name, hub=None):
        hub = hub or MagicMock()
        hub.attach_cell = True
        parser = parse_text(text_of(name), os.path.join(SAMPLES, name))
        return FA.ForceViewerDialog(hub, parser.data["gradients"], parser=parser)


class TestForcesReload(_ForcesCase):
    """Q22: Reload from File left the other windows on the old data."""

    def test_others_closed_and_final_step_followed(self):
        hub = MagicMock()
        fv = self.forces("si_md.out", hub)
        steps = fv.traj_steps
        fv.traj_steps = steps[:3]
        fv.traj_slider.setRange(0, 3)
        fv.current_step_idx = 3
        with patch.object(
            FA, "load_qe_parser", return_value=parse_text(text_of("si_md.out"))
        ), patch.object(FA, "QMessageBox") as box:
            fv.reload_data()
        box.critical.assert_not_called()
        hub.close_for_new_data.assert_called_once_with(keep=fv)
        self.assertEqual(fv.current_step_idx, len(steps))

    def test_refused_close_keeps_the_data(self):
        hub = MagicMock()
        hub.close_for_new_data.return_value = False
        fv = self.forces("si_md.out", hub)
        before = fv.parser.data["scan_steps"]
        with patch.object(
            FA, "load_qe_parser", return_value=parse_text(text_of("h2o_relax.out"))
        ):
            fv.reload_data()
        self.assertIs(fv.parser.data["scan_steps"], before)

    def test_hub_keeps_the_window_that_asked(self):
        with patch.object(G, "__file__", os.path.join(self.dir, "gui.py")):
            hub = G.QEResultAnalyzerDialog(MagicMock(), parse_text(""), "", MagicMock())
        forces, traj, modes = MagicMock(), MagicMock(), MagicMock()
        hub.forces_dlg, hub.traj_dlg, hub.postproc_windows = forces, traj, [modes]
        self.assertTrue(hub.close_for_new_data(keep=forces))
        forces.close.assert_not_called()
        self.assertIs(hub.forces_dlg, forces)
        traj.close.assert_called_once_with()
        modes.close.assert_called_once_with()


class TestForcesOpeningStep(_ForcesCase):
    """Q23: MD, SCF and unconverged runs opened on "Step N/N", not the final entry."""

    def test_final_entry(self):
        for name, label in (
            ("si_md.out", "Last MD step"),
            ("au_scf.out", "Current (Final)"),
            ("si_relax_bfgs_nstep.out", "Last step (not converged)"),
            ("h2o_relax.out", "Current (Final)"),
        ):
            with self.subTest(name=name):
                fv = self.forces(name)
                self.assertEqual(fv.traj_slider.value(), len(fv.traj_steps))
                self.assertEqual(fv.traj_label.text(), label)


class TestThresholdGraph(_ForcesCase):
    """Q24 and Q25: the threshold's tick, and the closed graph windows kept alive."""

    def test_threshold_is_labelled(self):
        figure = agg_figure()
        fv = self.forces("h2o_relax.out")
        graph = FA.ConvergenceGraphDialog.__new__(FA.ConvergenceGraphDialog)
        graph.figure = figure
        for step in fv.traj_steps:  # forc_conv_thr = 4e-4: between two decades
            (step.get("convergence") or {}).get("max gradient", {})["tolerance"] = 4e-4
        graph.plot_data(fv.traj_steps, 0, "Max Force (Ry/Bohr)")
        axis = figure.axes[0].yaxis
        figure.draw_without_rendering()
        self.assertEqual(axis.get_scale(), "symlog")
        self.assertEqual([t.get_text() for t in axis.get_ticklabels(minor=True)], ["0.0004"])

    def test_closed_graph_is_forgotten(self):
        fv = self.forces("h2o_relax.out")
        made = []

        def graph(*_a, **_k):
            made.append(MagicMock())
            return made[-1]

        with patch.object(FA, "ConvergenceGraphDialog", side_effect=graph):
            fv.show_convergence_graph()
            made[0].setAttribute.assert_called_once()
            self.assertIs(fv.graph_dlg, made[0])
            made[0].finished.connect.call_args[0][0](0)  # the user closes it
            self.assertIsNone(fv.graph_dlg)
            with patch.object(
                FA, "load_qe_parser", return_value=parse_text(text_of("h2o_relax.out"))
            ):
                fv.reload_data()
        self.assertEqual(len(made), 1)  # not opened again


def agg_figure():
    """A real matplotlib Figure, drawn without any window."""
    try:
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        from matplotlib.figure import Figure
    except ImportError as e:
        raise unittest.SkipTest("matplotlib is not installed") from e
    figure = Figure()
    FigureCanvasAgg(figure)
    return figure


if __name__ == "__main__":
    unittest.main()
