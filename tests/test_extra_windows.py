"""
tests/test_extra_windows.py

The windows for pp.x grids and neb.x runs, and how the post-processing
listing and opening offer them.
"""

import os
import shutil
import sys
import tempfile
import unittest
from unittest.mock import MagicMock, patch

import pytest

pytest.importorskip("numpy")

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
from _samples import SAMPLES, expanded

X = gui_harness.load_isolated("extra_windows")
PW = X.postproc_windows  # the copy the windows were built on


def hub_for(path=""):
    hub = MagicMock()
    hub.file_path = path
    hub.parser.data = {}
    return hub


def no_figure(module):
    fig = MagicMock()
    fig.add_subplot.return_value.plot.return_value = [MagicMock()]
    return patch.object(module, "Figure", return_value=fig)


class TestRegistered(unittest.TestCase):
    def test_windows_are_known(self):
        self.assertIs(PW.WINDOWS["volumetric"], X.VolumetricDialog)
        self.assertIs(PW.WINDOWS["neb"], X.NEBDialog)


class TestVolumetricWindow(unittest.TestCase):
    def setUp(self):
        patcher = no_figure(PW)
        patcher.start()
        self.addCleanup(patcher.stop)

    def window(self, folder, name, hub=None):
        path = os.path.join(expanded(folder), name)
        return X.VolumetricDialog(hub or hub_for(), path)

    def test_charge(self):
        w = self.window("volumetric_graphene", "gr_rho.cube")
        text = w.lbl_info.text()
        self.assertIn("Integral: 8.0000 electrons", text)
        self.assertIn("plot_num 0: electron density", text)
        self.assertEqual(w.combo_kind.currentData(), "charge")
        _headers, columns = w.table
        self.assertEqual(len(columns[0]), 100)

    def test_work_function(self):
        w = self.window("volumetric_graphene", "gr_pot.cube")
        text = w.lbl_info.text()
        self.assertIn("Vacuum level 2.568 eV", text)
        self.assertIn(
            "work function 4.454 eV (E_F -1.8864 eV from gr_slab_scf.out)", text
        )
        self.assertNotIn("WARNING", text)

    def test_dipole_corrected_slab(self):
        w = self.window("volumetric_dipole", "grw_dip_pot.cube")
        text = w.lbl_info.text()
        self.assertIn("Vacuum level 3.643 eV above the slab, 0.999 eV below", text)
        self.assertIn(
            "work function 6.770 eV (upper side), 4.126 eV (lower side)", text
        )
        self.assertNotIn("WARNING", text)

    def test_xsf_of_a_plot_only_run(self):
        w = self.window("volumetric_graphene", "gr_pot.xsf")
        self.assertIn("work function 4.454 eV", w.lbl_info.text())

    def test_other_axis_has_no_vacuum(self):
        w = self.window("volumetric_graphene", "gr_pot.cube")
        w.combo_axis.setCurrentIndex(0)
        w.update_plot()
        self.assertIn("No vacuum of 6 Å", w.lbl_info.text())

    def test_unconverged_run_is_flagged(self):
        folder = expanded("volumetric_graphene")
        with tempfile.TemporaryDirectory() as tmp:
            for name in ("gr_pot.cube", "gr_pp_pot.in", "gr_slab_scf.in"):
                shutil.copy(os.path.join(folder, name), tmp)
            with open(os.path.join(folder, "gr_slab_scf.out"), encoding="utf-8") as f:
                text = f.read()
            with open(os.path.join(tmp, "gr_slab_scf.out"), "w", encoding="utf-8") as f:
                f.write(
                    text
                    + "\n     convergence NOT achieved after 100 iterations: stopping\n"
                )
            w = X.VolumetricDialog(hub_for(), os.path.join(tmp, "gr_pot.cube"))
            self.assertIn("SCF of this run did not converge", w.lbl_info.text())

    def test_no_fermi_energy_no_work_function(self):
        folder = expanded("volumetric_graphene")
        with tempfile.TemporaryDirectory() as tmp:
            for name in ("gr_pot.cube", "gr_pp_pot.in"):
                shutil.copy(os.path.join(folder, name), tmp)
            w = X.VolumetricDialog(hub_for(), os.path.join(tmp, "gr_pot.cube"))
        self.assertIn("no Fermi energy of this run found", w.lbl_info.text())

    def test_hub_fermi_when_nothing_names_the_run(self):
        folder = expanded("volumetric_graphene")
        with tempfile.TemporaryDirectory() as tmp:
            shutil.copy(os.path.join(folder, "gr_pot.cube"), tmp)
            hub = hub_for(os.path.join(tmp, "gr_slab_scf.out"))
            hub.parser.data = {"fermi_energy_ev": -1.8864}
            w = X.VolumetricDialog(hub, os.path.join(tmp, "gr_pot.cube"))
            # Unknown quantity: no vacuum level until it is read as a potential.
            self.assertNotIn("work function", w.lbl_info.text())
            w.combo_kind.setCurrentIndex(1)
            w.change_kind()  # what the signal runs (idempotent)
            self.assertIn("work function 4.454 eV", w.lbl_info.text())

    def test_potential_lines_warn(self):
        vol = {"plot_num": 2}
        levels = {"upper": 3.0, "lower": 2.0, "flat": 0.2}
        text = "; ".join(X.potential_lines(vol, levels, 1.0, ""))
        self.assertIn("dipole step", text)
        self.assertIn("2.000 eV (upper side), 1.000 eV (lower side)", text)
        self.assertIn("not the electrostatic potential", text)
        self.assertIn("not flat in the vacuum", text)
        text = "; ".join(
            X.potential_lines(
                {"plot_num": 1}, dict(levels, lower=3.0, flat=0.0), None, ""
            )
        )
        self.assertIn("includes V_xc", text)
        self.assertIn("no Fermi energy", text)

    def test_difference(self):
        w = self.window("volumetric_water_dimer", "wd_ab.cube")
        self.assertIn("Integral: 16.0000 electrons", w.lbl_info.text())
        folder = expanded("volumetric_water_dimer")
        parts = [os.path.join(folder, f"wd_{p}.cube") for p in ("a", "b")]
        with patch.object(X.QFileDialog, "getOpenFileNames", return_value=(parts, "")):
            w.make_difference()
        self.assertIn("Integral: 0.0000 electrons", w.lbl_info.text())
        self.assertFalse(w.combo_kind.isEnabled())
        with patch.object(X.QFileDialog, "getOpenFileNames", return_value=([], "")):
            w.make_difference()  # cancelled: nothing changes
        # A second click subtracts more: the title names every part.
        with patch.object(
            X.QFileDialog, "getOpenFileNames", return_value=(parts[:1], "")
        ):
            w.make_difference()
        self.assertIn("Integral: -8.0000 electrons", w.lbl_info.text())
        self.assertEqual(w.parts, ["wd_a.cube", "wd_b.cube", "wd_a.cube"])

    def test_difference_refuses_another_quantity(self):
        # A potential picked by mistake is not subtracted as a charge.
        w = self.window("volumetric_graphene", "gr_rho.cube")
        pot = os.path.join(expanded("volumetric_graphene"), "gr_pot.cube")
        with (
            patch.object(X.QFileDialog, "getOpenFileNames", return_value=([pot], "")),
            self.assertRaisesRegex(ValueError, "holds a potential"),
        ):
            w.make_difference()

    def test_export_cube(self):
        w = self.window("volumetric_graphene", "gr_rho.cube")
        with tempfile.TemporaryDirectory() as tmp:
            out = os.path.join(tmp, "x.cube")
            with (
                patch.object(X.QFileDialog, "getSaveFileName", return_value=(out, "")),
                patch.object(X, "notify"),
            ):
                w.export_cube()
            with open(out, encoding="utf-8") as f:
                head = f.read(200)
            self.assertIn("charge (e/bohr^3)", head)
            self.assertTrue(head.isascii())
            with patch.object(X.QFileDialog, "getSaveFileName", return_value=("", "")):
                w.export_cube()
            bad = os.path.join(tmp, "missing", "x.cube")
            with (
                patch.object(X.QFileDialog, "getSaveFileName", return_value=(bad, "")),
                patch.object(X.QMessageBox, "critical") as critical,
            ):
                w.export_cube()
            critical.assert_called_once()


class TestNEBWindow(unittest.TestCase):
    def setUp(self):
        patcher = no_figure(PW)
        patcher.start()
        self.addCleanup(patcher.stop)
        self.w = X.NEBDialog(hub_for(), os.path.join(SAMPLES, "neb_nh3", "nh3_neb.out"))

    def test_barrier_and_table(self):
        text = self.w.lbl_info.text()
        self.assertIn("Forward barrier 0.3335 eV (image 4)", text)
        self.assertIn("reverse 0.3335 eV", text)
        self.assertIn("image 4 climbs to the saddle point", text)
        self.assertNotIn("WARNING", text)
        rows = X.image_rows(self.w.neb)
        self.assertEqual(rows[3][0], "4 (climbing)")
        self.assertEqual(rows[3][2], "0.333513")
        headers, columns = self.w.table
        self.assertEqual(headers[0], "image")
        self.assertEqual(columns[0], [1, 2, 3, 4, 5, 6, 7])

    def test_straight_lines_only(self):
        ax = self.w.figure.add_subplot.return_value
        # Two plot calls (lines, markers), each through the 7 images only.
        for call in ax.plot.call_args_list:
            self.assertEqual(len(call.args[0]), 7)

    def test_show_image(self):
        self.w.spin.setValue(4)
        self.w.show_image()
        args = self.w.hub.load_structure_3d.call_args.kwargs["structure"]
        self.assertEqual(args[0], ["N", "H", "H", "H"])
        self.assertEqual(len(args[1]), 4)
        self.assertEqual(len(args[2]), 3)

    def test_barrier_text_variants(self):
        self.assertEqual(
            X.barrier_text({"forward_ev": None}), "No energies to give a barrier."
        )
        base = dict(self.w.neb, converged=False)
        self.assertIn("did not converge", X.barrier_text(base))
        self.assertIn(
            "does not say it converged", X.barrier_text(dict(base, converged=None))
        )
        self.assertIn(
            "convergence unknown",
            X.barrier_text(dict(base, converged=None, output=None)),
        )

    def test_empty_run_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "x.path")
            with open(path, "w", encoding="utf-8") as f:
                f.write("RESTART INFORMATION\n")
            with self.assertRaises(ValueError):
                X.NEBDialog(hub_for(), path)


class TestOpening(unittest.TestCase):
    def setUp(self):
        patcher = no_figure(PW)
        patcher.start()
        self.addCleanup(patcher.stop)

    def test_open_by_kind(self):
        hub = hub_for()
        hub.postproc_windows = []
        path = os.path.join(SAMPLES, "neb_nh3", "nh3_neb.out")
        self.assertTrue(PW.open_postproc_file(hub, path))
        self.assertIsInstance(hub.postproc_windows[-1], X.NEBDialog)
        cube = os.path.join(expanded("volumetric_graphene"), "gr_rho.cube")
        self.assertTrue(PW.open_postproc_file(hub, cube))
        self.assertIsInstance(hub.postproc_windows[-1], X.VolumetricDialog)

    def test_listed(self):
        with patch.object(PW, "QListWidgetItem", wraps=PW.QListWidgetItem) as item:
            PW.PostProcessingDialog(hub_for(), os.path.join(SAMPLES, "neb_nh3"))
        titles = [c.args[0] for c in item.call_args_list]
        self.assertTrue(
            any(t.startswith("Nudged elastic band (neb.x)") for t in titles)
        )


if __name__ == "__main__":
    unittest.main()
