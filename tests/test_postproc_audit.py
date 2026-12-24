"""Post-processing readers and windows: fat-band cost, path jumps, overflowed rows, slot errors."""

import math
import os
import shutil
import sys
import tempfile
import unittest
from unittest.mock import MagicMock, patch

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gui_harness

W = gui_harness.load_isolated("postproc_windows")
P = sys.modules[f"{W.__package__}.postproc"]
K = sys.modules[f"{W.__package__}.klabels"]
D = os.path.join(HERE, "sample_outputs", "postproc")


def _kline(k):
    return " k = " + "".join(f"{v:14.10f}" for v in k)


def jump_path():
    """X(1,0,0) to W(1,0.5,0) in 10 steps, then a jump to K(0.75,0.75,0), then 20 steps to G."""
    first = [[1.0, 0.05 * i, 0.0] for i in range(11)]
    second = [[0.75 * (1 - i / 20), 0.75 * (1 - i / 20), 0.0] for i in range(21)]
    return first + second


def projwfc_text(kpoints):
    """A projwfc.x output with one atomic state and one band at each k point."""
    lines = ["     state #   1: atom   1 (Si ), wfc  1 (l=0 m= 1)", ""]
    for k in kpoints:
        lines += [
            _kline(k),
            "==== e(   1) =    -5.00000 eV ==== ",
            "     psi = 0.900*[#   1]",
            "    |psi|^2 = 0.900",
        ]
    return "\n".join(lines) + "\n"


class Folder(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.dir, True)

    def write(self, name, text):
        path = os.path.join(self.dir, name)
        with open(path, "w", encoding="utf-8") as f:
            f.write(text)
        return path

    def copy(self, name):
        target = os.path.join(self.dir, name)
        shutil.copy(os.path.join(D, name), target)
        return target


class _CountingBand(dict):
    """A band's {state: weight} that counts how often it is scanned."""

    scans = 0

    def items(self):
        type(self).scans += 1
        return super().items()


class TestFatWeights(unittest.TestCase):
    """F7 / postproc 5: grouping scans each band once, whatever the number of labels."""

    def test_each_band_scanned_once(self):
        proj = P.read_projwfc(os.path.join(D, "si_fatbands.out"))
        _CountingBand.scans = 0
        proj["weights"] = [
            [_CountingBand(b) for b in per_k] for per_k in proj["weights"]
        ]
        out = P.fat_weights(proj, "atom_l")
        n_bands = sum(len(per_k) for per_k in proj["weights"])
        self.assertEqual(len(out), 6)  # Si1 s/p/d, Si2 s/p/d
        self.assertEqual(_CountingBand.scans, n_bands)

    def test_groups_add_up_to_the_printed_components(self):
        proj = P.read_projwfc(os.path.join(D, "si_fatbands.out"))
        for by in ("element", "atom", "element_l", "atom_l"):
            with self.subTest(by=by):
                out = P.fat_weights(proj, by)
                for k, per_k in enumerate(proj["weights"]):
                    for b, band in enumerate(per_k):
                        total = sum(group[k][b] for group in out.values())
                        self.assertAlmostEqual(total, sum(band.values()), places=9)

    def test_atom_orbital_groups_by_hand(self):
        proj = P.read_projwfc(os.path.join(D, "si_fatbands.out"))
        out = P.fat_weights(proj, "atom_l")
        # First k point, first band: "psi = 0.498*[#   1]+0.498*[#  10]" (s of each atom).
        self.assertAlmostEqual(out["Si1 s"][0][0], 0.498, places=9)
        self.assertAlmostEqual(out["Si2 s"][0][0], 0.498, places=9)
        self.assertEqual(out["Si1 p"][0][0], 0.0)


class TestPathJumps(Folder):
    """postproc 8: fat bands, bands.x and matdyn paths keep their jumps."""

    def test_path_axis_detects_the_jump(self):
        xs, jumps = W.path_axis(jump_path())
        self.assertEqual(jumps, {10})
        self.assertAlmostEqual(xs[10], 0.5, places=9)
        self.assertAlmostEqual(xs[11], 0.5, places=9)
        self.assertAlmostEqual(xs[-1], 0.5 + 0.75 * math.sqrt(2), places=9)

    def test_input_jumps_are_kept_when_long(self):
        self.assertEqual(K.path_jumps(jump_path(), {10}), {10})
        self.assertEqual(K.path_jumps(jump_path(), set()), set())

    def test_grid_gets_no_jumps(self):
        grid = [[0.25 * i, 0.25 * j, 0.0] for i in range(4) for j in range(4)]
        xs, jumps = W.path_axis(grid)
        self.assertEqual(jumps, set())
        self.assertEqual(xs, W.path_distances(grid))

    def _fat_dialog(self, path):
        proj = P.read_projwfc(path)
        dialog = object.__new__(W.FatBandsDialog)
        dialog.proj = proj
        dialog.hub = MagicMock(parser=None, file_path=None)
        dialog.fermi = None
        dialog.input_labels, dialog.input_jumps = dialog._input_path()
        dialog.weights = P.fat_weights(proj, "element")
        dialog.combo_spin = MagicMock(currentData=MagicMock(return_value=0))
        dialog.chk_shift = MagicMock(isChecked=MagicMock(return_value=False))
        dialog.spin_scale = MagicMock(value=MagicMock(return_value=60))
        dialog.combo_labels = MagicMock(currentData=MagicMock(return_value="names"))
        dialog.list = MagicMock()
        dialog.ibrav = dialog.axes = None
        dialog.ax = MagicMock()
        dialog.figure = MagicMock()
        dialog.canvas = MagicMock()
        dialog.lbl_info = MagicMock()
        return dialog

    def test_fat_bands_window(self):
        path = self.write("x_projwfc.out", projwfc_text(jump_path()))
        dialog = self._fat_dialog(path)
        with patch.object(W, "checked_labels", lambda _w: ["Si"]):
            dialog.update_plot()
        xs = dialog.table[1][0]
        self.assertAlmostEqual(xs[10], xs[11], places=9)
        self.assertAlmostEqual(xs[-1], 0.5 + 0.75 * math.sqrt(2), places=9)
        # The one band is drawn as two lines, none across the jump.
        drawn = [c.args for c in dialog.ax.plot.call_args_list]
        self.assertEqual([len(x) for x, _y in drawn], [11, 21])

    def test_matdyn_q_path_jumps(self):
        self.write(
            "x_matdyn.in",
            "&input\n  flfrc = 'x.fc'\n  flfrq = 'x.freq'\n  q_in_band_form = .true.\n/\n"
            " 4\n 0.0 0.0 0.0 10 ! G\n 1.0 0.0 0.0 1 ! X\n 0.75 0.75 0.0 10 ! K\n"
            " 0.0 0.0 0.0 1 ! G\n",
        )
        freq = os.path.join(self.dir, "x.freq")
        self.assertEqual(P.matdyn_jumps(freq, 22), {10})
        self.assertIsNone(P.matdyn_jumps(freq, 21))
        self.assertEqual(P.matdyn_labels(freq, 22), {0: "Γ", 10: "X", 11: "K", 21: "Γ"})

    def test_ticks_mark_both_ends_of_the_jump(self):
        kpoints = jump_path()
        xs, jumps = W.path_axis(kpoints)
        ticks = W.path_ticks(kpoints, xs, "coordinates", jumps=jumps)
        self.assertIn((0.5, "(1, 0.5, 0)|(0.75, 0.75, 0)"), ticks)


class TestOverflowedRows(Folder):
    """F12 / postproc 6: an overflowed field neither drops a row nor the projections."""

    def test_row_keeps_its_place(self):
        path = self.write("x.dat", "# E dos\n 1.0 2.0\n ******** 3.0\n 3.0 4.0\n")
        _header, rows = P.read_columns(path)
        self.assertEqual(len(rows), 3)
        self.assertTrue(math.isnan(rows[1][0]))
        self.assertEqual(rows[1][1], 3.0)

    def test_text_row_is_logged(self):
        path = self.write("x.dat", "# E dos\n 1.0 2.0\n end of data\n")
        with self.assertLogs(level="WARNING") as logs:
            _header, rows = P.read_columns(path)
        self.assertEqual(rows, [[1.0, 2.0]])
        self.assertIn("line 3", logs.output[0])

    def test_pdos_keeps_its_projections(self):
        for name in os.listdir(D):
            if name.startswith("si.pdos"):
                self.copy(name)
        tot = os.path.join(self.dir, "si.pdos_tot")
        with open(tot, encoding="utf-8") as f:
            lines = f.read().splitlines()
        lines[5] = "********" + lines[5][8:]
        with open(tot, "w", encoding="utf-8") as f:
            f.write("\n".join(lines) + "\n")
        pdos = P.read_pdos(tot)
        self.assertEqual(len(pdos["projections"]), 6)
        self.assertEqual(pdos["skipped"], [])

    def test_pdos_mismatch_is_reported(self):
        for name in os.listdir(D):
            if name.startswith("si.pdos"):
                self.copy(name)
        atm = os.path.join(self.dir, "si.pdos_atm#2(Si)_wfc#3(d)")
        with open(atm, encoding="utf-8") as f:
            lines = f.read().splitlines()
        with open(atm, "w", encoding="utf-8") as f:
            f.write("\n".join(lines[:-3]) + "\n")
        with self.assertLogs(level="WARNING") as logs:
            pdos = P.read_pdos(os.path.join(self.dir, "si.pdos_tot"))
        self.assertEqual(len(pdos["projections"]), 5)
        self.assertEqual(pdos["skipped"], ["si.pdos_atm#2(Si)_wfc#3(d)"])
        self.assertTrue(any("left out" in line for line in logs.output))

    def test_epsilon_parts_stay_aligned(self):
        for name in ("epsr_si.dat", "epsi_si.dat", "eels_si.dat"):
            self.copy(name)
        original = P.read_epsilon(os.path.join(D, "epsr_si.dat"))
        epsi = os.path.join(self.dir, "epsi_si.dat")
        with open(epsi, encoding="utf-8") as f:
            lines = f.read().splitlines()
        row = next(n for n, line in enumerate(lines) if not line.startswith("#")) + 100
        lines[row] = "   " + "*" * 12 + lines[row][15:]
        with open(epsi, "w", encoding="utf-8") as f:
            f.write("\n".join(lines) + "\n")
        data = P.read_epsilon(epsi)
        self.assertEqual(
            data["epsi"]["energies"][101:], original["epsi"]["energies"][101:]
        )
        self.assertEqual(data["epsr"]["energies"], original["epsr"]["energies"])
        self.assertTrue(math.isnan(data["epsi"]["energies"][100]))

    def test_epsilon_csv_of_parts_of_different_lengths(self):
        dialog = object.__new__(W.EpsilonDialog)
        dialog.data = {
            "epsr": {"energies": [0.0, 1.0, 2.0], "components": {"x": [1.0, 2.0, 3.0]}},
            "epsi": {"energies": [0.0, 2.0], "components": {"x": [0.1, 0.3]}},
        }
        dialog.checks = {
            k: MagicMock(isChecked=MagicMock(return_value=True)) for k in dialog.data
        }
        dialog.combo_comp = MagicMock(currentData=MagicMock(return_value="x"))
        dialog.combo_quantity = MagicMock(currentData=MagicMock(return_value="eps"))
        dialog.combo_x = MagicMock(currentData=MagicMock(return_value="ev"))
        dialog.ax = MagicMock()
        dialog.figure = MagicMock()
        dialog.canvas = MagicMock()
        dialog.update_plot()
        headers, columns = dialog.table
        self.assertEqual(
            headers, ["Energy (eV)", "Re ε x", "Energy for Im ε (eV)", "Im ε x"]
        )
        self.assertEqual(columns[2], [0.0, 2.0])


class TestEpsilonWindow(unittest.TestCase):
    """The curves and CSV columns of the epsilon.x window."""

    def draw(self, quantity, comp="x", axis="ev", data=None):
        dialog = object.__new__(W.EpsilonDialog)
        dialog.data = data or {
            "epsr": {
                "energies": [0.0, 1.0, 2.0],
                "components": {"x": [4.0, 4.0, 3.0], "y": [9.0, 9.0, 9.0]},
            },
            "epsi": {
                "energies": [0.0, 1.0, 2.0],
                "components": {"x": [0.0, 0.0, 4.0], "y": [0.0, 0.0, 0.0]},
            },
        }
        dialog.checks = {
            k: MagicMock(isChecked=MagicMock(return_value=True)) for k in dialog.data
        }
        for name, value in (
            ("combo_quantity", quantity),
            ("combo_comp", comp),
            ("combo_x", axis),
        ):
            setattr(
                dialog, name, MagicMock(currentData=MagicMock(return_value=value))
            )
        dialog.ax, dialog.figure, dialog.canvas = MagicMock(), MagicMock(), MagicMock()
        dialog.update_plot()
        return dialog

    def test_refractive_index(self):
        headers, columns = self.draw("nk").table
        self.assertEqual(headers, ["Energy (eV)", "n x", "k x"])
        # sqrt(3 + 4i) = 2 + i
        self.assertAlmostEqual(columns[1][2], 2.0)
        self.assertAlmostEqual(columns[2][2], 1.0)
        self.assertEqual(columns[1][:2], [2.0, 2.0])

    def test_the_average_is_taken_over_epsilon(self):
        _headers, columns = self.draw("nk", comp="avg").table
        self.assertAlmostEqual(columns[1][0], 6.5**0.5)

    def test_each_component(self):
        headers, _columns = self.draw("alpha", comp="all").table
        self.assertEqual(headers, ["Energy (eV)", "α x", "α y"])
        self.assertEqual(self.draw("nk", comp="z").table, ([], []))

    def test_wavelength_leaves_out_zero_energy(self):
        dialog = self.draw("refl", axis="nm")
        headers, columns = dialog.table
        self.assertEqual(headers, ["Wavelength (nm)", "R x"])
        self.assertEqual(len(columns[0]), 2)
        self.assertAlmostEqual(columns[0][0], 1239.841984)
        self.assertAlmostEqual(columns[1][0], 1 / 9)
        dialog.ax.set_xlim.assert_called_once_with(0, 1000.0)

    def test_the_checks_belong_to_the_dielectric_function(self):
        self.draw("nk").checks["epsr"].setEnabled.assert_called_with(False)
        self.draw("eps").checks["epsr"].setEnabled.assert_called_with(True)


class TestSlotErrors(unittest.TestCase):
    """postproc 11: slots log and report their errors; the opener catches any."""

    def test_guarded_slot_logs_and_notifies(self):
        dialog = MagicMock(path="/x/si.pdos_tot")
        failed = []

        def slot(*_args):
            raise TypeError("bad value")

        with (
            patch.object(W, "notify") as notify,
            self.assertLogs(level="ERROR") as logs,
        ):
            result = W.guarded(
                dialog, slot, "Redrawing the plot", lambda: failed.append(1)
            )(3)
        self.assertIsNone(result)
        self.assertEqual(failed, [1])
        self.assertIn("/x/si.pdos_tot", logs.output[0])
        self.assertIn("Redrawing the plot failed: bad value", notify.call_args.args[1])

    def test_opener_catches_a_type_error(self):
        hub = MagicMock()
        box = MagicMock()
        windows = dict(W.WINDOWS, eps=MagicMock(side_effect=TypeError("boom")))
        with (
            patch.object(W, "WINDOWS", windows),
            patch.object(W, "QMessageBox", box),
            self.assertLogs(level="ERROR"),
        ):
            opened = W.open_postproc_file(hub, os.path.join(D, "epsr_si.dat"))
        self.assertFalse(opened)
        self.assertIn("boom", box.warning.call_args.args[2])

    def test_export_with_nothing_drawn_says_so(self):
        dialog = object.__new__(W.PlotDialog)
        dialog.table = ([], [])
        box = MagicMock()
        with patch.object(W, "QMessageBox", box):
            dialog.export_csv()
        self.assertEqual(
            box.information.call_args.args[2], "Nothing is drawn to export."
        )

    def test_modes_escape_runs_the_close_cleanup(self):
        dialog = object.__new__(W.ModesDialog)
        dialog.close = MagicMock()
        dialog.reject()
        dialog.close.assert_called_once_with()


class TestLowdinRow(unittest.TestCase):
    """An atom whose pseudopotential has no atomic states has no charge to show."""

    def test_atom_without_states(self):
        row = W.lowdin_row(2, "", 0.0, {"s": 0.0}, ["s"])
        self.assertEqual(row, ["2", "?", "no atomic states", ""])

    def test_atom_with_states(self):
        row = W.lowdin_row(1, "Au", 19.5465, {"s": 3.6808}, ["s", "p"])
        self.assertEqual(row, ["1", "Au", "19.5465", "3.6808", ""])


if __name__ == "__main__":
    unittest.main()


JUMP = os.path.join(HERE, "sample_outputs", "postproc_jump")


class TestPathJumpsRealOutputs(Folder):
    """pw.x 7.4.1 bands run G-X | W-L (tpiba_b, X has weight 1), then bands.x
    and projwfc.x on it: the path jumps after k point 11 (index 10)."""

    def hub(self):
        from _parser_loader import load_standalone_parser

        parser = load_standalone_parser("qe_jump_parser").QEParser()
        path = os.path.join(self.dir, "si_jump_bands.out")
        with open(path, encoding="utf-8") as f:
            parser.load_from_memory(f.read(), "si_jump_bands.out")
        return MagicMock(parser=parser, file_path=path)

    _fat_dialog = TestPathJumps._fat_dialog

    def setUp(self):
        super().setUp()
        for name in os.listdir(JUMP):
            shutil.copy(os.path.join(JUMP, name), os.path.join(self.dir, name))

    def test_bandsx_axis(self):
        bands = P.read_plot_file(os.path.join(self.dir, "si_jump.bands"))
        self.assertEqual(len(bands["kpoints"]), 22)
        xs, jumps = W.path_axis(bands["kpoints"])
        self.assertEqual(jumps, {10})
        self.assertAlmostEqual(xs[10], 1.0, places=6)  # G-X, 2pi/alat
        self.assertAlmostEqual(xs[10], xs[11], places=9)
        # W(1, 0.5, 0) to L(0.5, 0.5, 0.5): sqrt(0.5).
        self.assertAlmostEqual(xs[-1], 1.0 + math.sqrt(0.5), places=6)

    def test_fat_bands_take_the_jump_from_the_pw_input(self):
        dialog = self._fat_dialog(os.path.join(self.dir, "si_jump_fatbands.out"))
        dialog.hub = self.hub()
        dialog.input_labels, dialog.input_jumps = dialog._input_path()
        self.assertEqual(dialog.input_jumps, {10})
        self.assertEqual(
            {i: dialog.input_labels[i] for i in (0, 10, 11, 21)},
            {0: "Γ", 10: "X", 11: "W", 21: "L"},
        )
        with patch.object(W, "checked_labels", lambda _w: ["Si"]):
            dialog.update_plot()
        xs = dialog.table[1][0]
        self.assertAlmostEqual(xs[10], xs[11], places=9)
        self.assertAlmostEqual(xs[-1], 1.0 + math.sqrt(0.5), places=6)
        # Every band is drawn as two lines, of 11 points each.
        grey = [
            c.args
            for c in dialog.ax.plot.call_args_list
            if c.kwargs.get("color") == "#bbbbbb"
        ]
        self.assertTrue(grey)
        self.assertEqual({len(x) for x, _y in grey}, {11})
        self.assertEqual(len(grey) % 2, 0)
