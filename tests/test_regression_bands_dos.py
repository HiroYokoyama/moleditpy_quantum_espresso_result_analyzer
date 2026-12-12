"""
tests/test_regression_bands_dos.py

Regressions in the Bands and DOS windows and the k-path labels: corners found
in rounded coordinates, jumps of the path, the DOS grid and its electron
count, two Fermi energies, non-finite k points and eigenvalues, comments in
the input's K_POINTS block, and the names of ibrav -3.
"""

import copy
import math
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
from _parser_loader import load_standalone_parser

P = load_standalone_parser("qe_regression_bands_dos_parser")
K = gui_harness.load_isolated("klabels")
BANDS = gui_harness.load_isolated("bands_analysis")
DOS = gui_harness.load_isolated("dos_analysis")
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")

GAMMA = (0.0, 0.0, 0.0)
#: bcc (ibrav 3) Γ-H-N-Γ-P in 2pi/alat.
BCC_PATH = [GAMMA, (0.0, 0.0, 1.0), (0.5, 0.5, 0.0), GAMMA, (0.5, 0.5, 0.5)]
BCC_COUNTS = [30, 21, 21, 26]
BCC_AXES = [[0.5, 0.5, 0.5], [-0.5, 0.5, 0.5], [-0.5, -0.5, 0.5]]
#: Hexagonal (ibrav 4, alat = a) Γ-M-K-Γ.
_S3 = math.sqrt(3.0)
HEX_PATH = [GAMMA, (0.5, 0.5 / _S3, 0.0), (1 / 3, 1 / _S3, 0.0), GAMMA]
HEX_COUNTS = [30, 21, 21]
HEX_AXES = [[1.0, 0.0, 0.0], [-0.5, _S3 / 2, 0.0], [0.0, 0.0, 1.6]]
#: fcc (ibrav 2) Γ-X-U|K-Γ, with a jump from U to K.
FCC_AXES = [[-0.5, 0.0, 0.5], [0.0, 0.5, 0.5], [-0.5, 0.5, 0.0]]
FCC_INPUT = """&control
  calculation = 'bands'
/
K_POINTS tpiba_b
! the path, with a jump from U to K
5

  0.0  0.0  0.0  8 ! G
# X is the zone face
  0.0  1.0  0.0  4 ! X
  0.25 1.0  0.25 1 ! U
  0.75 0.75 0.0  9 ! K
  0.0  0.0  0.0  1 ! G
"""


def parsed(name):
    parser = P.QEParser()
    with open(os.path.join(SAMPLES, name), encoding="utf-8") as f:
        parser.load_from_memory(f.read(), name)
    return parser.data


def sample_path(vertices, counts, decimals=4, jumps=()):
    """The k points of a ``*_b`` path, rounded as pw.x prints them."""
    out = []
    for n, ((a, b), count) in enumerate(zip(zip(vertices, vertices[1:]), counts)):
        steps = 1 if n in jumps else count
        for i in range(steps):
            t = i / steps
            out.append([round(x + (y - x) * t, decimals) for x, y in zip(a, b)])
    out.append([round(v, decimals) for v in vertices[-1]])
    return out


def corner_indices(counts, jumps=()):
    out = [0]
    for n, count in enumerate(counts):
        out.append(out[-1] + (1 if n in jumps else count))
    return out


def path_length(vertices, jumps=()):
    return sum(
        math.dist(a, b)
        for n, (a, b) in enumerate(zip(vertices, vertices[1:]))
        if n not in jumps
    )


def bands_data(vertices, counts, ibrav, axes, jumps=(), with_list=True):
    """A bands run along *vertices*: 4-decimal listing, 7-decimal k-point list."""
    coarse = sample_path(vertices, counts, 4, jumps)
    fine = sample_path(vertices, counts, 7, jumps)
    alat_bohr = 10.0
    alat = alat_bohr * K.BOHR_TO_ANGSTROM
    return {
        "calculation": "bands",
        "settings": [["Bravais-lattice index", str(ibrav)]],
        "lattice": [[v * alat for v in row] for row in axes],
        "alat_bohr": alat_bohr,
        "input_file": None,
        "fermi_energy_ev": None,
        "fermi_energies_ev": None,
        "homo_ev": None,
        "lumo_ev": None,
        "bands": {
            "kpoints": coarse,
            "eigenvalues": {
                "none": [[-5.0 + 0.1 * i, 1.0 + 0.05 * i] for i in range(len(coarse))]
            },
        },
        "kpoint_list": (
            [{"k": k, "weight": 1.0 / len(fine)} for k in fine] if with_list else []
        ),
    }


def tick_labels(dialog):
    return [t.get_text() for t in dialog.ax.get_xticklabels()]


def band_lines(dialog):
    return [line for line in dialog.ax.get_lines() if line.get_marker() == "o"]


class TestCornersOfRoundedPaths(unittest.TestCase):
    """Four-decimal coordinates made corners of straight stretches."""

    def test_bcc_path_has_only_its_corners(self):
        kp = sample_path(BCC_PATH, BCC_COUNTS)
        self.assertEqual(K.path_vertices(kp), corner_indices(BCC_COUNTS))

    def test_hexagonal_path_has_only_its_corners(self):
        kp = sample_path(HEX_PATH, HEX_COUNTS)
        self.assertEqual(K.path_vertices(kp), corner_indices(HEX_COUNTS))

    def test_dense_rounded_path(self):
        counts = [100, 70, 70]
        kp = sample_path(HEX_PATH, counts)
        self.assertEqual(K.path_vertices(kp), corner_indices(counts))

    def test_seven_decimal_list_is_used_when_it_matches(self):
        data = bands_data(HEX_PATH, HEX_COUNTS, 4, HEX_AXES)
        points, precision = K.path_kpoints(data)
        self.assertEqual(points, [p["k"] for p in data["kpoint_list"]])
        self.assertEqual(precision, K.LIST_PRECISION)
        # A list of another length (an SCF grid) is not the path.
        data["kpoint_list"] = data["kpoint_list"][:-1]
        points, precision = K.path_kpoints(data)
        self.assertEqual(points, data["bands"]["kpoints"])
        self.assertEqual(precision, K.LISTING_PRECISION)

    def test_bcc_window_names_only_the_corners(self):
        dialog = BANDS.BandsDialog(None, bands_data(BCC_PATH, BCC_COUNTS, 3, BCC_AXES))
        self.assertEqual(tick_labels(dialog), ["Γ", "H", "N", "Γ", "P"])

    def test_hexagonal_window_and_its_path_length(self):
        dialog = BANDS.BandsDialog(None, bands_data(HEX_PATH, HEX_COUNTS, 4, HEX_AXES))
        self.assertEqual(len(tick_labels(dialog)), 4)
        xs = band_lines(dialog)[0].get_xdata()
        # Measured on the seven-decimal points, not the four-decimal ones.
        self.assertAlmostEqual(xs[-1], path_length(HEX_PATH), delta=1e-6)


class TestPathJumps(unittest.TestCase):
    """A weight of 1 in a ``*_b`` path is a jump: no distance, no line, U|K."""

    def setUp(self):
        self.vertices = [
            GAMMA,
            (0.0, 1.0, 0.0),
            (0.25, 1.0, 0.25),
            (0.75, 0.75, 0.0),
            GAMMA,
        ]
        self.counts = [8, 4, 1, 9]
        self.data = bands_data(self.vertices, self.counts, 2, FCC_AXES, jumps=(2,))
        self.n_k = len(self.data["bands"]["kpoints"])
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)

    def write(self, name, text):
        path = os.path.join(self.tmp.name, name)
        with open(path, "w", encoding="utf-8") as f:
            f.write(text)
        return path

    def test_input_path_marks_the_jump(self):
        path = K.read_input_path(self.write("fcc.in", FCC_INPUT), self.n_k)
        self.assertEqual(path["jumps"], {12})
        self.assertEqual(path["labels"][12], "U")
        self.assertEqual(path["labels"][13], "K")

    def test_no_distance_across_a_jump(self):
        kp = [[0, 0, 0], [1, 0, 0], [5, 5, 5], [5, 5, 6]]
        self.assertEqual(BANDS.path_distances(kp, {1}), [0.0, 1.0, 1.0, 2.0])

    def test_lines_are_cut_at_a_jump(self):
        pieces = BANDS.split_at_jumps([0, 1, 1, 2], ["a", "b", "c", "d"], {1})
        self.assertEqual(pieces, [([0, 1], ["a", "b"]), ([1, 2], ["c", "d"])])

    def check_window(self, dialog):
        self.assertEqual(tick_labels(dialog), ["Γ", "X", "U|K", "Γ"])
        lines = band_lines(dialog)
        # Two bands, each in two pieces that meet at one x.
        self.assertEqual(len(lines), 4)
        self.assertEqual(lines[0].get_xdata()[-1], lines[1].get_xdata()[0])
        self.assertAlmostEqual(
            lines[1].get_xdata()[-1],
            path_length(self.vertices, jumps=(2,)),
            delta=1e-6,
        )

    def test_window_with_the_input(self):
        out = self.write("fcc.out", "")
        self.write("fcc.in", FCC_INPUT)
        self.check_window(BANDS.BandsDialog(None, self.data, out))

    def test_window_without_the_input_finds_the_jump(self):
        self.check_window(BANDS.BandsDialog(None, self.data, None))


CUBIC_AXES = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
#: G-X-W-L with a real segment of one step from X to W.
ONE_STEP_INPUT = """&control
  calculation = 'bands'
/
K_POINTS tpiba_b
4
 0.0 0.0 0.0 4 ! G
 1.0 0.0 0.0 1 ! X
 1.0 0.5 0.0 4 ! W
 0.5 0.5 0.5 1 ! L
"""
#: X'-G-X on one straight line; G is named but is no corner.
STRAIGHT_INPUT = """&control
  calculation = 'bands'
/
K_POINTS tpiba_b
3
 -0.5 0.0 0.0 5 ! X'
 0.0 0.0 0.0 5 ! G
 0.5 0.0 0.0 1 ! X
"""


class TestShortSegmentsAndNamedPoints(unittest.TestCase):
    """A weight of 1 before a short step is a segment, and named points are ticks."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)

    def dialog(self, name, text, vertices, counts):
        data = bands_data(vertices, counts, 1, CUBIC_AXES)
        out = os.path.join(self.tmp.name, name + ".out")
        with open(out, "w", encoding="utf-8") as f:
            f.write("")
        with open(os.path.join(self.tmp.name, name + ".in"), "w", encoding="utf-8") as f:
            f.write(text)
        return BANDS.BandsDialog(None, data, out)

    def test_one_step_segment_keeps_its_length(self):
        vertices = [GAMMA, (1.0, 0.0, 0.0), (1.0, 0.5, 0.0), (0.5, 0.5, 0.5)]
        dialog = self.dialog("one_step", ONE_STEP_INPUT, vertices, [4, 1, 4])
        self.assertEqual(dialog.jumps, set())
        self.assertEqual(tick_labels(dialog), ["Γ", "X", "W", "L"])
        lines = band_lines(dialog)
        # One unbroken line per band, as long as the whole path.
        self.assertEqual(len(lines), 2)
        self.assertAlmostEqual(
            lines[0].get_xdata()[-1], path_length(vertices), delta=1e-6
        )

    def test_named_point_on_a_straight_line_is_a_tick(self):
        vertices = [(-0.5, 0.0, 0.0), GAMMA, (0.5, 0.0, 0.0)]
        dialog = self.dialog("straight", STRAIGHT_INPUT, vertices, [5, 5])
        self.assertEqual(tick_labels(dialog), ["X'", "Γ", "X"])

    def test_long_jumps_keeps_only_long_steps(self):
        kp = [[0, 0, 0], [0.25, 0, 0], [0.5, 0, 0], [0.75, 0, 0], [5, 5, 5], [5, 5, 5.25]]
        self.assertEqual(K.long_jumps(kp, {2, 3}), {3})
        self.assertEqual(K.long_jumps(kp, set()), set())

    def test_real_jump_is_still_a_jump(self):
        # The fcc path's U|K row is a weight of 1 before a long step.
        data = bands_data(
            [GAMMA, (0.0, 1.0, 0.0), (0.25, 1.0, 0.25), (0.75, 0.75, 0.0), GAMMA],
            [8, 4, 1, 9],
            2,
            FCC_AXES,
            jumps=(2,),
        )
        out = os.path.join(self.tmp.name, "fcc.out")
        with open(out, "w", encoding="utf-8") as f:
            f.write("")
        with open(os.path.join(self.tmp.name, "fcc.in"), "w", encoding="utf-8") as f:
            f.write(FCC_INPUT)
        self.assertEqual(BANDS.BandsDialog(None, data, out).jumps, {12})


class TestDOSGrid(unittest.TestCase):
    def test_step_resolves_the_broadening(self):
        data = parsed("si_scf.out")
        for sigma in (0.01, 0.05, 0.2):
            grid = DOS.energy_grid(data, sigma)
            self.assertLessEqual(grid[1] - grid[0], sigma / 5 + 1e-12)

    def test_point_count_is_capped(self):
        data = parsed("si_scf.out")
        data["bands"]["eigenvalues"]["none"][0][0] = -2000.0
        self.assertEqual(len(DOS.energy_grid(data, 0.01)), DOS.MAX_POINTS)

    def test_narrow_peak_keeps_its_height(self):
        data = {
            "bands": {"eigenvalues": {"none": [[0.0, 100.0]]}},
            "kpoint_list": [{"k": [0, 0, 0], "weight": 2.0}],
        }
        sigma = 0.01
        grid = DOS.energy_grid(data, sigma)
        peak = max(DOS.gaussian_dos(data, grid, sigma)["none"])
        self.assertAlmostEqual(peak, 2.0 / (sigma * math.sqrt(2 * math.pi)), delta=1.0)

    def test_states_below_is_exact(self):
        data = parsed("si_scf.out")
        sigma = 0.05
        levels, _what = DOS.count_levels(data, sigma)
        self.assertAlmostEqual(
            DOS.states_below(data, levels, sigma)["none"], 8.0, places=4
        )
        # Half of a level is below it.
        data = {
            "bands": {"eigenvalues": {"none": [[1.0]]}},
            "kpoint_list": [{"k": [0, 0, 0], "weight": 2.0}],
        }
        self.assertAlmostEqual(DOS.states_below(data, {"none": 1.0}, 0.3)["none"], 1.0)

    def test_insulator_counts_up_to_midgap(self):
        data = parsed("si_scf.out")
        data["lumo_ev"] = data["homo_ev"] + 0.6
        dialog = DOS.DOSDialog(None, data)
        dialog.spin_sigma.setValue(0.05)
        dialog.update_plot()
        text = dialog.lbl_info.text()
        self.assertIn("States below midgap", text)
        self.assertIn(": 8.00 ", text)

    def test_insulator_without_lowest_unoccupied_level(self):
        dialog = DOS.DOSDialog(None, parsed("si_scf.out"))
        dialog.spin_sigma.setValue(0.05)
        dialog.update_plot()
        text = dialog.lbl_info.text()
        self.assertIn("above the highest occupied level", text)
        self.assertIn(": 8.00 ", text)


class TestTwoFermiEnergies(unittest.TestCase):
    """A spin-polarized metal with a Fermi energy for each spin."""

    def setUp(self):
        self.data = parsed("fe_scf.out")
        self.data["fermi_energy_ev"] = None
        self.data["fermi_energies_ev"] = [13.5, 13.1]

    def test_levels_per_channel(self):
        levels, name = BANDS.reference_levels(self.data)
        self.assertEqual(levels, {"up": 13.5, "down": 13.1})
        self.assertIn("each spin", name)

    def test_bands_window_shifts_each_spin(self):
        dialog = BANDS.BandsDialog(None, self.data)
        self.assertTrue(dialog.chk_shift.isEnabled())
        self.assertTrue(dialog.chk_shift.isChecked())
        series = BANDS.band_series(self.data["bands"], False, dialog._shift())
        up = self.data["bands"]["eigenvalues"]["up"][0][0]
        down = self.data["bands"]["eigenvalues"]["down"][0][0]
        self.assertAlmostEqual(series["up"][1][0][0], up - 13.5)
        self.assertAlmostEqual(series["down"][1][0][0], down - 13.1)
        zero_lines = [
            line
            for line in dialog.ax.get_lines()
            if line.get_linestyle() == ":" and list(line.get_ydata()) == [0, 0]
        ]
        self.assertEqual(len(zero_lines), 1)

    def test_dos_window_counts_each_spin(self):
        dialog = DOS.DOSDialog(None, self.data)
        text = dialog.lbl_info.text()
        self.assertTrue(text.startswith("States below the Fermi energy of each spin: "))
        counts = text.split(": ")[1].split(" (")[0]
        self.assertTrue(counts.startswith("spin up "))
        parts, total = counts.split(" = ")
        up, down = (float(v.split()[-1]) for v in parts.split(" + "))
        self.assertIn("spin down", parts)
        self.assertAlmostEqual(up + down, float(total), delta=0.01)
        self.assertAlmostEqual(up + down, 8.0, delta=0.5)


class TestNonFinite(unittest.TestCase):
    def test_nan_k_point_does_not_break_the_window(self):
        data = bands_data(BCC_PATH, BCC_COUNTS, 3, BCC_AXES, with_list=False)
        data["bands"]["kpoints"][5] = [math.nan, 0.0, 0.0]
        xs = BANDS.path_distances(data["bands"]["kpoints"])
        self.assertTrue(all(math.isfinite(x) for x in xs))
        self.assertEqual(xs[5], xs[4])
        dialog = BANDS.BandsDialog(None, data)
        low, high = dialog.ax.get_xlim()
        self.assertTrue(math.isfinite(low) and math.isfinite(high))
        self.assertEqual(tick_labels(dialog), ["Γ", "H", "N", "Γ", "P"])

    def test_listing_nan_replaced_by_the_list(self):
        data = bands_data(BCC_PATH, BCC_COUNTS, 3, BCC_AXES)
        # Only the field that overflowed is lost; the others still agree.
        data["bands"]["kpoints"][5][0] = math.nan
        points, _precision = K.path_kpoints(data)
        self.assertEqual(points[5], data["kpoint_list"][5]["k"])

    def test_all_eigenvalues_nan(self):
        data = copy.deepcopy(parsed("si_scf.out"))
        data["bands"]["eigenvalues"]["none"] = [
            [math.nan] * len(row) for row in data["bands"]["eigenvalues"]["none"]
        ]
        self.assertEqual(DOS.energy_grid(data, 0.2), [])
        dialog = DOS.DOSDialog(None, data)
        self.assertIn("No finite eigenvalues", dialog.lbl_info.text())


class TestInputBlockComments(unittest.TestCase):
    def test_comment_and_blank_lines_inside_the_block(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "fcc.in")
            with open(path, "w", encoding="utf-8") as f:
                f.write(FCC_INPUT)
            labels = K.read_input_labels(path, 23)
        self.assertEqual(labels, {0: "Γ", 8: "X", 12: "U", 13: "K", 22: "Γ"})


class TestBccAlternateAxes(unittest.TestCase):
    def test_ibrav_minus_three_has_bcc_names(self):
        axes = [[-0.5, 0.5, 0.5], [0.5, -0.5, 0.5], [0.5, 0.5, -0.5]]
        for k, name in (
            ((0.0, 0.0, 1.0), "H"),
            ((0.5, 0.5, 0.0), "N"),
            ((0.5, 0.5, 0.5), "P"),
            ((0.0, 0.0, 0.0), "Γ"),
        ):
            with self.subTest(k=k):
                self.assertEqual(K.cubic_name(k, -3, axes), name)


if __name__ == "__main__":
    unittest.main()
