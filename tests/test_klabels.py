"""K-point labels for the band-structure path: corners, cubic names, input comments."""

import importlib.util
import os
import sys
import tempfile
import types
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from _parser_loader import load_standalone_parser  # noqa: E402

# A throwaway package over the source directory, so klabels' relative import
# of the constants resolves without running the package __init__ (Qt).
_pkg = types.ModuleType("qe_klabels_pkg")
_pkg.__path__ = [os.path.join(HERE, "..", "quantum_espresso_result_analyzer")]
sys.modules["qe_klabels_pkg"] = _pkg
_spec = importlib.util.spec_from_file_location(
    "qe_klabels_pkg.klabels",
    os.path.join(HERE, "..", "quantum_espresso_result_analyzer", "klabels.py"),
)
K = importlib.util.module_from_spec(_spec)
sys.modules["qe_klabels_pkg.klabels"] = K
_spec.loader.exec_module(K)

P = load_standalone_parser("qe_klabels_parser")
SAMPLES = os.path.join(HERE, "sample_outputs")


def parsed(name):
    parser = P.QEParser()
    with open(os.path.join(SAMPLES, name), encoding="utf-8") as f:
        parser.load_from_memory(f.read(), name)
    return parser


FCC = [[-0.5, 0.0, 0.5], [0.0, 0.5, 0.5], [-0.5, 0.5, 0.0]]  # pw.x ibrav=2 axes / alat


class TestPathVertices(unittest.TestCase):
    def test_corners(self):
        kp = [[0, 0, 0], [1, 0, 0], [2, 0, 0], [2, 1, 0], [2, 2, 0], [2, 2, 1]]
        self.assertEqual(K.path_vertices(kp), [0, 2, 4, 5])

    def test_short_paths(self):
        self.assertEqual(K.path_vertices([]), [])
        self.assertEqual(K.path_vertices([[0, 0, 0]]), [0])
        self.assertEqual(K.path_vertices([[0, 0, 0], [1, 0, 0]]), [0, 1])

    def test_repeated_point_is_a_corner(self):
        kp = [[0, 0, 0], [1, 0, 0], [1, 0, 0], [2, 0, 0]]
        self.assertIn(1, K.path_vertices(kp))


class TestCubicNames(unittest.TestCase):
    def test_fcc_points(self):
        for k, name in (
            ((0, 0, 0), K.GAMMA),
            ((0.5, 0.5, 0.5), "L"),
            ((-0.5, 0.5, -0.5), "L"),
            ((1, 0, 0), "X"),
            ((0, 0, -1), "X"),
            ((1, 0.5, 0), "W"),
            ((0.75, 0.75, 0), "K"),
            ((0.25, 1, 0.25), "U"),
        ):
            with self.subTest(k=k):
                self.assertEqual(K.cubic_name(k, 2, FCC), name)

    def test_fcc_translation_equivalent(self):
        # (1, 1, 0) is X shifted by the reciprocal vector (1, 1, 1) - (0, 0, 1).
        self.assertEqual(K.cubic_name((1, 1, 0), 2, FCC), "X")
        # Gamma of the next zone.
        self.assertEqual(K.cubic_name((1, 1, 1), 2, FCC), K.GAMMA)

    def test_sc_and_bcc(self):
        sc = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
        self.assertEqual(K.cubic_name((0.5, 0.5, 0.5), 1, sc), "R")
        self.assertEqual(K.cubic_name((0.5, 0, 0), 1, sc), "X")
        bcc = [[0.5, 0.5, 0.5], [-0.5, 0.5, 0.5], [-0.5, -0.5, 0.5]]
        self.assertEqual(K.cubic_name((0, 0, 1), 3, bcc), "H")
        self.assertEqual(K.cubic_name((0.5, 0.5, 0.5), 3, bcc), "P")
        self.assertEqual(K.cubic_name((0.5, 0, 0.5), 3, bcc), "N")

    def test_other_lattices_only_gamma(self):
        hexagonal = [[1, 0, 0], [-0.5, 0.866025, 0], [0, 0, 1.6]]
        self.assertEqual(K.cubic_name((0, 0, 0), 4, hexagonal), K.GAMMA)
        self.assertIsNone(K.cubic_name((0.5, 0.2, 0), 4, hexagonal))
        self.assertIsNone(K.cubic_name((0.5, 0.5, 0.5), 2, None))


class TestInputLabels(unittest.TestCase):
    def _write(self, text):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        path = os.path.join(tmp.name, "run.in")
        with open(path, "w", encoding="utf-8") as f:
            f.write(text)
        return path

    def test_labels_land_on_the_corner_indices(self):
        path = self._write(
            "&control\n/\nK_POINTS {tpiba_b}\n 4\n"
            " 0.5 0.5 0.5 10 ! L\n 0 0 0 10 ! G\n 1 0 0 5 !X\n 1 0.5 0 1 # W\n"
        )
        self.assertEqual(
            K.read_input_labels(path, 26), {0: "L", 10: K.GAMMA, 20: "X", 25: "W"}
        )

    def test_mismatch_and_other_blocks(self):
        path = self._write("K_POINTS tpiba_b\n 2\n 0 0 0 10 ! G\n 1 0 0 1 ! X\n")
        self.assertEqual(K.read_input_labels(path, 11), {0: K.GAMMA, 10: "X"})
        self.assertEqual(K.read_input_labels(path, 12), {})
        auto = self._write("K_POINTS automatic\n 4 4 4 1 1 1\n")
        self.assertEqual(K.read_input_labels(auto, 10), {})
        self.assertEqual(K.read_input_labels(os.path.join(SAMPLES, "nope.in"), 3), {})

    def test_sample_without_comments(self):
        self.assertEqual(
            K.read_input_labels(os.path.join(SAMPLES, "si_bands.in"), 26), {}
        )

    def test_candidates(self):
        self.assertEqual(
            K.input_candidates(os.path.join("d", "si.out")),
            [os.path.join("d", "si" + e) for e in (".in", ".pwi", ".inp")],
        )
        self.assertEqual(K.input_candidates(None), [])

    def test_the_name_pw_x_prints_comes_first(self):
        out = os.path.join("runs", "job.out")
        self.assertEqual(
            K.input_candidates(out, "pw.si.in")[:2],
            [os.path.join("runs", "pw.si.in"), os.path.join("runs", "job.in")],
        )
        absolute = os.path.abspath(os.path.join("elsewhere", "si.in"))
        self.assertEqual(K.input_candidates(out, absolute)[0], absolute)

    def test_parser_reads_the_input_name(self):
        self.assertEqual(parsed("si_bands.out").data["input_file"], "si_bands.in")


class TestVertexLabels(unittest.TestCase):
    def setUp(self):
        self.data = parsed("si_bands.out").data
        self.kp = self.data["bands"]["kpoints"]
        self.vertices = K.path_vertices(self.kp)

    def test_si_bands_path(self):
        self.assertEqual(self.vertices, [0, 10, 20, 25])
        self.assertEqual(K.bravais_index(self.data), 2)
        labels = K.vertex_labels(
            self.kp,
            self.vertices,
            "names",
            None,
            K.bravais_index(self.data),
            K.axes_in_alat(self.data),
        )
        self.assertEqual(labels, {0: "L", 10: K.GAMMA, 20: "X", 25: "W"})

    def test_input_names_win_and_modes(self):
        ibrav, axes = K.bravais_index(self.data), K.axes_in_alat(self.data)
        labels = K.vertex_labels(
            self.kp, self.vertices, "names", {20: "Xp"}, ibrav, axes
        )
        self.assertEqual(labels[20], "Xp")
        coords = K.vertex_labels(
            self.kp, self.vertices, "coordinates", None, ibrav, axes
        )
        self.assertEqual(coords[0], "(0.5, 0.5, 0.5)")
        self.assertEqual(K.vertex_labels(self.kp, self.vertices, "none"), {})
        unknown = K.vertex_labels(self.kp, self.vertices, "names", None, 0, axes)
        self.assertEqual(unknown[10], K.GAMMA)
        self.assertEqual(unknown[0], "(0.5, 0.5, 0.5)")

    def test_merged_ticks(self):
        xs = [0.0, 1.0, 1.0, 2.0]
        self.assertEqual(
            K.merged_ticks(xs, {0: "A", 1: "K", 2: "U", 3: "B"}),
            [(0.0, "A"), (1.0, "K|U"), (2.0, "B")],
        )

    def test_clean_label(self):
        for raw in ("G", "Gamma", "$\\Gamma$", " gamma "):
            self.assertEqual(K.clean_label(raw), K.GAMMA)
        self.assertEqual(K.clean_label(" X "), "X")


if __name__ == "__main__":
    unittest.main()
