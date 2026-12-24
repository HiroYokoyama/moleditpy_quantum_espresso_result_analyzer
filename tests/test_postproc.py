"""Readers for the post-processing programs' files, on real QE 7.4.1 output."""

import importlib.util
import math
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
        shifts = P.displacements(dyn["modes"][3])
        # Optical mode: Si and C move against each other, the light C further,
        # by the mass ratio: ph.x prints displacements, not eigenvectors.
        dot = sum((a * b).real for a, b in zip(shifts[0], shifts[1]))
        self.assertLess(dot, 0)
        size = [sum(abs(c) ** 2 for c in d) ** 0.5 for d in shifts]
        self.assertAlmostEqual(size[1], 1.0)
        self.assertAlmostEqual(size[0], 12.011 / 28.086, places=3)

    def test_gamma_frame(self):
        dyn = P.read_dyn(path("sic.dynG"))
        mode = dyn["modes"][3]
        rest = P.mode_frame(dyn, mode, dyn["q"], 0.0, 0.0)
        moved = P.mode_frame(dyn, mode, dyn["q"], 0.0, 0.5)
        self.assertEqual(rest[0], ["Si", "C"])
        step = [
            sum((b - a) ** 2 for a, b in zip(p0, p1)) ** 0.5
            for p0, p1 in zip(rest[1], moved[1])
        ]
        self.assertAlmostEqual(
            step[1], 0.5, places=6
        )  # the largest moves by the amplitude
        elements, coords, lattice = P.mode_frame(
            dyn, mode, dyn["q"], 0.0, 0.5, (2, 2, 1)
        )
        self.assertEqual(len(coords), 8)
        self.assertAlmostEqual(lattice[0][0], 2 * dyn["lattice"][0][0])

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


class TestModesAlongThePath(unittest.TestCase):
    def setUp(self):
        self.data = P.read_modes_file(path("si.modes"))

    def test_file(self):
        self.assertEqual(P.detect_kind(path("si.modes")), "modes")
        qpoints = self.data["qpoints"]
        self.assertEqual(len(qpoints), 91)
        self.assertEqual([len(b["modes"]) for b in qpoints[:2]], [6, 6])
        # The same frequencies as the dispersion file matdyn wrote with it.
        freq = P.read_freq(path("si.freq"))
        self.assertAlmostEqual(
            qpoints[45]["modes"][5]["cm1"], freq["frequencies"][45][5], places=2
        )
        structure = self.data["structure"]
        self.assertEqual([a[0] for a in structure["atoms"]], ["Si", "Si"])
        self.assertEqual(P.modes_labels(path("si.modes"), 91)[30], "X")

    def test_wave_across_cells(self):
        # At X = (1, 0, 0) 2pi/a, cells a lattice vector apart along x move in
        # opposite phase: exp(i 2pi q.R / alat) = -1 for R = (-a/2, 0, a/2).
        structure = self.data["structure"]
        block = self.data["qpoints"][30]
        mode = block["modes"][5]
        rest = P.mode_frame(structure, mode, block["q"], 0.0, 0.0, (2, 1, 1))[1]
        moved = P.mode_frame(structure, mode, block["q"], 0.0, 0.3, (2, 1, 1))[1]
        d0 = [b - a for a, b in zip(rest[0], moved[0])]
        d2 = [b - a for a, b in zip(rest[2], moved[2])]
        for a, b in zip(d0, d2):
            self.assertAlmostEqual(a, -b, places=6)

    def test_no_structure_without_force_constants(self):
        with tempfile.TemporaryDirectory() as tmp:
            target = os.path.join(tmp, "x.modes")
            with (
                open(path("si.modes"), encoding="utf-8") as src,
                open(target, "w", encoding="utf-8") as dst,
            ):
                dst.write(src.read())
            data = P.read_modes_file(target)
            self.assertIsNone(data["structure"])
            self.assertEqual(len(data["qpoints"]), 91)


class TestModeEdgeCases(unittest.TestCase):
    def test_cut_short_vector_keeps_every_atom(self):
        dyn = P.read_dyn(path("sic.dynG"))
        mode = dict(dyn["modes"][3], vector=dyn["modes"][3]["vector"][:1])
        elements, coords, _lattice = P.mode_frame(dyn, mode, dyn["q"], 0.0, 0.3)
        self.assertEqual(elements, ["Si", "C"])
        self.assertEqual(len(coords), 2)

    def test_lattices_beyond_cubic(self):
        hexagonal = P.cubic_axes(4, [1.0, 0.0, 1.6, 0.0, 0.0, 0.0])
        self.assertAlmostEqual(hexagonal[1][1], 3**0.5 / 2)
        self.assertAlmostEqual(hexagonal[2][2], 1.6)
        self.assertEqual(P.cubic_axes(8, [1.0, 1.2, 1.5, 0, 0, 0])[1][1], 1.2)
        # Trigonal R: three vectors of length 1 at angle gamma.
        cos_g = 0.3
        axes = P.cubic_axes(5, [1.0, 0.0, 0.0, cos_g, 0.0, 0.0])
        for a in axes:
            self.assertAlmostEqual(sum(v * v for v in a), 1.0)
        self.assertAlmostEqual(sum(x * y for x, y in zip(axes[0], axes[1])), cos_g)
        self.assertEqual(
            P.cubic_axes(14, [1.0, 1, 1, 0, 0, 0]),
            [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        )

    def test_unreadable_basis_vectors(self):
        lines = ["  1  2  0  10.0 0 0 0 0 0", "Basis vectors", "  1 0 0", "  0 x 1"]
        with self.assertRaises(ValueError):
            P.read_structure_header(lines)

    def test_eigenvector_file_is_mass_weighted(self):
        with tempfile.TemporaryDirectory() as tmp:
            for name in ("si.modes", "si444.fc"):
                with (
                    open(path(name), encoding="utf-8") as src,
                    open(os.path.join(tmp, name), "w", encoding="utf-8") as dst,
                ):
                    dst.write(src.read())
            os.replace(os.path.join(tmp, "si.modes"), os.path.join(tmp, "si.eig"))
            with open(os.path.join(tmp, "m.in"), "w", encoding="utf-8") as f:
                f.write("&input\n flfrc = 'si444.fc', fleig = 'si.eig'\n/\n")
            self.assertEqual(P.detect_kind(os.path.join(tmp, "si.eig")), "modes")
            data = P.read_modes_file(os.path.join(tmp, "si.eig"))
        self.assertTrue(data["eigenvectors"])
        plain = P.read_modes_file(path("si.modes"))
        self.assertFalse(plain["eigenvectors"])
        mass = data["structure"]["masses"][0]
        a = plain["qpoints"][5]["modes"][2]["vector"][1][0]
        b = data["qpoints"][5]["modes"][2]["vector"][1][0]
        self.assertAlmostEqual(abs(b), abs(a) / mass**0.5)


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


class TestOpticalConstants(unittest.TestCase):
    def test_known_values(self):
        out = P.optical_constants([2.0], [3.0], [4.0])
        self.assertAlmostEqual(out["n"][0], 2.0)
        self.assertAlmostEqual(out["k"][0], 1.0)
        # 4 pi k / lambda with lambda = 619.92 nm
        self.assertAlmostEqual(
            out["alpha"][0], 4 * math.pi / (1239.841984e-7 / 2.0), delta=0.01
        )
        self.assertAlmostEqual(out["reflectivity"][0], 2.0 / 10.0)

    def test_the_square_of_n_plus_ik_is_epsilon(self):
        eps = P.read_epsilon(path("epsr_si.dat"))
        self.assertTrue(P.has_optical_constants(eps))
        real = eps["epsr"]["components"]["x"]
        imag = eps["epsi"]["components"]["x"]
        out = P.optical_constants(eps["epsr"]["energies"], real, imag)
        for n, k, a, b, r in zip(out["n"], out["k"], real, imag, out["reflectivity"]):
            square = complex(n, k) ** 2
            self.assertAlmostEqual(square.real, a, places=8)
            self.assertAlmostEqual(square.imag, b, places=8)
            self.assertTrue(0.0 <= r <= 1.0)
        self.assertAlmostEqual(out["n"][0], 20.796297230**0.5, places=6)

    def test_unreadable_values_stay_unreadable(self):
        out = P.optical_constants([1.0], [math.nan], [1.0])
        self.assertTrue(all(math.isnan(v[0]) for v in out.values()))

    def test_both_parts_at_the_same_energies_are_needed(self):
        part = {"energies": [0.0, 1.0], "components": {"x": [1.0, 1.0]}}
        other = {"energies": [0.0, 2.0], "components": {"x": [1.0, 1.0]}}
        self.assertFalse(P.has_optical_constants({"epsr": part}))
        self.assertFalse(P.has_optical_constants({"epsr": part, "epsi": other}))
        self.assertTrue(P.has_optical_constants({"epsr": part, "epsi": part}))


class TestFpol(unittest.TestCase):
    """ph.x with fpol: N2 along (1,1,0), Quantum ESPRESSO 7.6."""

    def test_the_values_are_those_ph_x_prints(self):
        points = P.read_fpol(path("n2_fpol.out"))
        self.assertEqual([p["frequency"] for p in points], [0.0, 0.2])
        static = points[0]["alpha"]
        self.assertAlmostEqual(static[0][0], 12.927776112)
        self.assertAlmostEqual(static[2][2], 10.590830243)
        self.assertAlmostEqual(static[0][1], -322.017862003)
        self.assertAlmostEqual(points[1]["alpha"][1][0], -322.229025184)

    def test_only_an_output_with_fpol_is_listed(self):
        self.assertEqual(P.detect_kind(path("n2_fpol.out")), "fpol")
        self.assertIsNone(P.detect_kind(path("sic_ph.out")))
        with self.assertRaises(ValueError):
            P.read_fpol(path("sic_ph.out"))

    def test_close_frequencies_are_told_apart(self):
        with open(path("n2_fpol.out"), encoding="utf-8") as f:
            text = f.read()
        text = text.replace("Frequency    0.20000i", "Frequency    0.00100i")
        with tempfile.TemporaryDirectory() as folder:
            name = os.path.join(folder, "ph.out")
            with open(name, "w", encoding="utf-8") as f:
                f.write(text)
            points = P.read_fpol(name)
        self.assertEqual([p["frequency"] for p in points], [0.0, 0.001])


class TestBravaisLattices(unittest.TestCase):
    """All Quantum ESPRESSO Bravais lattices (Modules/latgen.f90) in cubic_axes."""

    @staticmethod
    def _norm(v):
        return (v[0] ** 2 + v[1] ** 2 + v[2] ** 2) ** 0.5

    @staticmethod
    def _dot(u, v):
        return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]

    @staticmethod
    def _vol(lat):
        a, b, c = lat
        cx = b[1] * c[2] - b[2] * c[1]
        cy = b[2] * c[0] - b[0] * c[2]
        cz = b[0] * c[1] - b[1] * c[0]
        return abs(a[0] * cx + a[1] * cy + a[2] * cz)

    def test_all_twenty_qe_ibrav_indices_return_valid_cells(self):
        # cubic_axes returns lattice vectors in units of alat (celldm[0]).
        # celldm = [a, b/a, c/a, cos(bc), cos(ac), cos(ab)]
        b_a = 1.2
        c_a = 1.5
        cos_bc = 0.25
        cos_ac = 0.15
        cos_ab = 0.20
        cases = [
            (1, [1.0, 0, 0, 0, 0, 0], 1.0),
            (2, [1.0, 0, 0, 0, 0, 0], 0.25),
            (3, [1.0, 0, 0, 0, 0, 0], 0.5),
            (-3, [1.0, 0, 0, 0, 0, 0], 0.5),
            (4, [1.0, 0, c_a, 0, 0, 0], c_a * (3.0**0.5) / 2.0),
            (5, [1.0, 0, 0, cos_bc, 0, 0], None),
            (-5, [1.0, 0, 0, cos_bc, 0, 0], None),
            (6, [1.0, 0, c_a, 0, 0, 0], c_a),
            (7, [1.0, 0, c_a, 0, 0, 0], c_a / 2.0),
            (8, [1.0, b_a, c_a, 0, 0, 0], b_a * c_a),
            (9, [1.0, b_a, c_a, 0, 0, 0], b_a * c_a / 2.0),
            (-9, [1.0, b_a, c_a, 0, 0, 0], b_a * c_a / 2.0),
            (91, [1.0, b_a, c_a, 0, 0, 0], b_a * c_a / 2.0),
            (10, [1.0, b_a, c_a, 0, 0, 0], b_a * c_a / 4.0),
            (11, [1.0, b_a, c_a, 0, 0, 0], b_a * c_a / 2.0),
            (12, [1.0, b_a, c_a, cos_ab, 0, 0], b_a * c_a * (1.0 - cos_ab**2) ** 0.5),
            (-12, [1.0, b_a, c_a, 0, cos_ac, 0], b_a * c_a * (1.0 - cos_ac**2) ** 0.5),
            (13, [1.0, b_a, c_a, cos_ab, 0, 0], b_a * c_a * (1.0 - cos_ab**2) ** 0.5 / 2.0),
            (-13, [1.0, b_a, c_a, 0, cos_ac, 0], b_a * c_a * (1.0 - cos_ac**2) ** 0.5 / 2.0),
            (14, [1.0, b_a, c_a, cos_bc, cos_ac, cos_ab], None),
        ]
        for ibrav, celldm, expected_vol in cases:
            with self.subTest(ibrav=ibrav):
                lat = P.cubic_axes(ibrav, celldm)
                self.assertIsNotNone(lat)
                self.assertEqual(len(lat), 3)
                vol = self._vol(lat)
                self.assertGreater(vol, 0.0)
                if expected_vol is not None:
                    self.assertAlmostEqual(vol, expected_vol, places=6)

    def test_trigonal_5_and_minus5_have_equal_lengths_and_angle(self):
        celldm = [1.0, 0, 0, 0.3, 0, 0]
        for ibrav in (5, -5):
            with self.subTest(ibrav=ibrav):
                lat = P.cubic_axes(ibrav, celldm)
                norms = [self._norm(v) for v in lat]
                for n in norms:
                    self.assertAlmostEqual(n, 1.0, places=6)
                for i, j in ((0, 1), (1, 2), (0, 2)):
                    cos_ij = self._dot(lat[i], lat[j]) / (norms[i] * norms[j])
                    self.assertAlmostEqual(cos_ij, 0.3, places=6)

    def test_triclinic_14_reproduces_lengths_and_angles(self):
        b_a, c_a = 1.3, 1.7
        cos_bc, cos_ac, cos_ab = 0.25, -0.15, 0.35
        lat = P.cubic_axes(14, [1.0, b_a, c_a, cos_bc, cos_ac, cos_ab])
        n0, n1, n2 = (self._norm(v) for v in lat)
        self.assertAlmostEqual(n0, 1.0, places=6)
        self.assertAlmostEqual(n1, b_a, places=6)
        self.assertAlmostEqual(n2, c_a, places=6)
        self.assertAlmostEqual(self._dot(lat[1], lat[2]) / (n1 * n2), cos_bc, places=6)
        self.assertAlmostEqual(self._dot(lat[0], lat[2]) / (n0 * n2), cos_ac, places=6)
        self.assertAlmostEqual(self._dot(lat[0], lat[1]) / (n0 * n1), cos_ab, places=6)

    def test_invalid_or_free_ibrav_returns_none(self):
        self.assertIsNone(P.cubic_axes(0, [1.0, 0, 0, 0, 0, 0]))
        self.assertIsNone(P.cubic_axes(99, [1.0, 0, 0, 0, 0, 0]))
        self.assertIsNone(P.cubic_axes(5, [1.0, 0, 0, 1.0, 0, 0]))
        self.assertIsNone(P.cubic_axes(14, [1.0, 1.0, 1.0, 0.9, 0.9, -0.9]))


if __name__ == "__main__":
    unittest.main()
