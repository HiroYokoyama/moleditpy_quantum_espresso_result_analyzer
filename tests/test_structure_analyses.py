"""
tests/test_structure_analyses.py

RDF / MSD of an MD run, effective masses at the band edges and the space
group, checked against real pw.x 7.4.1 outputs:

- ``md_liquid_si``: 8 Si atoms, 600 MD steps at 2500 K (svr), liquid;
- ``effmass_si``: Si bands along L-G-X-W with 40-50 points per segment;
- ``volumetric_graphene``: graphene, for a hexagonal space group.

The numbers were cross-checked with ASE (its own parse of the output,
``get_rdf`` and minimum-image unwrapping) and with an independent numpy fit.
"""

import importlib
import math
import os
import sys
import unittest
from unittest.mock import MagicMock, patch

import pytest

np = pytest.importorskip("numpy")

sys.path.insert(0, os.path.dirname(__file__))
from _parser_loader import load_standalone_parser
from _samples import SAMPLES, expanded

P = load_standalone_parser("qe_structure_analyses")
_PKG = P.__name__.rsplit(".", 1)[0]
MS = importlib.import_module(_PKG + ".md_structure")
EM = importlib.import_module(_PKG + ".effective_mass")
KL = importlib.import_module(_PKG + ".klabels")
SY = importlib.import_module(_PKG + ".symmetry")


def parse(path):
    parser = P.QEParser()
    with open(path, encoding="utf-8") as f:
        parser.load_from_memory(f.read(), path)
    return parser.data


def md_steps():
    path = os.path.join(expanded("md_liquid_si"), "si8_md_liquid.out")
    return parse(path)["scan_steps"], path


class TestMDFrames(unittest.TestCase):
    def setUp(self):
        self.steps, self.path = md_steps()

    def test_every_step_is_a_frame(self):
        frames = MS.md_frames(self.steps)
        self.assertEqual(len(frames), 600)
        self.assertTrue(MS.structure_available(self.steps))
        self.assertAlmostEqual(frames[-1][3], 0.5795924, places=6)

    def test_relaxation_is_not_md(self):
        data = parse(os.path.join(SAMPLES, "si_relax_bfgs_nstep.out"))
        self.assertFalse(MS.structure_available(data["scan_steps"]))

    def test_half_cell(self):
        # 10.26 bohr cubic cell: half of 5.4294 A.
        self.assertAlmostEqual(
            MS.max_rdf_radius(self.steps[0]["lattice"]), 2.71468, places=4
        )


class TestRDF(unittest.TestCase):
    def setUp(self):
        self.steps, self.path = md_steps()

    def test_first_shell_of_liquid_si(self):
        result = MS.rdf(self.steps, r_max=2.7, dr=0.05, skip=100, max_frames=None)
        self.assertEqual(result["frames"], 500)
        peak = int(np.argmax(result["g"]))
        self.assertAlmostEqual(result["r"][peak], 2.425, places=6)
        self.assertAlmostEqual(result["g"][peak], 2.3903828, places=5)

    def test_a_long_run_is_sampled_evenly(self):
        few = MS.rdf(self.steps, r_max=2.7, dr=0.05, skip=100)
        self.assertEqual(few["frames"], 100)
        every = MS.rdf(self.steps, r_max=2.7, dr=0.05, skip=100, max_frames=None)
        self.assertLess(abs(few["n"][-1] - every["n"][-1]), 0.05)

    def test_coordination_number(self):
        result = MS.rdf(self.steps, skip=100)
        self.assertEqual(result["r_max"], 6.0)
        # About five neighbours within the first minimum (liquid Si: 5-6).
        n = result["n"][int(np.searchsorted(result["r"], 2.9))]
        self.assertGreater(n, 4.5)
        self.assertLess(n, 6.0)

    def test_atoms_cells_away_keep_their_neighbours(self):
        # pw.x does not fold MD positions: an atom several cells away from
        # the others is the same periodic system and the same g(r).
        moved = []
        for step in self.steps:
            step = dict(step)
            if step.get("coords") is not None and step.get("lattice") is not None:
                coords = np.array(step["coords"], dtype=float)
                coords[0] += 3.0 * np.asarray(step["lattice"][0], dtype=float)
                coords[1] -= 2.0 * np.asarray(step["lattice"][2], dtype=float)
                step["coords"] = coords
            moved.append(step)
        ref = MS.rdf(self.steps, skip=100)
        ours = MS.rdf(moved, skip=100)
        self.assertLess(np.abs(ours["n"] - ref["n"]).max(), 1e-9)
        self.assertLess(np.abs(ours["g"] - ref["g"]).max(), 1e-9)

    def test_species_mask(self):
        self.assertIsNone(MS.rdf(self.steps, "Si", "C"))
        a = MS.rdf(self.steps, "Si", "Si", r_max=2.7, skip=500)
        b = MS.rdf(self.steps, "All", "All", r_max=2.7, skip=500)
        self.assertTrue(np.allclose(a["g"], b["g"]))

    def test_matches_ase(self):
        ase_io = pytest.importorskip("ase.io")
        utilities = pytest.importorskip("ase.ga.utilities")
        frames = ase_io.read(self.path, index="100:", format="espresso-out")
        g = np.zeros(54)
        for atoms in frames:
            g += utilities.get_rdf(atoms, 2.7, 54)[0]
        g /= len(frames)
        ours = MS.rdf(self.steps, r_max=2.7, dr=0.05, skip=100, max_frames=None)
        self.assertLess(np.abs(g - ours["g"]).max(), 1e-6)


class TestMSD(unittest.TestCase):
    def setUp(self):
        self.steps, self.path = md_steps()

    def test_diffusion_of_liquid_si(self):
        result = MS.msd(self.steps, skip=100)
        self.assertAlmostEqual(result["msd"]["All"][-1], 4.0175711, places=5)
        self.assertNotIn("Si", result["msd"])  # one species: "All" only
        d, slope, window, _intercept = MS.diffusion_coefficient(
            result["t"], result["msd"]["All"]
        )
        # Liquid Si: of the order of 1e-4 cm^2/s.
        self.assertAlmostEqual(d, 1.4031899e-4, delta=1e-10)
        self.assertAlmostEqual(slope, 6 * d * 1e4, places=8)
        self.assertLess(window[0], window[1])

    def test_unwrapping_matches_ase(self):
        ase_io = pytest.importorskip("ase.io")
        geometry = pytest.importorskip("ase.geometry")
        frames = ase_io.read(self.path, index="100:", format="espresso-out")
        pos = [frames[0].positions.copy()]
        # itertools.pairwise needs Python 3.10; the plugin still supports 3.9.
        for a, b in zip(frames, frames[1:]):  # noqa: RUF007
            step, _ = geometry.find_mic(b.positions - a.positions, b.cell, pbc=True)
            pos.append(pos[-1] + step)
        pos = np.array(pos)
        ref = [0.0] + [
            ((pos[lag:] - pos[:-lag]) ** 2).sum(-1).mean() for lag in range(1, len(pos))
        ]
        ours = MS.msd(self.steps, skip=100)["msd"]["All"]
        self.assertLess(np.abs(np.array(ref) - ours).max(), 1e-6)

    def test_folded_positions_are_unwrapped(self):
        # The same run with every position folded back into the cell.
        folded = []
        for step in self.steps[:50]:
            lat = np.array(step["lattice"])
            frac = np.array(step["coords"]) @ np.linalg.inv(lat)
            folded.append(dict(step, coords=(np.mod(frac, 1.0) @ lat).tolist()))
        a = MS.msd(folded)["msd"]["All"]
        b = MS.msd(self.steps[:50])["msd"]["All"]
        self.assertTrue(np.allclose(a, b, atol=1e-8))

    def test_too_short(self):
        self.assertIsNone(MS.msd(self.steps[:1]))
        self.assertIsNone(MS.diffusion_coefficient([0, 1, 2], [0, 1, 2]))


def em_data():
    return parse(os.path.join(SAMPLES, "effmass_si", "si_em_bands.out"))


class TestEffectiveMass(unittest.TestCase):
    def setUp(self):
        self.data = em_data()
        self.kpoints, _ = KL.path_kpoints(self.data)
        self.result = EM.masses(
            self.data, dict(self.data["bands"], kpoints=self.kpoints), set()
        )

    def test_edges_on_the_path(self):
        gap = self.result["gap"]
        self.assertEqual(gap["vbm"]["k_index"], 40)  # Gamma
        self.assertEqual(gap["cbm"]["k_index"], 82)  # 0.84 of Gamma-X
        self.assertEqual(self.kpoints[82], [0.84, 0.0, 0.0])

    def test_masses_of_si(self):
        cbm = {e["direction"]: e for e in self.result["cbm"]}
        vbm = {e["direction"]: e for e in self.result["vbm"]}
        # Longitudinal electron mass (expt. 0.916), both sides of the minimum.
        self.assertAlmostEqual(cbm[-1]["mass"], 0.96051, places=4)
        self.assertAlmostEqual(cbm[1]["mass"], 0.91782, places=4)
        # Heavy holes toward L ([111], expt. ~0.7) and toward X ([100], ~0.29).
        self.assertAlmostEqual(vbm[-1]["mass"], 0.68170, places=4)
        self.assertAlmostEqual(vbm[1]["mass"], 0.27172, places=4)
        for entry in self.result["cbm"] + self.result["vbm"]:
            self.assertTrue(entry["reliable"])
            self.assertEqual(entry["points"], 3)

    def test_matches_a_numpy_fit(self):
        energies = np.array(self.data["bands"]["eigenvalues"]["none"])
        scale = 2 * math.pi / (self.data["alat_bohr"] * 0.529177210903)
        k = np.array(self.kpoints) * scale
        for key, hole in (("vbm", True), ("cbm", False)):
            edge = self.result["gap"][key]
            i, band = edge["k_index"], edge["band"]
            for entry in self.result[key]:
                s = entry["direction"]
                idx = [i, i + s, i + 2 * s]
                d = [0.0] + [np.linalg.norm(k[j] - k[i]) for j in idx[1:]]
                c2 = np.polyfit(d, energies[idx, band], 2)[0]
                mass = 7.6199682 / (2 * c2)
                self.assertAlmostEqual(entry["mass"], -mass if hole else mass, places=6)

    def test_coarse_path_is_flagged(self):
        data = parse(os.path.join(SAMPLES, "si_bands.out"))
        kpoints, _ = KL.path_kpoints(data)
        result = EM.masses(data, dict(data["bands"], kpoints=kpoints), set())
        reliable = [e["reliable"] for e in result["vbm"] + result["cbm"]]
        self.assertIn(False, reliable)  # 10 points per segment: too coarse

    def test_no_masses_without_a_gap_or_lattice(self):
        view = dict(self.data["bands"], kpoints=self.kpoints)
        self.assertIsNone(EM.masses(dict(self.data, alat_bohr=None), view))
        metal = parse(os.path.join(SAMPLES, "au_scf.out"))
        self.assertIsNone(EM.masses(metal, metal["bands"]))

    def test_repeated_point_and_jump(self):
        kpoints = [[0, 0, 0], [0.1, 0, 0], [0.1, 0, 0], [0.2, 0, 0], [0.3, 0, 0]]
        band = [0.0, 0.01, 0.01, 0.04, 0.09]
        out = EM.edge_masses(kpoints, band, 0, 1.0)
        self.assertEqual(len(out), 1)  # nothing on the backward side
        # E = k^2 (eV, 1/A): d2E/dk2 = 2.
        self.assertAlmostEqual(out[0]["mass"], EM.HBAR2_OVER_ME / 2, places=6)
        self.assertEqual(EM.edge_masses(kpoints, band, 0, 1.0, jumps={1}), [])


class TestSpaceGroup(unittest.TestCase):
    def setUp(self):
        pytest.importorskip("spglib")

    def check(self, path, symbol, number, system):
        data = parse(path)
        group = SY.space_group(data["atoms"], data["coords"], data["lattice"])
        self.assertEqual(
            (group["symbol"], group["number"], group["crystal_system"]),
            (symbol, number, system),
        )

    def test_crystals(self):
        self.check(os.path.join(SAMPLES, "si_scf.out"), "Fd-3m", 227, "cubic")
        self.check(os.path.join(SAMPLES, "fe_scf.out"), "Im-3m", 229, "cubic")
        self.check(os.path.join(SAMPLES, "au_scf.out"), "Fm-3m", 225, "cubic")
        self.check(
            os.path.join(SAMPLES, "volumetric_graphene", "gr_slab_scf.out"),
            "P6/mmm",
            191,
            "hexagonal",
        )

    def test_matches_pymatgen_on_ase_structures(self):
        ase_io = pytest.importorskip("ase.io")
        analyzer = pytest.importorskip("pymatgen.symmetry.analyzer")
        adaptor = pytest.importorskip("pymatgen.io.ase")
        for name in ("si_scf.out", "fe_scf.out", "au_scf.out"):
            path = os.path.join(SAMPLES, name)
            structure = adaptor.AseAtomsAdaptor.get_structure(
                ase_io.read(path, format="espresso-out")
            )
            number = analyzer.SpacegroupAnalyzer(
                structure, symprec=1e-3
            ).get_space_group_number()
            data = parse(path)
            ours = SY.space_group(data["atoms"], data["coords"], data["lattice"])
            self.assertEqual(ours["number"], number, name)

    def test_crystal_systems(self):
        for number, name in ((1, "triclinic"), (15, "monoclinic"), (154, "trigonal")):
            self.assertEqual(SY.crystal_system(number), name)

    def test_nothing_to_give(self):
        self.assertIsNone(SY.space_group([], [], None))

    def test_spglib_errors_give_nothing(self):
        # New spglib error handling raises its own errors (SpglibCppError ...).
        class SpglibCppError(Exception):
            pass

        fake = MagicMock()
        fake.get_symmetry_dataset.side_effect = SpglibCppError("too close")
        lattice = [[3.0, 0, 0], [0, 3.0, 0], [0, 0, 3.0]]
        with patch.object(SY, "_spglib", return_value=fake):
            self.assertIsNone(SY.space_group(["Si"], [[0, 0, 0]], lattice))
            # spglib before 2.5 returns a dict.
            fake.get_symmetry_dataset.side_effect = None
            fake.get_symmetry_dataset.return_value = {
                "number": 221,
                "international": "Pm-3m",
            }
            group = SY.space_group(["Si"], [[0, 0, 0]], lattice)
        self.assertEqual((group["symbol"], group["number"]), ("Pm-3m", 221))


if __name__ == "__main__":
    unittest.main()
