"""
tests/test_extra_analyses.py

pp.x volumetric grids and neb.x runs, against real QE 7.4.1 outputs:

- ``volumetric_graphene``: graphene with 15 A of vacuum; pp.x plot_num 11
  (V_bare + V_H) as cube and XSF, plot_num 0 as cube, and average.x's
  planar average of the same potential as an independent reference;
- ``volumetric_water_dimer``: the charge of a water dimer and of each of its
  molecules alone, same cell and grid;
- ``neb_nh3``: the inversion of NH3, 7 images, climbing image, converged;
- ``neb_nh3_quickmin``: the same with opt_scheme = 'quick-min', 8 iterations
  (its .path ends with a QUICK-MIN FIELDS section).
"""

import importlib
import os
import shutil
import sys
import tempfile
import unittest

import pytest

np = pytest.importorskip("numpy")

sys.path.insert(0, os.path.dirname(__file__))
from _parser_loader import load_standalone_parser
from _samples import SAMPLES, expanded

P = load_standalone_parser("qe_extra_analyses")
_PKG = P.__name__.rsplit(".", 1)[0]
V = importlib.import_module(_PKG + ".volumetric")
NEB = importlib.import_module(_PKG + ".neb")
PP = importlib.import_module(_PKG + ".postproc")

RY = 13.605693122990


def graphene(name):
    return os.path.join(expanded("volumetric_graphene"), name)


def water(name):
    return os.path.join(expanded("volumetric_water_dimer"), name)


class TestDetection(unittest.TestCase):
    def test_kinds(self):
        self.assertEqual(PP.detect_kind(graphene("gr_pot.cube")), "volumetric")
        self.assertEqual(PP.detect_kind(graphene("gr_pot.xsf")), "volumetric")
        neb = os.path.join(SAMPLES, "neb_nh3")
        self.assertEqual(PP.detect_kind(os.path.join(neb, "nh3_neb.out")), "neb")
        self.assertEqual(PP.detect_kind(os.path.join(neb, "nh3neb.path")), "neb")
        # The spline between the images is never offered.
        self.assertIsNone(PP.detect_kind(os.path.join(neb, "nh3neb.int")))
        # A pw.x output is no post-processing file.
        self.assertIsNone(PP.detect_kind(graphene("gr_slab_scf.out")))

    def test_listing(self):
        found = PP.find_files(expanded("volumetric_graphene"))
        names = sorted(os.path.basename(p) for k, p in found if k == "volumetric")
        self.assertEqual(names, ["gr_pot.cube", "gr_pot.xsf", "gr_rho.cube"])
        # One entry per NEB run: the output, not its prefix.path too.
        self.assertEqual(
            [
                os.path.basename(p)
                for _k, p in PP.find_files(os.path.join(SAMPLES, "neb_nh3"))
            ],
            ["nh3_neb.out"],
        )


class TestPlotNum(unittest.TestCase):
    def test_from_the_input_naming_the_file(self):
        source = V.pp_source(graphene("gr_pot.cube"))
        self.assertEqual((source["plot_num"], source["prefix"]), (11, "gr"))
        self.assertEqual(V.pp_source(graphene("gr_rho.cube"))["plot_num"], 0)

    def test_plot_only_run_takes_the_writer_of_filplot(self):
        # gr_pp_pot_xsf.in has an empty &inputpp and plots gr.pot.
        source = V.pp_source(graphene("gr_pot.xsf"))
        self.assertEqual((source["plot_num"], source["prefix"]), (11, "gr"))

    def test_from_the_output_without_an_input(self):
        with tempfile.TemporaryDirectory() as tmp:
            for name in ("gr_pot.cube", "gr_pp_pot.out"):
                shutil.copy(graphene(name), tmp)
            source = V.pp_source(os.path.join(tmp, "gr_pot.cube"))
            self.assertEqual(source["plot_num"], 11)
            self.assertIsNone(source["prefix"])
            vol = V.read(os.path.join(tmp, "gr_pot.cube"))
            self.assertEqual(vol["kind"], V.POTENTIAL)

    def test_unknown_is_left_as_written(self):
        with tempfile.TemporaryDirectory() as tmp:
            shutil.copy(graphene("gr_pot.cube"), tmp)
            vol = V.read(os.path.join(tmp, "gr_pot.cube"))
        self.assertEqual(vol["kind"], V.OTHER)
        self.assertIsNone(vol["plot_num"])
        self.assertIn("unknown quantity", V.quantity_name(vol))
        self.assertAlmostEqual(float(vol["blocks"][0].max()), 0.18962, places=5)


class TestCharge(unittest.TestCase):
    def test_graphene_has_eight_electrons(self):
        vol = V.read(graphene("gr_rho.cube"))
        self.assertEqual(vol["kind"], V.CHARGE)
        self.assertEqual(vol["grid"], (18, 18, 100))
        self.assertAlmostEqual(vol["volume"], 78.6118, places=3)
        self.assertAlmostEqual(V.electrons(vol), 8.0, places=4)
        self.assertEqual(vol["unit"], "e/Å³")

    def test_water_dimer_difference(self):
        ab, a, b = (V.read(water(f"wd_{p}.cube")) for p in ("ab", "a", "b"))
        self.assertAlmostEqual(V.electrons(ab), 16.0, places=4)
        self.assertAlmostEqual(V.electrons(a), 8.0, places=4)
        self.assertAlmostEqual(V.electrons(b), 8.0, places=4)
        diff = V.difference(ab, a, b)
        self.assertAlmostEqual(V.electrons(diff), 0.0, places=4)
        # Bonding moves charge: both signs are there.
        self.assertLess(float(diff["blocks"][0].min()), -0.03)
        self.assertGreater(float(diff["blocks"][0].max()), 0.1)

    def test_difference_refuses_other_grids_and_kinds(self):
        ab = V.read(water("wd_ab.cube"))
        gr = V.read(graphene("gr_rho.cube"))
        with self.assertRaisesRegex(ValueError, "grids differ"):
            V.difference(ab, gr)
        moved = dict(ab, structure=dict(ab["structure"], lattice=np.eye(3).tolist()))
        with self.assertRaisesRegex(ValueError, "cells differ"):
            V.difference(ab, moved)
        with self.assertRaisesRegex(ValueError, "holds a potential"):
            V.difference(ab, V.with_kind(ab, V.POTENTIAL))

    def test_matches_ase(self):
        cube = pytest.importorskip("ase.io.cube")
        with open(water("wd_ab.cube"), encoding="utf-8") as f:
            data, atoms = cube.read_cube_data(f)
        vol = V.read(water("wd_ab.cube"))
        # ASE leaves the values as written (e/bohr^3) and the cell in Angstrom.
        self.assertTrue(np.allclose(vol["blocks"][0] * 0.529177210903**3, data))
        self.assertTrue(np.allclose(vol["structure"]["lattice"], atoms.cell[:]))
        self.assertTrue(np.allclose(vol["structure"]["coords"], atoms.positions))


class TestWorkFunction(unittest.TestCase):
    def test_graphene(self):
        vol = V.read(graphene("gr_pot.cube"))
        self.assertEqual(vol["kind"], V.POTENTIAL)
        levels = V.vacuum_levels(vol)
        self.assertAlmostEqual(levels["upper"], 2.56798, places=4)
        self.assertAlmostEqual(levels["lower"], 2.56798, places=4)
        self.assertLess(levels["flat"], 0.01)
        self.assertAlmostEqual(levels["gap"][2], 15.0, places=3)
        fermi, source = PP.fermi_for(
            os.path.dirname(vol["path"]), vol["prefix"], vol["outdir"]
        )
        self.assertEqual(os.path.basename(source), "gr_slab_scf.out")
        self.assertAlmostEqual(fermi, -1.8864, places=4)
        # Graphene in LDA: about 4.5 eV.
        self.assertAlmostEqual(levels["upper"] - fermi, 4.4544, places=3)

    def test_planar_average_matches_average_x(self):
        vol = V.read(graphene("gr_pot.cube"))
        positions, values = V.planar_average(vol)
        reference = np.loadtxt(graphene("gr_avg.dat"))
        z = reference[:, 0] * 0.529177210903
        on_grid = np.interp(positions, z, reference[:, 1] * RY)
        self.assertLess(np.abs(on_grid - values).max(), 5e-4)

    def test_xsf_is_the_same_grid(self):
        cube = V.read(graphene("gr_pot.cube"))
        xsf = V.read(graphene("gr_pot.xsf"))
        self.assertEqual(xsf["grid"], cube["grid"])
        self.assertLess(np.abs(xsf["blocks"][0] - cube["blocks"][0]).max(), 1e-3)
        self.assertTrue(
            np.allclose(
                xsf["structure"]["lattice"], cube["structure"]["lattice"], atol=1e-4
            )
        )

    def test_bulk_has_no_vacuum(self):
        vol = V.read(water("wd_ab.cube"), V.POTENTIAL)
        self.assertIsNone(V.vacuum_levels(vol))  # gaps of 4 A at most

    def test_grid_without_atoms(self):
        # An XSF DATAGRID without PRIMCOORD, or a cube with no atoms.
        structure = {
            "atoms": [],
            "coords": [],
            "lattice": [[2.0, 0, 0], [0, 2.0, 0], [0, 0, 20.0]],
            "origin": [0.0, 0.0, 0.0],
        }
        z, height = V.atom_heights(structure)
        self.assertEqual(len(z), 0)
        self.assertAlmostEqual(height, 20.0)
        vol = {"kind": V.POTENTIAL, "blocks": [np.zeros((2, 2, 4))]}
        self.assertIsNone(V.vacuum_levels(dict(vol, structure=structure)))

    def test_one_plane_along_the_axis(self):
        # A grid with a single plane along the normal: no IndexError.
        vol = {
            "kind": V.POTENTIAL,
            "blocks": [np.full((4, 4, 1), 2.5)],
            "structure": {
                "atoms": ["C"],
                "coords": [[0.0, 0.0, 0.0]],
                "lattice": [[2.0, 0, 0], [0, 2.0, 0], [0, 0, 20.0]],
            },
        }
        levels = V.vacuum_levels(vol)
        self.assertAlmostEqual(levels["upper"], 2.5)
        self.assertAlmostEqual(levels["lower"], 2.5)


class TestDipoleCorrectedSlab(unittest.TestCase):
    """2x2 graphene with a water molecule on one side, tefield + dipfield."""

    def setUp(self):
        self.vol = V.read(
            os.path.join(expanded("volumetric_dipole"), "grw_dip_pot.cube")
        )

    def test_two_vacuum_levels(self):
        levels = V.vacuum_levels(self.vol)
        self.assertAlmostEqual(levels["upper"], 3.6431, places=3)  # above the water
        self.assertAlmostEqual(levels["lower"], 0.9990, places=3)  # below the sheet
        self.assertLess(levels["flat"], 0.01)  # the sawtooth step lies between

    def test_step_matches_the_dipole_pw_x_computed(self):
        # pw.x: "Dipole -0.5792 Ry au, -1.4723 Debye". Helmholtz: the step of
        # the potential energy across a dipole layer is p / (eps0 A).
        debye = 3.33564e-30  # C m
        eps0 = 8.8541878128e-12
        lattice = np.array(self.vol["structure"]["lattice"])
        area = np.linalg.norm(np.cross(lattice[0], lattice[1])) * 1e-20
        step = 1.4723 * debye / (eps0 * area)
        levels = V.vacuum_levels(self.vol)
        self.assertAlmostEqual(levels["upper"] - levels["lower"], step, delta=0.01)

    def test_two_work_functions(self):
        fermi, _source = PP.fermi_for(
            os.path.dirname(self.vol["path"]), self.vol["prefix"], self.vol["outdir"]
        )
        self.assertAlmostEqual(fermi, -3.1269, places=4)
        levels = V.vacuum_levels(self.vol)
        self.assertAlmostEqual(levels["upper"] - fermi, 6.770, places=2)
        self.assertAlmostEqual(levels["lower"] - fermi, 4.126, places=2)


class TestCubeExport(unittest.TestCase):
    def test_round_trip_in_pp_units(self):
        for path, kind in (
            (graphene("gr_pot.cube"), None),
            (water("wd_ab.cube"), None),
        ):
            vol = V.read(path, kind)
            text = V.to_cube_text(vol)
            with tempfile.TemporaryDirectory() as tmp:
                out = os.path.join(tmp, "x.cube")
                with open(out, "w", encoding="utf-8") as f:
                    f.write(text)
                back = V.read(out, vol["kind"])
            # pp.x writes 5 significant digits; so does the export.
            scale = float(np.abs(vol["blocks"][0]).max())
            self.assertLess(
                np.abs(back["blocks"][0] - vol["blocks"][0]).max(), 1e-5 * scale
            )
            self.assertTrue(
                np.allclose(
                    back["structure"]["coords"], vol["structure"]["coords"], atol=1e-5
                )
            )

    def test_summary(self):
        rows = dict(V.summary(V.read(graphene("gr_rho.cube"))))
        self.assertEqual(rows["Grid"], "18 x 18 x 100")
        self.assertEqual(rows["Integral"], "8.0000 electrons")
        self.assertIn("plot_num 0: electron density", rows["Quantity"])

    def test_bad_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "bad.cube")
            with open(path, "w", encoding="utf-8") as f:
                f.write(
                    "t\nt\n 1 0 0 0\n 2 1 0 0\n 2 0 1 0\n 2 0 0 1\n 1 1 0 0 0\n1 2 3\n"
                )
            with self.assertRaisesRegex(ValueError, "values for a"):
                V.read(path)
            self.assertFalse(V.is_cube(os.path.join(tmp, "none.cube")))


def nh3(name):
    return os.path.join(SAMPLES, "neb_nh3", name)


class TestNEB(unittest.TestCase):
    def setUp(self):
        self.neb = NEB.read_neb(nh3("nh3_neb.out"))

    def test_images(self):
        self.assertEqual(self.neb["atoms"], ["N", "H", "H", "H"])
        self.assertEqual(len(self.neb["images"]), 7)
        self.assertAlmostEqual(
            self.neb["lattice"][0][0], 16.0 * 0.529177210903, places=6
        )
        self.assertTrue(self.neb["converged"])
        self.assertEqual(self.neb["climbing"], 4)

    def test_barrier_matches_neb_x(self):
        # neb.x: activation energy (->) 0.333513 eV, (<-) 0.333536 eV.
        self.assertEqual(self.neb["top_image"], 4)
        self.assertAlmostEqual(self.neb["forward_ev"], 0.333513, places=6)
        self.assertAlmostEqual(self.neb["reverse_ev"], 0.333536, places=6)
        self.assertAlmostEqual(
            self.neb["forward_ev"], self.neb["activation"]["forward"], places=6
        )

    def test_energies_match_the_dat_file(self):
        dat = np.loadtxt(nh3("nh3neb.dat"))
        ours = [i["relative_ev"] for i in self.neb["images"]]
        self.assertLess(np.abs(dat[:, 1] - ours).max(), 1e-6)
        errors = [i["error_ev_a"] for i in self.neb["images"]]
        self.assertLess(np.abs(dat[:, 2] - errors).max(), 1e-6)

    def test_coordinate_matches_the_path_length(self):
        images = self.neb["images"]
        total = images[-1]["coordinate"]
        # neb.x prints the path length to 3 decimals in bohr (2.079).
        self.assertAlmostEqual(total, self.neb["path_length"], delta=0.0005 * 0.53)
        dat = np.loadtxt(nh3("nh3neb.dat"))
        fractions = [i["coordinate"] / total for i in images]
        self.assertLess(np.abs(dat[:, 0] - fractions).max(), 1e-4)

    def test_path_file_finds_the_output(self):
        again = NEB.read_neb(nh3("nh3neb.path"))
        self.assertEqual(os.path.basename(again["output"]), "nh3_neb.out")
        self.assertEqual(again["climbing"], 4)

    def test_without_the_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            for name in ("nh3neb.path", "nh3neb.xyz"):
                shutil.copy(nh3(name), tmp)
            neb = NEB.read_neb(os.path.join(tmp, "nh3neb.path"))
        self.assertIsNone(neb["converged"])
        self.assertIsNone(neb["lattice"])
        self.assertEqual(neb["atoms"], ["N", "H", "H", "H"])
        self.assertAlmostEqual(neb["forward_ev"], 0.333513, places=6)
        self.assertIsNone(neb["images"][0]["error_ev_a"])

    def test_unconverged_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            for name in ("nh3_neb.in", "nh3neb.path", "nh3neb.axsf"):
                shutil.copy(nh3(name), tmp)
            with open(nh3("nh3_neb.out"), encoding="utf-8") as f:
                text = f.read().replace(
                    "neb: convergence achieved in  12 iterations",
                    "neb: reached the maximum number of steps",
                )
            with open(os.path.join(tmp, "nh3_neb.out"), "w", encoding="utf-8") as f:
                f.write(text)
            self.assertFalse(
                NEB.read_neb(os.path.join(tmp, "nh3_neb.out"))["converged"]
            )

    def _path_variant(self, tmp, edit):
        with open(nh3("nh3neb.path"), encoding="utf-8") as f:
            lines = f.read().splitlines()
        path = os.path.join(tmp, "nh3neb.path")
        with open(path, "w", encoding="utf-8") as f:
            f.write("\n".join(edit(lines)) + "\n")
        return path

    def test_quick_min_fields_are_not_images(self):
        # opt_scheme = 'quick-min' (neb.x's default) appends, in the formats of
        # NEB/src/path_io_routines.f90 and path_formats.f90 (QE 7.4.1), a
        # section with "Image:" lines, a frozen flag and the previous positions.
        def quick_min(lines):
            extra = ["QUICK-MIN FIELDS"]
            for n in range(1, 8):
                extra += [f"Image: {n:4d}", "F "]
                extra += ["".join(f"  {v:18.12f}" for v in (7.5, 7.5, 8.3))] * 4
            return lines + extra

        reference = NEB.read_path_file(nh3("nh3neb.path"))
        with tempfile.TemporaryDirectory() as tmp:
            images = NEB.read_path_file(self._path_variant(tmp, quick_min))
        self.assertEqual(len(images), 7)
        for ours, ref in zip(images, reference):
            self.assertEqual(ours, ref)
        self.assertEqual({len(i["coords"]) for i in images}, {4})

    def test_real_quick_min_path_file(self):
        # neb.x 7.4.1, opt_scheme = 'quick-min', stopped after 8 iterations.
        folder = os.path.join(SAMPLES, "neb_nh3_quickmin")
        images = NEB.read_path_file(os.path.join(folder, "nh3neb.path"))
        self.assertEqual(len(images), 7)
        self.assertEqual({len(i["coords"]) for i in images}, {4})
        dat = np.loadtxt(os.path.join(folder, "nh3neb.dat"))
        ours = [i["energy_ev"] - images[0]["energy_ev"] for i in images]
        self.assertLess(np.abs(dat[:, 1] - ours).max(), 1e-6)

    def test_fcp_line_is_not_an_atom(self):
        # lfcp / lgcscf: a line of three numbers after each image's energy.
        def fcp(lines):
            out = []
            for k, line in enumerate(lines):
                out.append(line)
                if k > 0 and lines[k - 1].startswith("Image:"):
                    out.append(
                        "  " + "  ".join(f"{v:22.12E}" for v in (8.0, -4.5, 1.0))
                    )
            return out

        reference = NEB.read_path_file(nh3("nh3neb.path"))
        with tempfile.TemporaryDirectory() as tmp:
            images = NEB.read_path_file(self._path_variant(tmp, fcp))
        self.assertEqual(images, reference)

    def test_minimum_image_distance(self):
        lattice = [[10.0, 0, 0], [0, 10.0, 0], [0, 0, 10.0]]
        self.assertAlmostEqual(NEB.distance([[0.5, 0, 0]], [[9.5, 0, 0]], lattice), 1.0)
        self.assertAlmostEqual(NEB.distance([[0.5, 0, 0]], [[9.5, 0, 0]]), 9.0)
        self.assertIsNone(NEB.distance([[0, 0, 0]], []))

    def test_nothing_there(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "x.path")
            with open(path, "w", encoding="utf-8") as f:
                f.write("RESTART INFORMATION\n")
            self.assertIsNone(NEB.read_neb(path))


if __name__ == "__main__":
    unittest.main()
