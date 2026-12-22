"""
tests/test_regression_wrong_results.py

Regressions for the wrong results found in the review after 0.3.2: forces on
atoms that if_pos fixes, and the k-point list of a vc-relax, which pw.x
prints again for the final SCF in the new cell. The damped relax and the
band-path fixes have their tests beside the windows they change.
"""

import math
import os
import re
import sys
import tempfile
import unittest
from unittest.mock import MagicMock, patch

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
from _parser_loader import load_standalone_parser

P = load_standalone_parser("qe_wrong_results_parser")
P_STEPS = sys.modules[P.__package__ + ".parser_steps"]
P_STRUCT = sys.modules[P.__package__ + ".parser_structure"]
FORCES = gui_harness.load_isolated("force_analysis")
GAP = gui_harness.load_isolated("bandgap")
GIF = gui_harness.load_isolated("gif_export")
MD = gui_harness.load_isolated("md_analysis")
PP = gui_harness.load_isolated("postproc")
PPW = gui_harness.load_isolated("postproc_windows")
DOS = gui_harness.load_isolated("dos_analysis")
SE = gui_harness.load_isolated("structure_export")
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")


def read(name):
    with open(os.path.join(SAMPLES, name), encoding="utf-8") as f:
        return f.read()


def parse(text, name="run.out"):
    parser = P.QEParser()
    parser.load_from_memory(text, name)
    return parser.data


def with_flags(text, atom, flags):
    """*text* with if_pos *flags* after *atom* in each ATOMIC_POSITIONS block, as pw.x prints them."""
    return re.sub(
        rf"^({atom}\s+\S+\s+\S+\s+\S+)$", rf"\1    {flags}", text, flags=re.M
    )


class TestFixedAtoms(unittest.TestCase):
    """pw.x zeroes fixed components before the total force and the optimizer."""

    def setUp(self):
        self.plain = parse(read("h2o_relax.out"))
        self.fixed = parse(with_flags(read("h2o_relax.out"), "O", "0   0   0"))

    def test_flags_are_read(self):
        self.assertIsNone(self.plain["free_axes"])
        self.assertEqual(
            self.fixed["free_axes"],
            [[False, False, False], [True, True, True], [True, True, True]],
        )

    def test_rms_counts_free_atoms_only(self):
        for step in self.fixed["scan_steps"]:
            free = [v for force in step["forces_ry"][1:] for v in force]
            rms = math.sqrt(sum(v * v for v in free) / len(free))
            self.assertAlmostEqual(
                step["convergence"]["rms gradient"]["value"], rms, places=12
            )
        # Without flags every atom counts, as before.
        step = self.plain["scan_steps"][0]
        every = [v for force in step["forces_ry"] for v in force]
        self.assertAlmostEqual(
            step["convergence"]["rms gradient"]["value"],
            math.sqrt(sum(v * v for v in every) / len(every)),
            places=12,
        )

    def test_largest_force_without_bfgs_error_skips_fixed_atoms(self):
        point = {"forces_ry": [[0.0, 0.0, 0.5], [0.0, 0.1, 0.0]]}
        free = [[False, False, False], [True, True, True]]
        conv = P_STEPS._convergence(point, free)
        self.assertAlmostEqual(conv["max gradient"]["value"], 0.1)
        self.assertAlmostEqual(conv["rms gradient"]["value"], math.sqrt(0.01 / 3))

    def test_fixed_atom_has_no_force_vector(self):
        record = self.fixed["gradients"][0]
        self.assertEqual(record["vector"], [0.0, 0.0, 0.0])
        self.assertEqual(record["fixed_axes"], ["x", "y", "z"])
        self.assertNotIn("fixed_axes", self.fixed["gradients"][1])
        self.assertEqual(
            self.fixed["gradients"][1]["vector"], self.plain["gradients"][1]["vector"]
        )

    def test_one_fixed_axis(self):
        data = parse(with_flags(read("h2o_relax.out"), "O", "1   1   0"))
        self.assertEqual(data["free_axes"][0], [True, True, False])
        record = data["gradients"][0]
        self.assertEqual(record["fixed_axes"], ["z"])
        self.assertEqual(record["vector"][2], 0.0)
        step = data["scan_steps"][0]
        free = [v for force in step["forces_ry"] for v in force]
        del free[2]  # O's z
        self.assertAlmostEqual(
            step["convergence"]["rms gradient"]["value"],
            math.sqrt(sum(v * v for v in free) / len(free)),
            places=12,
        )

    def test_table_marks_fixed_atoms(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        # Settings go beside the module; keep them out of the repository.
        with patch.object(FORCES, "__file__", os.path.join(tmp.name, "force.py")):
            parser = MagicMock()
            parser.data = parse(with_flags(read("h2o_relax.out"), "O", "1   1   0"))
            hub = MagicMock()
            hub.attach_cell = True
            viewer = FORCES.ForceViewerDialog(
                hub, parser.data["gradients"], parser=parser
            )
            viewer.populate_force_table()
        table = viewer.force_table
        self.assertEqual(table.item(0, 0).text(), "O1 (z fixed)")
        self.assertEqual(table.item(0, 6).text(), "0.00000000")  # Fz
        self.assertEqual(table.item(1, 0).text(), "H2")


class TestVcRelaxKPoints(unittest.TestCase):
    """The k points of the final SCF, in the new cell, go with its eigenvalues."""

    def test_final_list_is_used(self):
        data = parse(read("si_vcrelax.out"), "si_vcrelax.out")
        first = data["kpoint_list"][0]["k"]
        self.assertAlmostEqual(first[0], 0.0924404, places=7)
        listed = data["bands"]["kpoints"]
        self.assertEqual(len(data["kpoint_list"]), len(listed))
        for row, k in zip(data["kpoint_list"], listed):
            for a, b in zip(row["k"], k):
                self.assertAlmostEqual(a, b, delta=6e-5)

    def test_list_cut_short_falls_back(self):
        text = read("si_vcrelax.out")
        lines = text.splitlines()
        last = max(i for i, l in enumerate(lines) if "number of k points=" in l)
        # The final list stops after five rows, as in a run still being written.
        cut = "\n".join(lines[: last + 7])
        data = parse(cut, "si_vcrelax.out")
        self.assertEqual(len(data["kpoint_list"]), 72)
        self.assertAlmostEqual(data["kpoint_list"][1]["k"][0], 0.2651650, places=7)


class TestBandGapOverlap(unittest.TestCase):
    """Overlapping bands must report metallic behaviour, never a negative gap."""

    def test_overlapping_bands_in_electron_count_mode_is_metal(self):
        data = {
            "settings": [["Electrons", "2.00"]],
            "noncollinear": False,
            "bands": {
                "kpoints": [[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]],
                "eigenvalues": {
                    "none": [
                        [0.0, 0.5, 3.0],
                        [1.5, 2.5, 4.0],
                    ]
                },
            },
        }
        res = GAP.band_gap(data)
        self.assertIsNotNone(res)
        self.assertTrue(res["metal"])
        self.assertIsNone(res["gap"])
        rows = dict(GAP.gap_rows(data))
        self.assertIn("metal", rows["Band gap"])

    def test_two_fermi_energies_channel_overlap_has_no_gap(self):
        """Each channel is insulating at its own level: no metal, no gap across spins."""
        data = {
            "fermi_energies_ev": [2.2, 1.2],
            "bands": {
                "kpoints": [[0.0, 0.0, 0.0]],
                "eigenvalues": {
                    "up": [[2.0, 3.0]],
                    "down": [[0.5, 1.5]],
                },
            },
        }
        res = GAP.band_gap(data)
        self.assertIsNotNone(res)
        self.assertFalse(res["metal"])
        self.assertTrue(res["inverted"])
        self.assertIsNone(res["gap"])


class TestSocPostprocAndNamelists(unittest.TestCase):
    """SOC PDOS/fat-bands, quoted slash paths, matdyn writer matching, and &plot blanks."""

    def test_soc_pdos_grouping_element_and_atom_do_not_split_by_j(self):
        pdos = {
            "energies": [0.0, 1.0],
            "spin": False,
            "projections": [
                {"atom": 1, "element": "Au", "wfc": 1, "l": "s", "j": 0.5, "none": [1.0, 2.0]},
                {"atom": 1, "element": "Au", "wfc": 2, "l": "p", "j": 0.5, "none": [0.5, 0.5]},
                {"atom": 1, "element": "Au", "wfc": 3, "l": "p", "j": 1.5, "none": [1.5, 0.5]},
            ],
        }
        by_el = PP.group_pdos(pdos, "element")
        self.assertEqual(list(by_el.keys()), ["Au"])
        self.assertEqual(by_el["Au"]["none"], [3.0, 3.0])

        by_atom = PP.group_pdos(pdos, "atom")
        self.assertEqual(list(by_atom.keys()), ["Au1"])
        self.assertEqual(by_atom["Au1"]["none"], [3.0, 3.0])

        by_el_l = PP.group_pdos(pdos, "element_l")
        self.assertEqual(
            sorted(by_el_l.keys()), ["Au p j=0.5", "Au p j=1.5", "Au s j=0.5"]
        )

    def test_soc_projwfc_fatbands_parses_j_before_l(self):
        sample = """
     Program PROJWFC v.7.4.1 starts on 13Dec2026 at 11:00:00
     Atomic states used for projection
     (read from pseudopotential files):

     state #   1: atom   1 (Au ), wfc  1 (j=0.5 l=0 m_j=-0.5)
     state #   2: atom   1 (Au ), wfc  1 (j=0.5 l=0 m_j= 0.5)
     state #   3: atom   1 (Au ), wfc  2 (j=1.5 l=2 m_j=-1.5)

 k =   0.0000000000  0.0000000000  0.0000000000
==== e(   1) =    -5.00000 eV ====
     psi = 0.600*[#   1]+0.400*[#   2]
    |psi|^2 = 1.000
==== e(   2) =     2.00000 eV ====
     psi = 0.950*[#   3]
    |psi|^2 = 0.950
"""
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "soc_projwfc.out")
            with open(path, "w", encoding="utf-8") as f:
                f.write(sample)
            parsed = PP.read_projwfc(path)
            self.assertEqual(len(parsed["states"]), 3)
            self.assertEqual(parsed["states"][1], (1, "Au", 1, 0))
            self.assertEqual(parsed["states"][3], (1, "Au", 2, 2))
            self.assertEqual(len(parsed["kpoints"]), 1)
            self.assertEqual(parsed["energies"][0], [-5.0, 2.0])

    def test_namelist_value_preserves_quoted_slash_paths(self):
        text = "&input\n  flfrc = './sub/si444.fc',\n  flvec = './matdyn.modes'\n/\n"
        self.assertEqual(PP._namelist_value(text, "flfrc"), "./sub/si444.fc")
        self.assertEqual(PP._file_value(text, "flfrc"), "si444.fc")
        self.assertEqual(PP._file_value(text, "flvec"), "matdyn.modes")

    def test_matdyn_writer_ignores_dynmat_and_q2r_inputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            with open(os.path.join(tmp, "a_dynmat.in"), "w", encoding="utf-8") as f:
                f.write("&input\n  fildyn='si.dynG', asr='simple'\n/\n")
            with open(os.path.join(tmp, "z_matdyn.in"), "w", encoding="utf-8") as f:
                f.write(
                    "&input\n  flfrc='./si444.fc', q_in_band_form=.true.\n/\n"
                    "2\n0 0 0 5 ! G\n0.5 0 0 1 ! X\n"
                )
            modes_path = os.path.join(tmp, "matdyn.eig")
            with open(modes_path, "w", encoding="utf-8") as f:
                f.write("")
            text, key = PP._matdyn_writer(modes_path)
            self.assertEqual(key, "fleig")
            self.assertIn("si444.fc", text)

    def test_read_plot_file_skips_blank_lines(self):
        content = (
            " &plot nbnd=   2, nks=   2 /\n\n"
            "   0.000000  0.000000  0.000000\n\n"
            "   -1.000    2.000\n\n"
            "   0.500000  0.000000  0.000000\n"
            "   -0.500    2.500\n"
        )
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "bands.dat")
            with open(path, "w", encoding="utf-8") as f:
                f.write(content)
            parsed = PP.read_plot_file(path)
            self.assertEqual(parsed["kpoints"], [[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]])
            self.assertEqual(parsed["values"], [[-1.0, 2.0], [-0.5, 2.5]])


class TestStructureExportAndFusedColumns(unittest.TestCase):
    """Right-handed CIF/POSCAR export, Selective dynamics axes, fused columns, GIF, MD."""

    def test_structure_export_right_handed_and_partial_if_pos(self):
        lat_lh = [[5.0, 0.0, 0.0], [0.0, 5.0, 0.0], [0.0, 0.0, -5.0]]
        coords = [[0.0, 0.0, 0.0], [1.0, 2.0, 1.5]]
        poscar = SE.to_poscar(["Si", "Si"], coords, lat_lh)
        lines = poscar.splitlines()
        out_lat = [[float(x) for x in lines[i].split()] for i in (2, 3, 4)]
        self.assertGreater(P_STRUCT._det(out_lat), 0.0)
        frac1 = [float(x) for x in lines[9].split()[:3]]
        recon = [sum(frac1[i] * out_lat[i][k] for i in range(3)) for k in range(3)]
        for a, b in zip(recon, coords[1]):
            self.assertAlmostEqual(a, b, places=6)

        lat_hex = [[3.0, 0.0, 0.0], [-1.5, 2.598076, 0.0], [0.0, 0.0, 10.0]]
        poscar_hex = SE.to_poscar(
            ["Pt", "O"],
            [[0.0, 0.0, 0.0], [0.0, 0.0, 2.0]],
            lat_hex,
            free_axes=[[False, False, False], [True, True, False]],
        )
        hex_lines = poscar_hex.splitlines()
        self.assertEqual(hex_lines[7], "Selective dynamics")
        self.assertEqual(hex_lines[8], "Direct")
        self.assertTrue(hex_lines[10].endswith("T T F"))

    def test_poscar_flags_act_along_the_lattice_vectors(self):
        """VASP reads the flags along a1, a2, a3 in either coordinate mode."""
        hexagonal = [[3.0, 0.0, 0.0], [-1.5, 2.598076, 0.0], [0.0, 0.0, 10.0]]
        turned = [[0.0, 0.0, 4.0], [5.0, 0.0, 0.0], [0.0, 6.0, 0.0]]
        fcc = [[-2.0, 0.0, 2.0], [0.0, 2.0, 2.0], [-2.0, 2.0, 0.0]]
        for lattice, free, flags, held in (
            (hexagonal, [False, False, True], "F F T", []),
            (hexagonal, [True, False, False], "T F F", []),
            (hexagonal, [False, True, False], "F F F", [1]),
            (turned, [False, False, True], "T F F", []),
            (fcc, [False, False, True], "F F F", [1]),
            (fcc, [True, True, True], "T T T", []),
        ):
            # A second, fixed atom keeps the flags in the file.
            axes = [free, [False] * 3]
            text = SE.to_poscar(["Si"] * 2, [[0.0] * 3, [1.0] * 3], lattice, "x", axes)
            with self.subTest(lattice=lattice, free=free):
                self.assertTrue(text.splitlines()[9].endswith(flags), text)
                self.assertEqual(SE.held_more(axes, lattice), held)

    def test_fused_negative_forces_and_stress_parse_cleanly(self):
        sample = """
     Program PWSCF v.7.4.1 starts on 13Dec2026 at 11:00:00
     lattice parameter (alat)  =       5.0000  a.u.
     crystal axes: (cart. coord. in units of alat)
               a(1) = (   1.000000   0.000000   0.000000 )
               a(2) = (   0.000000   1.000000   0.000000 )
               a(3) = (   0.000000   0.000000   1.000000 )
     site n.     atom                  positions (alat units)
         1           Si  tau(   1) = (   0.0000000   0.0000000   0.0000000  )
     Self-consistent Calculation
     iteration #  1     ecut=    30.00 Ry     beta= 0.70
     total energy              =     -15.00000000 Ry
!    total energy              =     -15.50000000 Ry
     Forces acting on atoms (cartesian axes, Ry/au):
     atom    1 type  1   force =    0.10000000-1234.56789012-2345.67890123
     Total force =     1.000000
          total   stress  (Ry/bohr**3)                   (kbar)     P= -120000.00
   -0.80000000   0.00000000   0.00000000 -120000.00-120000.00      0.00
    0.00000000  -0.80000000   0.00000000       0.00-120000.00      0.00
    0.00000000   0.00000000  -0.80000000       0.00      0.00-120000.00
     JOB DONE.
"""
        data = parse(sample, "fused.out")
        step = data["scan_steps"][0]
        self.assertEqual(len(step["forces_ry"]), 1)
        self.assertAlmostEqual(step["forces_ry"][0][1], -1234.56789012, places=6)
        self.assertAlmostEqual(step["forces_ry"][0][2], -2345.67890123, places=6)
        self.assertIsNotNone(step["stress_kbar"])
        self.assertAlmostEqual(step["stress_kbar"][0][0], -120000.0, places=2)
        self.assertAlmostEqual(step["stress_kbar"][0][1], -120000.0, places=2)

    def test_gif_export_accepts_rgb_with_hq_transparent(self):
        from PIL import Image  # pylint: disable=import-outside-toplevel

        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "rgb.gif")
            frames = [Image.new("RGB", (8, 8), color=(255, 0, 0))]
            GIF.encode_frames_to_gif(frames, path, fps=5, transparent=True, use_hq=True)
            self.assertTrue(os.path.isfile(path))

    def test_md_summary_single_row_omits_after_step_1(self):
        text = MD.summary_text([{"step": 1, "temperature_k": 300.0}])
        self.assertIn("300.0 K", text)
        self.assertNotIn("after step 1", text)


class TestRealQe741SocOutputs(unittest.TestCase):
    """Cross-check against real QE 7.4.1 spin-orbit outputs in sample_outputs/postproc_soc."""

    def test_real_soc_pdos_projwfc_and_nonmagnetic_soc_bands(self):
        soc_dir = os.path.join(SAMPLES, "postproc_soc")
        pdos = PP.read_pdos(os.path.join(soc_dir, "au_so.pdos_tot"))
        self.assertEqual(len(pdos["projections"]), 6)
        by_el = PP.group_pdos(pdos, "element")
        self.assertEqual(list(by_el.keys()), ["Au"])
        # Sum of all wfc files must match QE's own .pdos_tot pdos(E) column within E10.3 rounding
        max_diff = max(
            abs(a - b) for a, b in zip(pdos["sum"]["none"], by_el["Au"]["none"])
        )
        self.assertLess(max_diff, 0.02)

        by_el_l = PP.group_pdos(pdos, "element_l")
        self.assertEqual(
            sorted(by_el_l.keys()),
            ["Au d j=1.5", "Au d j=2.5", "Au p j=0.5", "Au p j=1.5", "Au s j=0.5"],
        )

        pwfc = PP.read_projwfc(os.path.join(soc_dir, "au_so_projwfc.out"))
        self.assertEqual(len(pwfc["states"]), 20)
        self.assertEqual(len(pwfc["lowdin"]), 1)
        self.assertAlmostEqual(pwfc["lowdin"][0][2], 18.8198, places=4)

        bands_data = parse(
            read(os.path.join("postproc_soc", "au_so_bands.out")),
            os.path.join(soc_dir, "au_so_bands.out"),
        )
        self.assertTrue(bands_data["noncollinear"])
        bg = GAP.band_gap(bands_data)
        self.assertIsNotNone(bg)
        self.assertTrue(bg["metal"])
        self.assertIsNone(bg["gap"])


class TestDosAndFermiRegressions(unittest.TestCase):
    """Regressions for inverted spin-channel DOS counts, two-E_F alignment and E_F = 0 labels."""

    def test_inverted_fixed_mag_dos_counts_per_spin_midgap(self):
        data = parse(read("o2_quintet_fixed_scf.out"), "o2_quintet_fixed_scf.out")
        levels, desc = DOS.count_levels(data, 0.05)
        self.assertIn("each spin's midgap", desc)
        counts = DOS.states_below(data, levels, 0.05)
        self.assertAlmostEqual(counts["up"], 8.0, places=3)
        self.assertAlmostEqual(counts["down"], 4.0, places=3)
        self.assertAlmostEqual(sum(counts.values()), 12.0, places=3)

    def test_dosx_two_fermi_shares_common_x_axis_with_integrated_dos(self):
        path = os.path.join(SAMPLES, "postproc_fixmag", "fe_fm.dos")
        with gui_harness.qt_available():
            dialog = PPW.DosxDialog(None, path)
        lines = dialog.ax.get_lines()
        up_line = next(l for l in lines if l.get_label() == "spin up")
        down_line = next(l for l in lines if l.get_label() == "spin down")
        int_line = dialog.ax2.get_lines()[0]
        self.assertEqual(list(up_line.get_xdata()), list(down_line.get_xdata()))
        self.assertEqual(list(up_line.get_xdata()), list(int_line.get_xdata()))
        vlines = [
            l.get_xdata()[0]
            for l in lines
            if l.get_linestyle() == ":" and len(set(l.get_xdata())) == 1
        ]
        self.assertEqual(len(vlines), 2)
        self.assertAlmostEqual(max(vlines), 0.0, places=6)
        self.assertAlmostEqual(min(vlines), 13.322 - 13.446, places=6)

    def test_pdos_two_fermi_marks_both_spin_levels(self):
        path = os.path.join(SAMPLES, "postproc_fixmag", "fe_fm.pdos_tot")
        with gui_harness.qt_available():
            dialog = PPW.PDOSDialog(None, path)
        vlines = [
            l.get_xdata()[0]
            for l in dialog.ax.get_lines()
            if l.get_linestyle() == ":" and len(set(l.get_xdata())) == 1
        ]
        self.assertEqual(len(vlines), 2)
        self.assertAlmostEqual(max(vlines), 0.0, places=6)
        self.assertAlmostEqual(min(vlines), 13.322 - 13.446, places=6)

    def test_zero_fermi_keeps_shifted_axis_label(self):
        path = os.path.join(SAMPLES, "postproc", "si.dos")
        with gui_harness.qt_available():
            dialog = PPW.DosxDialog(None, path)
            dialog.data["fermi"] = 0.0
            dialog.update_plot()
        self.assertEqual(dialog.ax.get_xlabel(), "E - E_F (eV)")


if __name__ == "__main__":
    unittest.main()
