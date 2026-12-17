"""
tests/test_real_outputs_issue16.py

The fixes of issue #16 checked against real Quantum ESPRESSO 7.4.1 output.
test_parser_issue16.py and test_postproc_issue16.py edit other samples into
the shape the QE source prints; the runs here print that shape themselves
(pw.x and its post-processing programs, ph.x, dynmat.x and matdyn.x).

Still covered only by edited samples: a pre-6.2 banner (P7), an energy of a
million rydberg (P9) and 10000 or more atoms (P5).
"""

import importlib
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(__file__))
import test_postproc_issue16 as _pp
from _parser_loader import load_standalone_parser

QE = load_standalone_parser("qe_issue16_real_parser")
BANDGAP = importlib.import_module(QE.__name__.rsplit(".", 1)[0] + ".bandgap")
P, K = _pp.P, _pp.K

PATH_LABELS = {0: "Γ", 10: "X", 15: "W", 20: "K", 21: "U", 31: "L", 41: "Γ"}

SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")


def sample(*parts):
    return os.path.join(SAMPLES, *parts)


def read(*parts):
    with open(sample(*parts), encoding="utf-8") as f:
        return f.read()


def parse(name):
    parser = QE.QEParser()
    parser.load_from_memory(read(name), name)
    return parser.data


class TestRestartedRelax(unittest.TestCase):
    """P2: restart_mode='restart' prints no BFGS or FIRE header."""

    def check(self, name, status):
        text = read(name)
        self.assertNotIn("BFGS Geometry Optimization", text)
        self.assertNotIn("Minimization using the FIRE algorithm", text)
        data = parse(name)
        self.assertEqual(data["calculation"], "relax")
        self.assertEqual(data["termination_status"], status)
        self.assertTrue(data["scan_steps"])

    def test_bfgs_restarted_and_stopped_again(self):
        self.check("si_restart_bfgs_2.out", "Terminated (stopped at max_seconds)")

    def test_fire_restarted_and_stopped_again(self):
        self.check("si_restart_fire_2.out", "Terminated (stopped at max_seconds)")

    def test_fire_restarted_to_convergence(self):
        self.check("si_restart_fire_3.out", "Terminated normally")
        self.assertIn("Begin final coordinates", read("si_restart_fire_3.out"))

    def test_first_runs_unchanged(self):
        for name in ("si_restart_bfgs_1.out", "si_restart_fire_1.out"):
            self.assertEqual(parse(name)["calculation"], "relax", name)


class TestRestartedMd(unittest.TestCase):
    """P1: a restarted Verlet run prints neither the MD header nor the time step."""

    def test_restarted_runs_are_md(self):
        for name in ("si_restart_md_2.out", "si_restart_md_3.out"):
            text = read(name)
            self.assertNotIn("Molecular Dynamics Calculation", text)
            self.assertNotIn("Time step", text)
            data = parse(name)
            self.assertEqual(data["calculation"], "md", name)
            self.assertEqual({s["type"] for s in data["scan_steps"]}, {"md_step"})

    def test_times_continue_from_the_first_run(self):
        first = parse("si_restart_md_1.out")["scan_steps"]
        second = parse("si_restart_md_2.out")["scan_steps"]
        dt = first[1]["time_ps"] - first[0]["time_ps"]
        # Each run's times are one step apart, and the restart starts one
        # step after the stopped run, within the F8.4 rounding of the printed
        # times the restart has to work from.
        self.assertAlmostEqual(
            second[0]["time_ps"], first[-1]["time_ps"] + dt, delta=1e-4
        )
        for i in range(1, len(second)):
            step = second[i]["time_ps"] - second[i - 1]["time_ps"]
            self.assertAlmostEqual(step, dt, delta=1e-4)


class TestSecondFinalBlock(unittest.TestCase):
    """P4: an lsda relax reaching zero magnetization prints final coordinates twice."""

    def test_last_final_block_shown(self):
        text = read("h2_lsda_relax.out")
        self.assertEqual(text.count("Begin final coordinates"), 2)
        self.assertIn("absolute magnetization has been found", text)
        last = text[text.rindex("Begin final coordinates") :]
        z = float(last.split("ATOMIC_POSITIONS")[1].splitlines()[2].split()[3])
        data = parse("h2_lsda_relax.out")
        self.assertAlmostEqual(data["coords"][1][2], z)
        self.assertEqual(data["termination_status"], "Terminated normally")


class TestGluedCellRow(unittest.TestCase):
    """P6: a CELL_PARAMETERS component of -100 alat or less has no blank before it."""

    def test_every_cell_read(self):
        text = read("hchain_vcrelax.out")
        self.assertIn("   0.000000000-100.000000000   0.000000000", text)
        data = parse("hchain_vcrelax.out")
        steps = text.count("CELL_PARAMETERS (alat=")
        self.assertEqual(len(data["structures"]), steps + 1)
        for structure in data["structures"]:
            # alat is 0.1 angstrom, so -100 alat is -10 angstrom.
            self.assertAlmostEqual(structure["lattice"][1][1], -10.0, places=4)
            self.assertAlmostEqual(structure["lattice"][2][2], -8.0, places=4)


class TestGrandCanonicalScf(unittest.TestCase):
    """P8: "!    total charge of GC-SCF" follows each converged GC-SCF."""

    def test_one_scf_per_step(self):
        text = read("au_gcscf_relax.out")
        self.assertIn("!    total charge of GC-SCF", text)
        data = parse("au_gcscf_relax.out")
        self.assertEqual(len(data["scan_steps"]), text.count("!    total energy"))
        self.assertEqual(data["unconverged_scf"], [])
        self.assertEqual(
            data["termination_status"], "Terminated (geometry not converged)"
        )


class TestFixedMagnetizationGap(unittest.TestCase):
    """P3: nspin=2, fixed occupations and tot_magnetization."""

    def test_triplet_channels(self):
        data = parse("o2_triplet_scf.out")
        result = BANDGAP.band_gap(data)
        self.assertEqual(result["method"], "electron count")
        self.assertFalse(result["metal"])
        up, down = result["channels"]["up"], result["channels"]["down"]
        self.assertAlmostEqual(up["vbm"]["energy"], data["homo_ev"], places=3)
        self.assertGreater(up["gap"], 0)
        self.assertGreater(down["gap"], 0)

    def test_quintet_cbm_below_the_other_vbm(self):
        # 8 up and 4 down: the down LUMO (-15.2479 eV) lies far below the
        # up HOMO (-2.0383 eV), and pw.x prints them as one HOMO/LUMO pair.
        data = parse("o2_quintet_fixed_scf.out")
        self.assertIn("(up:   8.00, down:   4.00)", read("o2_quintet_fixed_scf.out"))
        result = BANDGAP.band_gap(data)
        self.assertFalse(result["metal"])
        self.assertTrue(result["inverted"])
        rows = dict(BANDGAP.gap_rows(data))
        self.assertEqual(rows["Band gap (spin up)"], "1.6860 eV (direct)")
        self.assertEqual(rows["Band gap (spin down)"], "0.7583 eV (direct)")
        self.assertNotIn("metal", rows["Band gap"])


class TestTwoFermiEnergies(unittest.TestCase):
    """D1: tot_magnetization with smearing gives a Fermi energy per spin."""

    D = sample("postproc_fixmag")

    def test_dos_x_header(self):
        data = P.read_dosx(os.path.join(self.D, "fe_fm.dos"))
        self.assertEqual(data["fermi_spin"], {"up": 13.446, "down": 13.322})

    def test_pw_x_line(self):
        out = os.path.join(self.D, "fe_fixmag_scf.out")
        self.assertEqual(P.spin_fermi_levels(out), {"up": 13.4461, "down": 13.3222})

    def test_pdos_zeroed_at_the_higher_level(self):
        prefix, outdir = P.run_for(os.path.join(self.D, "fe_fm.pdos_tot"))
        self.assertEqual(prefix, "fe_fm")
        self.assertEqual(P.fermi_for(self.D, prefix, outdir)[0], 13.446)


class TestFermiOfTheSameOutdir(unittest.TestCase):
    """D2: two systems with the default prefix in two outdirs."""

    D = sample("postproc_outdirs")

    def test_each_pdos_takes_its_own_level(self):
        for name, level in (("sia", 6.433), ("sib", 4.905)):
            prefix, outdir = P.run_for(os.path.join(self.D, f"{name}.pdos_tot"))
            self.assertEqual(prefix, "pwscf")
            found, source = P.fermi_for(self.D, prefix, outdir)
            self.assertEqual(found, level, name)
            self.assertEqual(os.path.basename(source), f"{name}.dos")


class TestPathJumpOfWeightZero(unittest.TestCase):
    """D5: a crystal_b point of weight 0 is followed at once by the next."""

    D = sample("postproc_weight0")

    def test_labels_and_jump(self):
        bands = P.read_plot_file(os.path.join(self.D, "si_w0.bands"))
        kpoints = bands["kpoints"]
        self.assertEqual(len(kpoints), 42)
        path = K.read_input_path(os.path.join(self.D, "si_w0_bands.in"), len(kpoints))
        self.assertEqual(
            path["labels"],
            {0: "Γ", 10: "X", 15: "W", 20: "K", 21: "U", 31: "L", 41: "Γ"},
        )
        self.assertEqual(K.path_jumps(kpoints, path["jumps"]), {20})


class TestSigmaAndRepeatedRepresentation(unittest.TestCase):
    """D6 and D7: noncollinear bands.x with lsigma and lsym."""

    D = sample("postproc_sigma")

    def test_sigma_files_not_bands(self):
        for n in (1, 2, 3):
            self.assertIsNone(P.detect_kind(os.path.join(self.D, f"fe_nc.bands.{n}")))
        found = {os.path.basename(p) for _kind, p in P.find_files(self.D)}
        self.assertIn("fe_nc.bands", found)
        self.assertFalse(found & {"fe_nc.bands.1", "fe_nc.bands.2", "fe_nc.bands.3"})

    def test_count_kept_with_the_name(self):
        text = read("postproc_sigma", "fe_nc_bandsx.out")
        self.assertIn("e(  3 -  5) =     11.51252  eV     3   -->   3 G_2+", text)
        levels = P.read_bands_symmetry(os.path.join(self.D, "fe_nc_bandsx.out"))[0][
            "levels"
        ]
        self.assertEqual(levels[0][3], ["G_2+"])
        self.assertEqual(levels[2], (3, 5, 11.51252, ["3×G_2+"]))
        self.assertEqual(levels[3][3], ["2×G_2+"])


class TestDynmatDisplacements(unittest.TestCase):
    """D3, D4, D8: dynmat.x's own modes, after the acoustic sum rule and LO-TO."""

    def rows_and_modes(self, folder, out):
        path = sample(folder, out)
        rows = P.read_dynmat_out(path)["modes"]
        block, source = P.dynmat_modes(path, rows)
        return rows, block, source

    def check_lo(self, rows, block):
        self.assertEqual([round(r["cm1"], 1) for r in rows][3:], [777.7, 777.7, 953.3])
        lo = block["modes"][5]
        self.assertAlmostEqual(lo["cm1"], rows[5]["cm1"], places=1)
        # q along x: the LO displacements are along x only.
        for atom in lo["vector"]:
            self.assertAlmostEqual(abs(atom[1]), 0.0, places=6)
            self.assertAlmostEqual(abs(atom[2]), 0.0, places=6)
        self.assertGreater(abs(lo["vector"][1][0]), 0.9)

    def test_lo_from_the_default_filout(self):
        rows, block, source = self.rows_and_modes(
            "postproc_dynmat", "sic_dynmat_lo.out"
        )
        self.assertEqual(os.path.basename(source), "dynmat.out")
        self.check_lo(rows, block)

    def test_default_filout_opened_with_its_run(self):
        path = sample("postproc_dynmat", "dynmat.out")
        self.assertEqual(P.detect_kind(path), "dyn")
        dyn, dynmat = P.dyn_companion(path)
        self.assertEqual(os.path.basename(dyn), "sic.dynG")
        self.assertEqual(os.path.basename(dynmat), "sic_dynmat_lo.out")

    def test_filout_named_in_the_input(self):
        rows, block, source = self.rows_and_modes(
            "postproc_dynmat_named", "sic_dynmat_named.out"
        )
        self.assertEqual(os.path.basename(source), "sic_lo.modes")
        self.check_lo(rows, block)

    def test_blank_filout_read_from_the_output(self):
        _rows, block, source = self.rows_and_modes(
            "postproc_dynmat_blank", "sic_dynmat_blank.out"
        )
        self.assertEqual(os.path.basename(source), "sic_dynmat_blank.out")
        # No q direction: no LO-TO splitting.
        self.assertEqual([round(m["cm1"], 1) for m in block["modes"]][3:], [777.7] * 3)

    def test_xml_dyn_file_keeps_the_table(self):
        folder = "postproc_dynmat_xml"
        with self.assertRaises(ValueError):
            P.read_dyn(sample(folder, "sic.dynG.xml"))
        dyn, _dynmat = P.dyn_companion(sample(folder, "sic_xml.modes"))
        self.assertEqual(os.path.basename(dyn), "sic.dynG.xml")
        rows, block, source = self.rows_and_modes(folder, "sic_dynmat_xml.out")
        self.assertEqual(os.path.basename(source), "sic_xml.modes")
        self.check_lo(rows, block)


class TestMatdynPath(unittest.TestCase):
    """D5, D10: matdyn q paths with a weight-0 jump, in letters and in numbers."""

    def check(self, freq, modes):
        freq_path = sample("postproc_matdyn_path", freq)
        kpoints = P.read_plot_file(freq_path)["kpoints"]
        self.assertEqual(len(kpoints), 42)
        self.assertEqual(P.matdyn_labels(freq_path, 42), PATH_LABELS)
        self.assertEqual(K.path_jumps(kpoints, P.matdyn_jumps(freq_path, 42)), {20})
        modes_path = sample("postproc_matdyn_path", modes)
        self.assertEqual(P.modes_labels(modes_path, 42), PATH_LABELS)
        self.assertEqual(set(P.modes_jumps(modes_path, 42)), {20})

    def test_letter_labels(self):
        self.check("si_letters.freq", "si_letters.modes")

    def test_numbers_with_a_weight_0_point(self):
        self.check("si_w0.freq", "si_w0.modes")


if __name__ == "__main__":
    unittest.main()
