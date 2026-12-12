"""
tests/test_regression_ionic_dynamics.py

Real pw.x / projwfc.x 7.4.1 outputs of the ionic runs the earlier samples
did not cover: damped dynamics (converged and stopped at nstep), variable-
cell MD (vcsmd), MD with a stochastic-velocity-rescaling thermostat,
Langevin MD that stops on an error, and BFGS that fails or stops at nstep.
Also the pw.x and projwfc.x outputs of the k-resolved PDOS case. Every value
checked here is copied from the output itself.
"""

import os
import re
import sys
import unittest

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
from _parser_loader import load_standalone_parser

P = load_standalone_parser("qe_ionic_dynamics_parser")
PROPS = gui_harness.load_isolated("property_analysis")
G = gui_harness.load_isolated("gui")
PP = gui_harness.load_isolated("postproc")
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")
KRES = os.path.join(SAMPLES, "postproc_kresolved")

BOHR = 0.529177210903
ALAT = 10.2 * BOHR  # celldm(1) = 10.20 in every input here, Angstrom


def parse(path):
    if not os.path.isabs(path):
        path = os.path.join(SAMPLES, path)
    with open(path, encoding="utf-8") as f:
        parser = P.QEParser()
        parser.load_from_memory(f.read(), os.path.basename(path))
    return parser.data


def energies(data):
    return [s["energy_ry"] for s in data["scan_steps"]]


class Case(unittest.TestCase):
    def assertCoordsAlat(self, coords, alat_rows):
        """*coords* (Angstrom) are *alat_rows* (units of alat), as printed."""
        self.assertEqual(len(coords), len(alat_rows))
        for row, expected in zip(coords, alat_rows):
            for value, alat in zip(row, expected):
                self.assertAlmostEqual(value, alat * ALAT, places=6)

    def assertEnergies(self, data, expected):
        self.assertEqual(len(data["scan_steps"]), len(expected))
        for got, want in zip(energies(data), expected):
            self.assertAlmostEqual(got, want, places=8)


class TestDampedDynamics(Case):
    """ion_dynamics = 'damp': its own section, and a final block with the cell."""

    def test_converged(self):
        data = parse("si_damp_relax.out")
        # The final block prints the (fixed) cell: this is still a relax.
        self.assertEqual(data["calculation"], "relax")
        self.assertEqual(data["termination_status"], "Terminated normally")
        self.assertEnergies(
            data,
            [-15.86504944, -15.86818277, -15.87204739, -15.87068897,
             -15.87183578, -15.87225789, -15.87228378, -15.87229551],
        )
        self.assertEqual({s["type"] for s in data["scan_steps"]}, {"opt_cycle"})
        self.assertAlmostEqual(data["optimized_energy_ry"], -15.8722955124)
        self.assertAlmostEqual(data["final_energy_ry"], -15.87229551)
        self.assertCoordsAlat(
            data["coords"],
            [[0.0100852497, 0.0000012616, -0.0050450397],
             [0.2599147503, 0.2499987384, 0.2450450397]],
        )
        self.assertEqual(data["coords"], data["scan_steps"][-1]["coords"])
        self.assertAlmostEqual(data["scan_steps"][-1]["total_force_ry"], 0.000771)

    def test_stopped_at_nstep(self):
        data = parse("si_damp_relax_nstep.out")
        self.assertEqual(data["calculation"], "relax")
        self.assertEqual(
            data["termination_status"], "Terminated (geometry not converged)"
        )
        self.assertEqual(G.status_kind(data["termination_status"]), "warn")
        self.assertEnergies(data, [-15.86504944, -15.86818277, -15.87204739])
        self.assertIsNone(data["optimized_energy_ry"])
        # The positions printed after the third step were never computed:
        # the structure shown is the one of the last energy.
        self.assertCoordsAlat(
            data["coords"],
            [[0.0081967796, 0.0001580993, -0.0039878660],
             [0.2618032204, 0.2498419007, 0.2439878660]],
        )
        self.assertEqual(data["coords"], data["scan_steps"][-1]["coords"])


class TestVariableCellMd(Case):
    """vcsmd prints "Entering Dynamics;" with the time of the step itself."""

    def setUp(self):
        self.data = parse("si_vcmd.out")
        self.steps = self.data["scan_steps"]

    def test_type_and_status(self):
        self.assertEqual(self.data["calculation"], "vc-md")
        self.assertEqual(self.data["termination_status"], "Terminated normally")
        self.assertEqual({s["type"] for s in self.steps}, {"md_step"})

    def test_steps(self):
        self.assertEnergies(
            self.data, [-15.86504944, -15.86515629, -15.86541794, -15.86582087]
        )
        self.assertEqual([s["md_step"] for s in self.steps], [1, 2, 3, 4])
        self.assertEqual([s["time_ps"] for s in self.steps], [0.0, 0.00097, 0.00194, 0.0029])
        self.assertEqual([s["temperature_k"] for s in self.steps], [0.0, 4.0, 8.7, 15.2])
        self.assertEqual(
            [s["constant_ry"] for s in self.steps],
            [-15.84701458, -15.84701088, -15.84700720, -15.84700151],
        )
        self.assertEqual(
            [s["pressure_kbar"] for s in self.steps], [-14.29, -14.26, -14.18, -14.06]
        )

    def test_cell_follows_the_steps(self):
        # Step 1 is the input cell; each later step the "new unit-cell volume"
        # printed before its SCF.
        volumes = [s["volume"] for s in self.steps]
        for got, want in zip(volumes, [39.31370, 39.30844, 39.29527, 39.27414]):
            self.assertAlmostEqual(got, want, places=4)

    def test_final_structure_is_the_last_computed(self):
        last = self.steps[-1]
        self.assertEqual(self.data["coords"], last["coords"])
        self.assertEqual(self.data["lattice"], last["lattice"])


class TestThermostatMd(Case):
    """ion_temperature = 'svr': the usual MD section, with velocity rescaling."""

    def test_steps(self):
        data = parse("si_md_svr.out")
        self.assertEqual(data["calculation"], "md")
        self.assertEqual(data["termination_status"], "Terminated normally")
        self.assertEnergies(
            data, [-15.86401038, -15.86404261, -15.86420161, -15.86453655]
        )
        steps = data["scan_steps"]
        self.assertEqual(
            [s["temperature_k"] for s in steps],
            [25.98963732, 52.93716615, 156.24342573, 25.17621338],
        )
        self.assertEqual(
            [s["ekin_ry"] for s in steps], [0.00024691, 0.00050293, 0.00148438, 0.00023918]
        )
        for step in steps:
            # "Ekin + Etot (const)" is this step's "!" energy plus its Ekin.
            self.assertAlmostEqual(
                step["constant_ry"], step["energy_ry"] + step["ekin_ry"], places=8
            )
        for n, step in enumerate(steps):
            self.assertAlmostEqual(step["time_ps"], n * 0.0009676, places=9)
        self.assertEqual(data["coords"], steps[-1]["coords"])


class TestLangevinError(Case):
    """Langevin MD that stopped in pw.x 7.4.1 after its first SCF."""

    def test_error_termination(self):
        data = parse("si_md_langevin_error.out")
        self.assertEqual(data["calculation"], "md")
        self.assertEqual(
            data["termination_status"],
            "Error termination (seqopn: can't open a connected unit)",
        )
        self.assertEqual(data["error"]["routine"], "seqopn")
        self.assertEqual(data["error"]["code"], 4)
        self.assertEqual(G.status_kind(data["termination_status"]), "error")
        self.assertEnergies(data, [-15.86401038])
        self.assertAlmostEqual(data["scan_steps"][0]["total_force_ry"], 0.089856)


class TestBfgsNotConverged(Case):
    def test_failed(self):
        data = parse("si_relax_bfgs_failed.out")
        self.assertEqual(data["calculation"], "relax")
        self.assertEqual(
            data["termination_status"], "Terminated (geometry not converged)"
        )
        self.assertEnergies(
            data,
            [-15.86504850, -15.87085722, -15.87228918, -15.87229465,
             -15.87229605, -15.87229605, -15.87229605],
        )
        # pw.x prints "Final energy" and the final block after a failure too;
        # the status still says the geometry did not converge.
        self.assertAlmostEqual(data["optimized_energy_ry"], -15.8722960526)
        self.assertIsNone(data["bfgs"])  # no "bfgs converged" line
        rows = dict(PROPS.property_rows(data))
        self.assertEqual(rows["Status"], "Terminated (geometry not converged)")
        self.assertIn("Final energy", rows)
        self.assertCoordsAlat(
            data["coords"],
            [[0.0100009798, 0.0000001514, -0.0050008705],
             [0.2599990202, 0.2499998486, 0.2450008705]],
        )
        self.assertEqual(data["coords"], data["scan_steps"][-1]["coords"])

    def test_stopped_at_nstep(self):
        data = parse("si_relax_bfgs_nstep.out")
        self.assertEqual(data["calculation"], "relax")
        self.assertEqual(
            data["termination_status"], "Terminated (geometry not converged)"
        )
        self.assertEnergies(data, [-15.86504944, -15.87085734])
        self.assertIsNone(data["optimized_energy_ry"])
        self.assertEqual(data["coords"], data["scan_steps"][-1]["coords"])


class TestKResolvedRuns(Case):
    """The pw.x and projwfc.x outputs of the k-resolved PDOS case."""

    def test_scf(self):
        data = parse(os.path.join(KRES, "si_kres_scf.out"))
        self.assertEqual(data["calculation"], "scf")
        self.assertEqual(data["termination_status"], "Terminated normally")
        self.assertAlmostEqual(data["final_energy_ry"], -15.88456802)
        self.assertAlmostEqual(data["homo_ev"], 5.886)
        self.assertEqual(len(data["kpoint_list"]), 10)
        self.assertEqual(dict(data["settings"])["k points"], "10")

    def test_nscf(self):
        data = parse(os.path.join(KRES, "si_kres_nscf.out"))
        self.assertEqual(data["calculation"], "nscf")
        self.assertEqual(data["termination_status"], "Terminated normally")
        self.assertAlmostEqual(data["homo_ev"], 6.1787)
        self.assertAlmostEqual(data["lumo_ev"], 6.7763)
        bands = data["bands"]
        self.assertEqual(len(bands["kpoints"]), 8)
        self.assertEqual(
            bands["eigenvalues"]["none"][0],
            [-5.8852, 6.1787, 6.1787, 6.1787, 8.7333, 8.7333, 8.7333, 9.5413],
        )
        self.assertEqual(bands["kpoints"][1], [-0.25, 0.25, -0.25])
        self.assertEqual(
            bands["eigenvalues"]["none"][1],
            [-5.0722, 2.2190, 5.4137, 5.4137, 8.1725, 9.6725, 9.6725, 13.0355],
        )

    def test_projwfc(self):
        path = os.path.join(KRES, "si_kres_projwfc.out")
        self.assertEqual(PP.detect_kind(path), "projwfc")
        proj = PP.read_projwfc(path)
        self.assertEqual(len(proj["states"]), 18)
        self.assertEqual(proj["states"][1], (1, "Si", 1, 0))
        self.assertEqual(proj["states"][10], (2, "Si", 1, 0))
        self.assertEqual(len(proj["kpoints"]), 8)
        self.assertFalse(proj["spin"])
        self.assertEqual(proj["energies"][0][:2], [-5.88522, 6.17873])
        self.assertEqual(proj["weights"][0][0], {1: 0.498, 10: 0.498})
        atom, element, total, charges = proj["lowdin"][0]
        self.assertEqual((atom, element), (1, "Si"))
        self.assertAlmostEqual(total, 3.9891)
        self.assertAlmostEqual(charges["s"], 0.8200)
        self.assertAlmostEqual(charges["p"], 2.4358)
        self.assertAlmostEqual(charges["d"], 0.7333)



# ---------------------------------------------------------------------------
# Every step against the raw text
# ---------------------------------------------------------------------------

IONIC_SAMPLES = {
    "si_damp_relax": "relax",
    "si_damp_relax_nstep": "relax",
    "si_vcmd": "vc-md",
    "si_md_svr": "md",
    "si_md_langevin_error": "md",
    "si_relax_bfgs_failed": "relax",
    "si_relax_bfgs_nstep": "relax",
}

_ROW = re.compile(r"[-+]?\d*\.\d+")


def _numbers(line):
    return [float(x) for x in _ROW.findall(line)]


def raw_steps(text):
    """The steps as printed, read with nothing but line matching.

    A step ends at its "!" line. Its forces, total force and pressure follow
    that line; its positions (and cell) are the ATOMIC_POSITIONS (and
    CELL_PARAMETERS) printed before it, or the input ones for the first step.
    """
    lines = text.splitlines()
    steps = []
    positions = []
    cell = []
    i = 0
    while i < len(lines):
        line = lines[i]
        if "positions (alat units)" in line and not steps and not positions:
            j = i + 1
            while "tau(" in lines[j]:
                positions.append(_numbers(lines[j].split("=")[1]))
                j += 1
        elif line.strip().startswith("a(") and " = (" in line and not steps and len(cell) < 3:
            cell.append(_numbers(line.split("=")[1]))
        elif line.startswith("ATOMIC_POSITIONS"):
            positions = []
            j = i + 1
            while lines[j].split() and lines[j].split()[0].isalpha():
                positions.append(_numbers(lines[j])[:3])
                j += 1
        elif line.startswith("CELL_PARAMETERS"):
            cell = [_numbers(lines[i + k]) for k in (1, 2, 3)]
        elif line.startswith("!") and not line.startswith("!!"):
            steps.append(
                {"energy": _numbers(line)[0], "positions": positions, "cell": cell}
            )
        elif "Forces acting on atoms" in line and steps:
            forces = []
            j = i + 1
            while "Total force" not in lines[j] and "contrib" not in lines[j]:
                if "force =" in lines[j]:
                    forces.append(_numbers(lines[j].split("=")[1]))
                j += 1
            steps[-1].setdefault("forces", forces)
        elif "Total force =" in line and steps:
            steps[-1].setdefault("total_force", _numbers(line)[0])
        elif "P=" in line and steps:
            steps[-1].setdefault("pressure", float(line.split("P=")[1]))
        i += 1
    return steps


def read(name):
    with open(os.path.join(SAMPLES, name + ".out"), encoding="utf-8") as f:
        return f.read()


class TestEveryStepMatchesTheOutput(Case):
    """Each step's energy, forces, total force, pressure, positions and cell
    are the ones pw.x printed for that step, in every new sample."""

    def test_steps(self):
        for name in IONIC_SAMPLES:
            with self.subTest(sample=name):
                data = parse(name + ".out")
                raw = raw_steps(read(name))
                steps = data["scan_steps"]
                self.assertEqual(len(steps), len(raw))
                for n, (step, want) in enumerate(zip(steps, raw), start=1):
                    self.assertEqual(step["step"], n)
                    self.assertAlmostEqual(step["energy_ry"], want["energy"], places=8)
                    self.assertEqual(step["forces_ry"], want["forces"])
                    self.assertAlmostEqual(step["total_force_ry"], want["total_force"])
                    if "pressure" in want:
                        self.assertAlmostEqual(step["pressure_kbar"], want["pressure"])
                    self.assertCoordsAlat(step["coords"], want["positions"])
                    if name == "si_vcmd":
                        self.assertCoordsAlat(step["lattice"], want["cell"])

    def test_md_numbering(self):
        for name, kind in IONIC_SAMPLES.items():
            if not kind.endswith("md"):
                continue
            with self.subTest(sample=name):
                steps = parse(name + ".out")["scan_steps"]
                self.assertEqual({s["type"] for s in steps}, {"md_step"})
                self.assertEqual([s["md_step"] for s in steps], list(range(1, len(steps) + 1)))

    def test_highest_level_and_k_points(self):
        for name in IONIC_SAMPLES:
            with self.subTest(sample=name):
                text = read(name)
                data = parse(name + ".out")
                homo = [l for l in text.splitlines() if "highest occupied level" in l]
                self.assertAlmostEqual(data["homo_ev"], _numbers(homo[-1])[0])
                self.assertIsNone(data["fermi_energy_ev"])
                self.assertIsNone(data["total_magnetization"])
                nks = re.findall(r"number of k points=\s+(\d+)", text)[-1]
                self.assertEqual(dict(data["settings"])["k points"], nks)

    def test_final_energy_is_the_last_step(self):
        for name in IONIC_SAMPLES:
            with self.subTest(sample=name):
                data = parse(name + ".out")
                self.assertAlmostEqual(
                    data["final_energy_ry"], data["scan_steps"][-1]["energy_ry"]
                )


class TestVolumeSetting(Case):
    """The settings table shows the volume of the cell the results belong to."""

    def test_vc_md_stopped_at_step_limit(self):
        # pw.x prints a fifth cell (264.83843) when it stops, but never
        # computes it; the last computed cell is 265.03505 a.u.^3.
        data = parse("si_vcmd.out")
        self.assertEqual(dict(data["settings"])["Unit-cell volume"], "265.03505 (a.u.)^3")
        self.assertAlmostEqual(data["scan_steps"][-1]["volume"], 39.27414, places=5)

    def test_fixed_cell(self):
        data = parse("si_damp_relax.out")
        self.assertEqual(dict(data["settings"])["Unit-cell volume"], "265.30200 (a.u.)^3")

    def test_vc_relax_unchanged(self):
        data = parse("si_vcrelax.out")
        self.assertEqual(dict(data["settings"])["Unit-cell volume"], "259.5505 (a.u.)^3")


# ---------------------------------------------------------------------------
# Runs that are still going or were killed
# ---------------------------------------------------------------------------

_CUT_MARKERS = (
    "!",
    "ATOMIC_POSITIONS",
    "CELL_PARAMETERS",
    "Forces acting",
    "     atom    1 type",
    "Total force",
    "Entering Dynamics",
    "Begin final coordinates",
    "End final coordinates",
    "     iteration #",
)


def cut_points(lines, every=7):
    """Every *every*-th line, plus the lines on both sides of each marker."""
    points = set(range(0, len(lines), every))
    for n, line in enumerate(lines):
        if line.lstrip(" ").startswith(_CUT_MARKERS) or line.startswith(_CUT_MARKERS):
            points.update((n, n + 1, n + 2))
    return sorted(p for p in points if p < len(lines))


class TestTruncatedOutputs(Case):
    """The same outputs cut at many points, as a running or killed job leaves
    them: no crash, no step that the full run doesn't have, no other
    calculation type, never "Terminated normally" before JOB DONE, and a structure and forces
    that belong to a computed step."""

    def check_prefixes(self, name, kind):
        full_text = read(name)
        full = parse(name + ".out")
        full_energies = energies(full)
        lines = full_text.splitlines(True)
        for n in cut_points(lines):
            text = "".join(lines[:n])
            with self.subTest(sample=name, lines=n):
                parser = P.QEParser()
                parser.load_from_memory(text, name + ".out")
                data = parser.data
                PROPS.property_rows(data)
                got = energies(data)
                self.assertEqual(got, full_energies[: len(got)])
                if not (kind == "nscf" and data["calculation"] == "bands"):
                    self.assertIn(data["calculation"], (None, kind))
                if "JOB DONE" not in text:
                    self.assertNotEqual(data["termination_status"], "Terminated normally")
                steps = data["scan_steps"]
                for step in steps:
                    self.assertIn(len(step.get("forces_ry") or []), (0, 2))
                if steps and kind != "scf" and "Begin final" not in text:
                    self.assertEqual(data["coords"], steps[-1]["coords"])

    def test_ionic_samples(self):
        for name, kind in IONIC_SAMPLES.items():
            self.check_prefixes(name, kind)

    def test_k_resolved_runs(self):
        self.check_prefixes("postproc_kresolved/si_kres_scf", "scf")
        self.check_prefixes("postproc_kresolved/si_kres_nscf", "nscf")

    def test_killed_in_the_middle_of_a_forces_block(self):
        lines = read("si_md_svr").splitlines(True)
        second_atom = [
            n for n, l in enumerate(lines) if l.startswith("     atom    2 type")
        ][1]
        parser = P.QEParser()
        parser.load_from_memory("".join(lines[:second_atom]), "x.out")
        steps = parser.data["scan_steps"]
        self.assertEqual(len(steps), 2)
        self.assertEqual(len(steps[0]["forces_ry"]), 2)
        self.assertNotIn("forces_ry", steps[1])

    def test_damped_relax_killed_inside_its_final_block(self):
        lines = read("si_damp_relax").splitlines(True)
        begin = next(n for n, l in enumerate(lines) if "Begin final coordinates" in l)
        for n in range(begin + 1, begin + 12):
            with self.subTest(lines=n):
                parser = P.QEParser()
                parser.load_from_memory("".join(lines[:n]), "x.out")
                self.assertEqual(parser.data["calculation"], "relax")

    def test_running_hybrid_shows_no_inner_energies(self):
        # Before the first "!!" line, the "!" lines are inner SCF loops of
        # one geometry, not steps.
        lines = read("si_pbe0_scf").splitlines(True)
        bang = [n for n, l in enumerate(lines) if l.startswith("!")]
        outer = next(n for n in bang if lines[n].startswith("!!"))
        inner = [n for n in bang if n < outer]
        self.assertGreater(len(inner), 1)
        parser = P.QEParser()
        parser.load_from_memory("".join(lines[: inner[-1] + 1]), "x.out")
        steps = parser.data["scan_steps"]
        self.assertLessEqual(len(steps), 1)
        self.assertAlmostEqual(parser.data["final_energy_ry"], _numbers(lines[inner[-1]])[0])


# ---------------------------------------------------------------------------
# The k-resolved projwfc.x files
# ---------------------------------------------------------------------------


class TestKResolvedPdosFiles(Case):
    """projwfc.x with kresolveddos: the plugin refuses every file of the set,
    and the columns it reads are the printed ones."""

    FILES = (
        ("si_kres.pdos_tot", 4),
        ("si_kres.pdos_atm#1(Si)_wfc#1(s)", 4),
        ("si_kres.pdos_atm#1(Si)_wfc#2(p)", 6),
        ("si_kres.pdos_atm#1(Si)_wfc#3(d)", 8),
        ("si_kres.pdos_atm#2(Si)_wfc#1(s)", 4),
        ("si_kres.pdos_atm#2(Si)_wfc#2(p)", 6),
        ("si_kres.pdos_atm#2(Si)_wfc#3(d)", 8),
    )

    def test_every_file_is_refused(self):
        for name, _ in self.FILES:
            with self.subTest(file=name):
                path = os.path.join(KRES, name)
                self.assertEqual(PP.detect_kind(path), "pdos")
                with self.assertRaises(ValueError) as caught:
                    PP.read_pdos(path)
                self.assertIn("kresolveddos", str(caught.exception))

    def test_found_once(self):
        self.assertEqual(
            sorted(kind for kind, _ in PP.find_files(KRES)), ["pdos", "projwfc"]
        )

    def test_columns(self):
        for name, width in self.FILES:
            with self.subTest(file=name):
                header, rows = PP.read_columns(os.path.join(KRES, name))
                self.assertTrue(header.startswith("# ik"))
                self.assertEqual(len(rows), 8 * 231)  # 8 k points, 231 energies
                self.assertEqual({len(r) for r in rows}, {width})
                self.assertEqual(rows[0][:2], [1.0, -6.293])
                self.assertEqual(rows[-1][:2], [8.0, 16.707])
                if width > 4:
                    # ldos is the sum of its m components, to the printed digits.
                    for row in rows:
                        self.assertAlmostEqual(row[2], sum(row[3:]), delta=0.011)

    def test_each_k_point_holds_every_band(self):
        # nbnd = 8 and DeltaE = 0.1 eV: each k point's DOS integrates to 8.
        _, rows = PP.read_columns(os.path.join(KRES, "si_kres.pdos_tot"))
        self.assertEqual(rows[:2], [[1.0, -6.293, 0.000512, 0.00051], [1.0, -6.193, 0.0245, 0.0244]])
        for k in range(1, 9):
            total = sum(r[2] for r in rows if r[0] == k) * 0.1
            self.assertAlmostEqual(total, 8.0, delta=0.002)


if __name__ == "__main__":
    unittest.main()
