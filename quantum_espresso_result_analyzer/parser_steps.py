"""Ionic steps, forces, stress, energy terms, run settings and eigenvalues.

Each converged SCF (a ``!`` total-energy line) is one ionic step. The step
takes the structure that was in force when its SCF ran, and everything pw.x
printed after it up to the next SCF: forces, stress, the BFGS errors, or the
molecular-dynamics temperature and time.

The Optimization window copied from the Gaussian Result Analyzer converts
energies from Hartree, so steps carry ``energy`` in Hartree beside
``energy_ry``. Forces stay in pw.x's units: ``gradients`` are minus the force
in Ry/Bohr, and the convergence values are in Ry and Ry/Bohr.
"""

import math
import re

RY_TO_HARTREE = 0.5
_NUM = r"[-+]?\d*\.?\d+(?:[EeDd][-+]?\d+)?"

_BANG = re.compile(rf"^!+\s+total energy\s+=\s+({_NUM})\s+Ry")
_FORCE = re.compile(
    rf"^\s*atom\s+(\d+)\s+type\s+\d+\s+force\s+=\s+({_NUM})\s+({_NUM})\s+({_NUM})"
)
_TOTAL_FORCE = re.compile(rf"Total force\s+=\s+({_NUM})")
_STRESS = re.compile(rf"total\s+stress\s+\(Ry/bohr\*\*3\)\s+\(kbar\)\s+P=\s*({_NUM})")
_ENERGY_ERROR = re.compile(rf"^\s*Energy error\s+=\s+({_NUM})\s+Ry")
_GRADIENT_ERROR = re.compile(rf"^\s*Gradient error\s+=\s+({_NUM})\s+Ry/Bohr")
_CELL_ERROR = re.compile(rf"^\s*Cell gradient error\s+=\s+({_NUM})\s+kbar")
_MD_ITER = re.compile(r"Entering Dynamics:\s+iteration\s+=\s+(\d+)")
_MD_TIME = re.compile(rf"^\s*time\s+=\s+({_NUM})\s+pico-seconds")
_MD_EKIN = re.compile(rf"kinetic energy \(Ekin\)\s+=\s+({_NUM})\s+Ry")
_MD_TEMP = re.compile(rf"^\s*temperature\s+=\s+({_NUM})\s+K")
_MD_CONST = re.compile(rf"Ekin \+ Etot \(const\)\s+=\s+({_NUM})\s+Ry")
_TERM = re.compile(rf"^\s{{2,}}(\S.*?)\s*=\s*({_NUM})\s+Ry\s*$")
_MAGNET = re.compile(
    rf"^\s*(total|absolute) magnetization\s+=\s+({_NUM})\s+Bohr mag/cell"
)
_SITE_MOMENT = re.compile(
    rf"atom\s+(\d+)\s+\(R=\s*{_NUM}\)\s+charge=\s*({_NUM})\s+magn=\s*({_NUM})"
)
_KPOINT = re.compile(r"^\s*k =\s*(.*?)\s*\(\s*\d+ PWs\)\s+bands \(ev\):")
#: Eigenvalues are printed 8f9.4: neighbours can touch ("-10.1234-9.8765"), and a
#: value too wide for its field is a run of asterisks, which must keep its place.
_FLOAT = re.compile(r"\*{3,}|[-+]?\d*\.\d+(?:[EeDd][-+]?\d+)?")
_WALL = re.compile(r"^\s*PWSCF\s+:\s+(.*?)\s+CPU\s+(.*?)\s+WALL")
_PROCS = re.compile(r"running on\s+(\d+) processors")
_KLIST = re.compile(
    rf"k\(\s*\d+\)\s*=\s*\(\s*({_NUM})\s+({_NUM})\s+({_NUM})\s*\),\s*wk\s*=\s*({_NUM})"
)
_TIMING_HEADER = re.compile(r"^\s*(Called by \S+:|[A-Za-z][A-Za-z ]* routines)\s*$")
_SYMMETRY = re.compile(r"^\s*(\d+ Sym\. Ops\..*found.*|No symmetry found.*)$")
_TIMING = re.compile(
    r"^\s*(\S+)\s+:\s*(.+?)\s+CPU\s+(.+?)\s+WALL(?:\s*\(\s*(\d+)\s+calls\))?"
)

#: (label shown, text before "=" in the pw.x summary), in display order.
_SETTINGS = (
    ("Bravais-lattice index", "bravais-lattice index"),
    ("Lattice parameter (alat)", "lattice parameter (alat)"),
    ("Unit-cell volume", "unit-cell volume"),
    ("Atoms per cell", "number of atoms/cell"),
    ("Atomic types", "number of atomic types"),
    ("Electrons", "number of electrons"),
    ("Kohn-Sham states", "number of Kohn-Sham states"),
    ("Kinetic-energy cutoff", "kinetic-energy cutoff"),
    ("Charge-density cutoff", "charge density cutoff"),
    ("SCF convergence threshold", "scf convergence threshold"),
    ("Mixing beta", "mixing beta"),
)
_NOT_TERMS = ("estimated scf accuracy", "total energy", "Harris-Foulkes estimate")


def _f(text):
    return float(text.replace("D", "E").replace("d", "e"))


def _value(text):
    """A number of the eigenvalue listing; NaN for one that overflowed its field."""
    return math.nan if text.startswith("*") else _f(text)


def cell_volume(lattice):
    """Volume of a 3x3 cell (Angstrom^3), or None."""
    if len(lattice) != 3:
        return None
    a, b, c = lattice
    cross = [
        b[1] * c[2] - b[2] * c[1],
        b[2] * c[0] - b[0] * c[2],
        b[0] * c[1] - b[1] * c[0],
    ]
    return abs(sum(a[k] * cross[k] for k in range(3)))


def gradient_records(forces_ry):
    """Gradient records for the Forces window: minus the force, Ry/Bohr."""
    return [
        {"atom_idx": i, "vector": [-v for v in force]}
        for i, force in enumerate(forces_ry)
    ]


def _convergence(point):
    """The BFGS errors and the force size, in the Gaussian window's keys."""
    conv = {}
    if point.get("energy_error_ry") is not None:
        conv["energy change"] = {"value": point["energy_error_ry"]}
    if point.get("gradient_error_ry") is not None:
        conv["max gradient"] = {"value": point["gradient_error_ry"]}
    forces = point.get("forces_ry") or []
    if forces:
        squares = [v * v for force in forces for v in force]
        rms = math.sqrt(sum(squares) / len(squares))
        conv["rms gradient"] = {"value": rms}
        if "max gradient" not in conv:
            biggest = max(abs(v) for force in forces for v in force)
            conv["max gradient"] = {"value": biggest}
    if point.get("cell_error_kbar") is not None:
        conv["cell gradient"] = {"value": point["cell_error_kbar"]}
    # pw.x prints no thresholds beside these, so no value is marked as met or not.
    for value in conv.values():
        value["converged"] = "INFO"
    return conv


class _StepsParsingMixin:
    """Fills scan_steps, gradients, stress, energy terms, settings and bands."""

    def parse_steps(self):
        """One record per converged SCF, with the structure it was computed on."""
        points = []
        current = None
        lines = self.lines
        i = 0
        while i < len(lines):
            line = lines[i]
            match = _BANG.match(line)
            if match:
                current = {"line": i, "energy_ry": _f(match.group(1))}
                points.append(current)
                i += 1
                continue
            if current is None:
                i += 1
                continue
            if "Forces acting on atoms" in line:
                forces = []
                for row in lines[i + 1 :]:
                    found = _FORCE.match(row)
                    if found:
                        forces.append([_f(found.group(k)) for k in (2, 3, 4)])
                    elif forces:
                        break
                    elif row.strip():
                        break
                current["forces_ry"] = forces
                i += 1
                continue
            match = _STRESS.search(line)
            if match:
                current["pressure_kbar"] = _f(match.group(1))
                rows = []
                for row in lines[i + 1 : i + 4]:
                    values = [_f(v) for v in row.split()]
                    if len(values) == 6:
                        rows.append(values)
                if len(rows) == 3:
                    current["stress_ry_bohr3"] = [r[:3] for r in rows]
                    current["stress_kbar"] = [r[3:] for r in rows]
                i += 1
                continue
            for regex, key in (
                (_TOTAL_FORCE, "total_force_ry"),
                (_ENERGY_ERROR, "energy_error_ry"),
                (_GRADIENT_ERROR, "gradient_error_ry"),
                (_CELL_ERROR, "cell_error_kbar"),
                (_MD_TIME, "time_ps"),
                (_MD_EKIN, "ekin_ry"),
                (_MD_TEMP, "temperature_k"),
                (_MD_CONST, "constant_ry"),
            ):
                match = regex.search(line)
                if match:
                    current[key] = _f(match.group(1))
                    break
            else:
                match = _MD_ITER.search(line)
                if match:
                    current["md_step"] = int(match.group(1))
            i += 1
        structures = self.data.get("structures") or []
        md = (self.data.get("calculation") or "").endswith("md")
        steps = []
        for n, point in enumerate(points, start=1):
            before = [s for s in structures if s.get("line") is not None]
            before = [s for s in before if s["line"] < point["line"]]
            structure = before[-1] if before else None
            if structure is None:
                continue
            step = {
                "type": "md_step" if md else "opt_cycle",
                "scan_step_id": 1,
                "step": n,
                "energy": point["energy_ry"] * RY_TO_HARTREE,
                "energy_ry": point["energy_ry"],
                "atoms": structure["atoms"],
                "coords": structure["coords"],
                "lattice": structure["lattice"],
                "volume": cell_volume(structure["lattice"]),
                "convergence": _convergence(point),
                "gradients": gradient_records(point.get("forces_ry") or []),
            }
            for key in (
                "forces_ry",
                "total_force_ry",
                "pressure_kbar",
                "stress_kbar",
                "stress_ry_bohr3",
                "time_ps",
                "ekin_ry",
                "temperature_k",
                "constant_ry",
                "md_step",
            ):
                if key in point:
                    step[key] = point[key]
            steps.append(step)
        self.data["scan_steps"] = steps
        last = steps[-1] if steps else {}
        self.data["gradients"] = last.get("gradients", [])
        self.data["forces_ry"] = last.get("forces_ry", [])
        self.data["total_force_ry"] = last.get("total_force_ry")
        self.data["pressure_kbar"] = last.get("pressure_kbar")
        self.data["stress_kbar"] = last.get("stress_kbar")

    def parse_energy_terms(self):
        """The terms pw.x lists after the last converged total energy, in Ry."""
        lines = self.lines
        last = None
        for i, line in enumerate(lines):
            if _BANG.match(line):
                last = i
        terms = []
        if last is not None:
            for line in lines[last + 1 :]:
                if "convergence has been achieved" in line or "End of" in line:
                    break
                match = _TERM.match(line)
                if not match:
                    continue
                label = match.group(1).strip()
                if label.startswith(_NOT_TERMS):
                    continue
                terms.append(
                    {"label": label, "value": _f(match.group(2)), "unit": "Ry"}
                )
        self.data["energy_components"] = terms

    def parse_settings(self):
        """The run summary pw.x prints at the start, magnetization and timing."""
        settings = []
        seen = set()
        for line in self.lines:
            for label, key in _SETTINGS:
                if label in seen or key not in line or "=" not in line:
                    continue
                left, _, right = line.partition("=")
                if left.strip() != key:
                    continue
                settings.append([label, right.strip()])
                seen.add(label)
            if "Exchange-correlation" not in seen and "Exchange-correlation=" in line:
                settings.append(["Exchange-correlation", line.split("=", 1)[1].strip()])
                seen.add("Exchange-correlation")
            if "k points" not in seen and "number of k points=" in line:
                settings.append(["k points", line.split("=", 1)[1].strip()])
                seen.add("k points")
            match = _PROCS.search(line)
            if match and "MPI processes" not in seen:
                settings.append(["MPI processes", match.group(1)])
                seen.add("MPI processes")
        self.data["settings"] = settings
        magnet = {}
        moments = []
        for line in self.lines:
            match = _MAGNET.match(line)
            if match:
                magnet[match.group(1)] = _f(match.group(2))
                continue
            if "Magnetic moment per site" in line:
                moments = []
                continue
            match = _SITE_MOMENT.search(line)
            if match:
                moments.append(
                    {
                        "atom_idx": int(match.group(1)) - 1,
                        "charge": _f(match.group(2)),
                        "magnetization": _f(match.group(3)),
                    }
                )
        self.data["total_magnetization"] = magnet.get("total")
        self.data["absolute_magnetization"] = magnet.get("absolute")
        self.data["site_moments"] = moments
        self.data["wall_time"] = None
        for line in self.lines:
            match = _WALL.match(line)
            if match:
                self.data["wall_time"] = match.group(2)
        self.data["kpoint_list"] = self._kpoint_list()
        self.data["symmetry"] = None
        for line in self.lines:
            match = _SYMMETRY.match(line)
            if match:
                self.data["symmetry"] = match.group(1).strip()
                break
        self.data["timing"] = self._timing()

    def _kpoint_list(self):
        """The first k-point list (cartesian, 2pi/alat) with the weights pw.x uses."""
        for i, line in enumerate(self.lines):
            if "number of k points=" not in line:
                continue
            points = []
            for row in self.lines[i + 1 :]:
                match = _KLIST.search(row)
                if match:
                    k = [_f(match.group(n)) for n in (1, 2, 3)]
                    points.append({"k": k, "weight": _f(match.group(4))})
                elif points:
                    break
                elif row.strip() and "coord" not in row:
                    break
            return points
        return []

    def _timing(self):
        """Rows of the timing report: routine, CPU, wall, calls, and the caller group."""
        rows = []
        start = None
        for i in range(len(self.lines) - 1, -1, -1):
            if _WALL.match(self.lines[i]):
                start = i
                break
        if start is None:
            return rows
        first = start
        while first > 0 and (
            _TIMING.match(self.lines[first - 1])
            or not self.lines[first - 1].strip()
            or _TIMING_HEADER.match(self.lines[first - 1])
        ):
            first -= 1
        group = ""
        for line in self.lines[first : start + 1]:
            header = _TIMING_HEADER.match(line)
            if header:
                group = header.group(1).rstrip(":").replace("Called by ", "called by ")
                continue
            match = _TIMING.match(line)
            if not match:
                continue
            rows.append(
                {
                    "routine": match.group(1).strip(),
                    "cpu": match.group(2).strip(),
                    "wall": match.group(3).strip(),
                    "calls": int(match.group(4)) if match.group(4) else None,
                    "group": "" if match.group(1).strip() == "PWSCF" else group,
                }
            )
        return rows

    def parse_bands(self):
        """Eigenvalues (eV) at each k point of the last band listing pw.x printed."""
        lines = self.lines
        start = None
        for i, line in enumerate(lines):
            if line.strip() in (
                "End of self-consistent calculation",
                "End of band structure calculation",
            ):
                start = i
        self.data["bands"] = None
        if start is None:
            return
        channels = {"none": [], "up": [], "down": []}
        kpoints = {"none": [], "up": [], "down": []}
        channel = "none"
        i = start + 1
        while i < len(lines):
            line = lines[i]
            if "SPIN UP" in line:
                channel = "up"
            elif "SPIN DOWN" in line:
                channel = "down"
            elif _KPOINT.match(line):
                coords = [
                    _value(v) for v in _FLOAT.findall(_KPOINT.match(line).group(1))
                ]
                values = []
                j = i + 1
                while j < len(lines):
                    row = lines[j].strip()
                    if not row:
                        if values:
                            break
                        j += 1
                        continue
                    numbers = _FLOAT.findall(row)
                    if not numbers or "occupation" in row or "=" in row:
                        break
                    for v in numbers:
                        # One field per 9 characters of asterisks.
                        count = max(1, len(v) // 9) if v.startswith("*") else 1
                        values.extend([_value(v)] * count)
                    j += 1
                if len(coords) == 3 and values:
                    kpoints[channel].append(coords)
                    channels[channel].append(values)
                i = j
                continue
            elif (
                "the Fermi energ" in line
                or "highest occupied" in line
                or "Writing" in line
                or line.startswith("!")
            ):
                break
            i += 1
        if channels["up"]:
            self.data["bands"] = {
                "kpoints": kpoints["up"],
                "eigenvalues": {"up": channels["up"], "down": channels["down"]},
            }
        elif channels["none"]:
            self.data["bands"] = {
                "kpoints": kpoints["none"],
                "eigenvalues": {"none": channels["none"]},
            }
