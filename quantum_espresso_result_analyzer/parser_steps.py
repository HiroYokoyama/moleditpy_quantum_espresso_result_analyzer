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

import bisect
import logging
import math
import re

from .parser_electronic import converged_energy_lines
from .parser_structure import is_isolated

RY_TO_HARTREE = 0.5
_NUM = r"[-+]?\d*\.?\d+(?:[EeDd][-+]?\d+)?"

#: The energy is F17.8: from 1e6 Ry on, it touches the "=".
_BANG = re.compile(rf"^!+\s+total energy\s+=\s*({_NUM})\s+Ry")
#: pw.x writes the atom as I4 and the type as I2: past 9999 atoms (or 99
#: types) the field is asterisks, and the row still holds a force.
_FORCE = re.compile(
    rf"^\s*atom\s+(\d+|\*+)\s+type\s+(?:\d+|\*+)\s+force\s+=\s*({_NUM})\s*({_NUM})\s*({_NUM})"
)
_TOTAL_FORCE = re.compile(rf"Total force\s+=\s+({_NUM})")
_STRESS = re.compile(rf"total\s+stress\s+\(Ry/bohr\*\*3\)\s+\(kbar\)\s+P=\s*({_NUM})")
_ENERGY_ERROR = re.compile(rf"^\s*Energy error\s+=\s+({_NUM})\s+Ry")
_GRADIENT_ERROR = re.compile(rf"^\s*Gradient error\s+=\s+({_NUM})\s+Ry/Bohr")
_CELL_ERROR = re.compile(rf"^\s*Cell gradient error\s+=\s+({_NUM})\s+kbar")
#: The ionic thresholds of the header (etot_conv_thr, forc_conv_thr, press_conv_thr).
_THRESHOLDS = (
    ("energy change", re.compile(rf"^\s*energy convergence thresh\.\s*=\s*({_NUM})")),
    ("max gradient", re.compile(rf"^\s*force convergence thresh\.\s*=\s*({_NUM})")),
    ("cell gradient", re.compile(rf"^\s*press convergence thresh\.\s*=\s*({_NUM})")),
)
_MD_ITER = re.compile(r"Entering Dynamics:\s+iteration\s+=\s+(\d+)")
_MD_TIME = re.compile(rf"^\s*time\s+=\s+({_NUM})\s+pico-seconds")
#: "Time step             =    20.00 a.u.,  0.9676 femto-seconds"
_MD_DT = re.compile(rf"^\s*Time step\s+=\s+{_NUM}\s+a\.u\.,\s+({_NUM})\s+femto-seconds")
#: The time pw.x prints is F8.4 picoseconds, so within half its last digit.
_MD_TIME_ROUNDING_PS = 0.5e-4
#: vcsmd (variable-cell MD, damped cell dynamics) prints the time of the
#: step itself, and its conserved energy as "Etot":
#: "Entering Dynamics;  it =     2   time =  0.00097 pico-seconds",
#: "Ekin =     0.00011296 Ry    T =    4.0 K  Etot =      -15.84701088".
_VCSMD_STEP = re.compile(
    rf"Entering Dynamics;\s+it\s+=\s+(\d+)\s+time\s+=\s+({_NUM})\s+pico-seconds"
)
_VCSMD_ENERGY = re.compile(
    rf"^\s*Ekin\s+=\s+({_NUM})\s+Ry\s+T\s+=\s+({_NUM})\s+K\s+Etot\s+=\s+({_NUM})"
)
_MD_EKIN = re.compile(rf"kinetic energy \(Ekin\)\s+=\s+({_NUM})\s+Ry")
_MD_TEMP = re.compile(rf"^\s*temperature\s+=\s+({_NUM})\s+K")
_MD_CONST = re.compile(rf"Ekin \+ Etot \(const\)\s+=\s+({_NUM})\s+Ry")
_TERM = re.compile(rf"^\s{{2,}}(\S.*?)\s*=\s*({_NUM})\s+Ry\s*$")
_MAGNET = re.compile(
    rf"^\s*(total|absolute) magnetization\s+=\s+({_NUM})\s+Bohr mag/cell"
)
#: Noncollinear runs print the total magnetization as a vector.
_MAGNET_VECTOR = re.compile(
    rf"^\s*total magnetization\s+=\s+({_NUM})\s+({_NUM})\s+({_NUM})\s+Bohr mag/cell"
)
_SITE_MOMENT = re.compile(
    rf"atom\s+(\d+|\*+)\s+\(R=\s*{_NUM}\)\s+charge=\s*({_NUM})\s+magn=\s*({_NUM})"
)
#: The QE 6.x form: "atom:    1    charge:  6.4627    magn:  1.9942    constr: 0.0000".
_SITE_MOMENT_6 = re.compile(
    rf"atom:\s*(\d+|\*+)\s+charge:\s*({_NUM})\s+magn:\s*({_NUM})"
)
#: The noncollinear report, one block per atom (all QE versions):
#: "atom number    1 relative position :", "charge :  6.462694  (integrated ..)",
#: "magnetization :   1.220917    0.704860    1.409836".
_NC_ATOM = re.compile(r"^\s*atom number\s+(\d+|\*+)\s+relative position")
_NC_CHARGE = re.compile(rf"^\s*charge :\s+({_NUM})")
_NC_MAGN = re.compile(rf"^\s*magnetization :\s+({_NUM})\s+({_NUM})\s+({_NUM})\s*$")
#: Ionic runs in which pw.x before 6.6 integrated the moments around the
#: starting positions instead of the current ones (fixed in QE 6.6).
_MOVING_KINDS = ("relax", "md", "vc-relax", "vc-md")
#: The plane-wave count is i6, printed as asterisks when it overflows.
_KPOINT = re.compile(r"^\s*k =\s*(.*?)\s*\(\s*[\d*]+ PWs\)\s+bands \(ev\):")
#: Eigenvalues are printed 8f9.4: neighbours can touch ("-10.1234-9.8765"), and a
#: value too wide for its field is a run of asterisks, which must keep its place.
_FLOAT = re.compile(r"\*{3,}|[-+]?\d*\.\d+(?:[EeDd][-+]?\d+)?")
#: "new unit-cell volume =    259.46938 a.u.^3 (    38.44939 Ang^3 )"
_NEW_VOLUME = re.compile(rf"^\s*new unit-cell volume\s+=\s+({_NUM})\s+a\.u\.\^3")
_WALL = re.compile(r"^\s*PWSCF\s+:\s+(.*?)\s+CPU\s+(.*?)\s+WALL")
_PROCS = re.compile(r"running on\s+(\d+) processors\b")
#: OpenMP builds: "Parallel version (MPI & OpenMP), running on 16 processor
#: cores", then the MPI processes and threads; a serial OpenMP build prints
#: "Serial multi-threaded version, running on 4 processor cores".
_MPI_COUNT = re.compile(r"^\s*Number of MPI processes:\s+(\d+)")
_THREADS = re.compile(r"^\s*Threads/MPI process:\s+(\d+)")
_SERIAL_THREADS = re.compile(
    r"Serial multi-threaded version, running on\s+(\d+) processor cores"
)
_THREAD_LABEL = "OpenMP threads per MPI process"
#: "Exchange-correlation= PBE"; QE 6.5 and older put spaces before the "=" and
#: the functional's index numbers "( 1  1  0  0 0 0)" after the name.
_FUNCTIONAL = re.compile(
    r"^\s*Exchange-correlation\s*=\s*(.*?)\s*(?:\([\s\d]*\)\s*)?$"
)
_NKS = re.compile(r"number of k points=\s*(\d+)")
_KLIST = re.compile(
    rf"k\(\s*(?:\d+|\*+)\)\s*=\s*\(\s*({_NUM})\s*({_NUM})\s*({_NUM})\s*\),\s*wk\s*=\s*({_NUM})"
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
    ("SCF convergence threshold", "convergence threshold"),  # QE 6.5 and older
    ("Mixing beta", "mixing beta"),
)
_NOT_TERMS = (
    "estimated scf accuracy",
    "total energy",
    "Harris-Foulkes estimate",
    # Printed beside the terms but not added into the total:
    "internal energy E=F+TS",
    "total all-electron energy",
    "est. exchange err",
    "->",  # the PAW breakdown of "one-center paw contrib."
)
#: What pw.x prints after the energy terms; none of it is a term.
_TERMS_END = (
    "convergence has been achieved",
    "End of",
    "Forces acting on atoms",
    "Geometry Optimization",
    "Self-consistent Calculation",
    "Dynamics",
    "total   stress",
    "EXX self-consistency reached",
    "EXX: now go back",
)
_TERMS_HEADER = "sum of the following terms"
#: Width of one eigenvalue field: pw.x prints the rows as ('  ',8f9.4).
_EIGEN_WIDTH = 9
_K_WIDTH = 7


def _f(text):
    return float(text.replace("D", "E").replace("d", "e"))


def _atom_index(text, following):
    """0-based atom index of an I4 field; *following* when it overflowed to asterisks."""
    return following if text.startswith("*") else int(text) - 1


def _value(text):
    """A number of the eigenvalue listing; NaN for one that overflowed its field."""
    return math.nan if text.startswith("*") else _f(text)


def _k_coordinates(line):
    """The coordinates on a "k =" line of the eigenvalue listing.

    pw.x writes them as 3f7.4, so one of 10 or more touches its neighbour
    ("-1.500010.2500"); an overflowed field is seven asterisks. A line without
    that layout is read number by number.
    """
    body = line.split("k =", 1)[1]
    fields = [body[n : n + _K_WIDTH].strip() for n in range(0, 3 * _K_WIDTH, _K_WIDTH)]
    if all(re.fullmatch(r"\*+|-?\d*\.\d{4}", field) for field in fields):
        return [_value(field) for field in fields]
    coords = []
    for v in _FLOAT.findall(_KPOINT.match(line).group(1)):
        count = max(1, len(v) // _K_WIDTH) if v.startswith("*") else 1
        coords.extend([_value(v)] * count)
    return coords


def _eigen_row(row):
    """The values of one eigenvalue row read as fixed fields, or None.

    pw.x writes ('  ',8f9.4): two spaces, then 9-character fields, so values
    of 1000 eV or more touch their neighbours and an overflowed field is
    nine asterisks. None when the row does not have that layout.
    """
    body = row[2:] if row.startswith("  ") else row
    body = body.rstrip()
    if not body or len(body) % _EIGEN_WIDTH:
        return None
    values = []
    for k in range(0, len(body), _EIGEN_WIDTH):
        field = body[k : k + _EIGEN_WIDTH].strip()
        if not field:
            return None
        if field == "*" * len(field):
            values.append(math.nan)
            continue
        if "." not in field:
            return None
        try:
            values.append(_f(field))
        except ValueError:
            return None
    return values


def _regex_row(row):
    """The values of one eigenvalue row found by pattern, for other layouts."""
    values = []
    for v in _FLOAT.findall(row):
        # One field per 9 characters of asterisks.
        count = max(1, len(v) // 9) if v.startswith("*") else 1
        values.extend([_value(v)] * count)
    return values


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


def _axes_of(free_axes, i):
    """[x, y, z] that atom *i* may move along (all, without constraints)."""
    if free_axes and i < len(free_axes):
        return free_axes[i]
    return [True, True, True]


def gradient_records(forces_ry, free_axes=None):
    """Gradient records for the Forces window: minus the force, Ry/Bohr.

    pw.x prints the whole force on each atom, then zeroes the components
    that if_pos fixes before the total force and the optimizer see them; the
    records keep only the components that act, and mark fixed atoms.
    """
    records = []
    for i, force in enumerate(forces_ry):
        axes = _axes_of(free_axes, i)
        record = {
            "atom_idx": i,
            "vector": [-v if free else 0.0 for v, free in zip(force, axes)],
        }
        if not all(axes):
            record["fixed_axes"] = [k for k, free in zip("xyz", axes) if not free]
        records.append(record)
    return records


def _free_components(forces, free_axes):
    """The force components that act: those of the axes atoms may move along."""
    return [
        v
        for i, force in enumerate(forces)
        for v, free in zip(force, _axes_of(free_axes, i))
        if free
    ]


def _convergence(point, free_axes=None, thresholds=None):
    """The BFGS errors and the force size, in the Gaussian window's keys.

    The RMS and largest force count only the components that may move, as
    pw.x's total force and its optimizer do. With the header's *thresholds*
    ({key: value}) each of the three pw.x tests (energy error, largest force
    or gradient error, cell gradient error) carries its tolerance and is
    marked YES when below it, as pw.x compares them; the RMS force has no
    threshold of its own and stays INFO.
    """
    conv = {}
    if point.get("energy_error_ry") is not None:
        conv["energy change"] = {"value": point["energy_error_ry"]}
    if point.get("gradient_error_ry") is not None:
        conv["max gradient"] = {"value": point["gradient_error_ry"]}
    components = _free_components(point.get("forces_ry") or [], free_axes)
    if components:
        rms = math.sqrt(sum(v * v for v in components) / len(components))
        conv["rms gradient"] = {"value": rms}
        if "max gradient" not in conv:
            conv["max gradient"] = {"value": max(abs(v) for v in components)}
    if point.get("cell_error_kbar") is not None:
        conv["cell gradient"] = {"value": point["cell_error_kbar"]}
    thresholds = thresholds or {}
    for key, value in conv.items():
        limit = thresholds.get(key)
        if limit is None:
            value["converged"] = "INFO"
            continue
        value["tolerance"] = limit
        value["converged"] = "YES" if abs(value["value"]) < limit else "NO"
    return conv


def ionic_thresholds(lines):
    """{convergence key: threshold} from the header; MD zeroes them, so {} there."""
    found = {}
    for line in lines:
        if "Self-consistent Calculation" in line:
            break  # the header is over
        for key, pattern in _THRESHOLDS:
            match = pattern.match(line)
            if match and key not in found:
                value = _f(match.group(1))
                if value is not None and value > 0:
                    found[key] = value
        if len(found) == len(_THRESHOLDS):
            break
    return found


def _dt_from_times(points):
    """The MD time step in ps from the printed step times, or None.

    A restarted MD does not print "Time step" again; the F8.4 times of its
    first and last steps give it.
    """
    timed = [
        p
        for p in points
        if "time_ps" in p and "md_step" in p and not p.get("time_is_step")
    ]
    if len(timed) < 2 or timed[-1]["md_step"] == timed[0]["md_step"]:
        return None
    return (timed[-1]["time_ps"] - timed[0]["time_ps"]) / (
        timed[-1]["md_step"] - timed[0]["md_step"]
    )


def _md_step_times(points, dt_ps, from_iteration=True):
    """Put on each MD point the time of the geometry its SCF was computed on.

    pw.x adds the time step to the elapsed time before it prints "Entering
    Dynamics", so the time printed after an SCF is that of the next
    geometry: the first SCF, at t = 0, is followed by "time = dt". The time
    of a step is therefore one time step less. Counting from the iteration
    number keeps the F8.4 rounding of the printed value out of every step
    but the offset, which is zero unless the run continues an earlier one.
    A time step estimated from the printed times is not exact enough for
    that, so each printed time is then moved back by one step instead.
    """
    if not dt_ps:
        return
    timed = [p for p in points if "time_ps" in p and not p.get("time_is_step")]
    if not timed:
        return
    first = timed[0]
    offset = None
    if from_iteration and "md_step" in first:
        offset = first["time_ps"] - first["md_step"] * dt_ps
        if abs(offset) <= _MD_TIME_ROUNDING_PS:
            offset = 0.0
    for point in timed:
        if offset is not None and "md_step" in point:
            point["time_ps"] = offset + (point["md_step"] - 1) * dt_ps
        else:
            point["time_ps"] = point["time_ps"] - dt_ps


def _parallel_rows(line, values):
    """Add the MPI processes (and OpenMP threads) that *line* states to *values*.

    The first header wins: a vc-relax prints its summary again, not these.
    """
    match = _PROCS.search(line) or _MPI_COUNT.match(line)
    if match and "MPI processes" not in values:
        values["MPI processes"] = match.group(1)
        return
    match = _SERIAL_THREADS.search(line)
    if match and "MPI processes" not in values:
        values["MPI processes"] = "1"
        values[_THREAD_LABEL] = match.group(1)
        return
    match = _THREADS.match(line)
    if match and _THREAD_LABEL not in values:
        values[_THREAD_LABEL] = match.group(1)


class _StepsParsingMixin:
    """Fills scan_steps, gradients, stress, energy terms, settings and bands."""

    def parse_steps(self):
        """One record per converged SCF, with the structure it was computed on."""
        points = []
        current = None
        lines = self.lines
        bangs = dict(converged_energy_lines(lines))
        n_lines = len(lines)
        dt_ps = None
        i = 0
        while i < n_lines:
            line = lines[i]
            if i in bangs:
                current = {"line": i, "energy_ry": bangs[i]}
                points.append(current)
                i += 1
                continue
            if "Self-consistent Calculation" in line:
                # A new SCF: what follows belongs to it, not to the last step,
                # even when it ends without a "!" line (scf_must_converge).
                current = None
                i += 1
                continue
            match = _MD_DT.match(line)
            if match and dt_ps is None:
                dt_ps = _f(match.group(1)) * 1e-3
            if current is None:
                i += 1
                continue
            if "Forces acting on atoms" in line:
                forces = []
                j = i + 1
                while j < n_lines:
                    row = lines[j]
                    found = _FORCE.match(row)
                    if found:
                        forces.append([_f(found.group(k)) for k in (2, 3, 4)])
                    elif forces or row.strip():
                        break
                    j += 1
                if j < n_lines:
                    # A block that runs to the end of the text is still being
                    # written: its forces would leave atoms out.
                    current.setdefault("forces_ry", forces)
                i = j
                continue
            match = _STRESS.search(line)
            if match:
                if "pressure_kbar" not in current:
                    current["pressure_kbar"] = _f(match.group(1))
                    rows = []
                    for row in lines[i + 1 : i + 4]:
                        tokens = re.findall(_NUM, row)
                        if len(tokens) == 6:
                            try:
                                rows.append([_f(v) for v in tokens])
                            except ValueError:
                                continue  # a row cut short by a running job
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
                    current.setdefault(key, _f(match.group(1)))
                    break
            else:
                match = _MD_ITER.search(line)
                if match:
                    current.setdefault("md_step", int(match.group(1)))
                match = _VCSMD_STEP.search(line)
                if match:
                    current.setdefault("md_step", int(match.group(1)))
                    current.setdefault("time_ps", _f(match.group(2)))
                    current["time_is_step"] = True  # not one step ahead
                match = _VCSMD_ENERGY.match(line)
                if match:
                    for key, k in (("ekin_ry", 1), ("temperature_k", 2), ("constant_ry", 3)):
                        current.setdefault(key, _f(match.group(k)))
            i += 1
        structures = [
            s for s in self.data.get("structures") or [] if s.get("line") is not None
        ]
        structure_lines = [s["line"] for s in structures]
        md = (self.data.get("calculation") or "").endswith("md")
        free_axes = self.data.get("free_axes")
        thresholds = {} if md else ionic_thresholds(self.lines)
        if dt_ps is None and md:
            _md_step_times(points, _dt_from_times(points), from_iteration=False)
        else:
            _md_step_times(points, dt_ps)
        steps = []
        for point in points:
            before = bisect.bisect_left(structure_lines, point["line"])
            structure = structures[before - 1] if before else None
            if structure is None:
                continue
            step = {
                "type": "md_step" if md else "opt_cycle",
                "scan_step_id": 1,
                "step": len(steps) + 1,
                "energy": point["energy_ry"] * RY_TO_HARTREE,
                "energy_ry": point["energy_ry"],
                "atoms": structure["atoms"],
                "coords": structure["coords"],
                "lattice": structure["lattice"],
                "volume": cell_volume(structure["lattice"]),
                "convergence": _convergence(point, free_axes, thresholds),
                "gradients": gradient_records(point.get("forces_ry") or [], free_axes),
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
        self._final_from_last_step(steps)

    def _final_from_last_step(self, steps):
        """Make the shown structure the last one an SCF was computed on.

        An md run, or a relax that never printed "Begin final coordinates",
        prints the next positions after its last SCF; those were never
        evaluated, so the final energy and forces belong to the last step.
        """
        calculation = self.data.get("calculation") or ""
        relax = calculation in ("relax", "vc-relax")
        if not steps or not (
            calculation.endswith("md")
            or (relax and not getattr(self, "_has_final_block", False))
        ):
            return
        last = steps[-1]
        self.data["atoms"] = last["atoms"]
        self.data["coords"] = last["coords"]
        self.data["lattice"] = last["lattice"]
        self.data["isolated_molecule"] = is_isolated(last["coords"], last["lattice"])

    def parse_energy_terms(self):
        """The terms pw.x lists after the last converged total energy, in Ry.

        Only additive terms are kept. The list ends at the first blank line
        after a term (a blank line just before the "sum of the following
        terms" header, after a smearing term, does not end it), so the BFGS
        and MD lines printed later in Ry never become terms.
        """
        lines = self.lines
        found = converged_energy_lines(lines)
        terms = []
        if found:
            header = False
            after_header = 0
            for i in range(found[-1][0] + 1, len(lines)):
                line = lines[i]
                if any(end in line for end in _TERMS_END):
                    break
                if _TERMS_HEADER in line:
                    header = True
                    continue
                if not line.strip():
                    if header and after_header:
                        break
                    if not header and terms and not self._terms_header_follows(i):
                        break
                    continue
                match = _TERM.match(line)
                if not match:
                    continue
                label = match.group(1).strip()
                if label.startswith(_NOT_TERMS):
                    continue
                terms.append(
                    {"label": label, "value": _f(match.group(2)), "unit": "Ry"}
                )
                if header:
                    after_header += 1
        self.data["energy_components"] = terms

    def _terms_header_follows(self, i):
        """Whether the next non-blank line after *i* is the energy-terms header."""
        for j in range(i + 1, min(i + 4, len(self.lines))):
            if self.lines[j].strip():
                return _TERMS_HEADER in self.lines[j]
        return False

    def _stale_moments_warning(self, moments):
        """A note when pw.x before 6.6 printed the moments of a moving run.

        Up to QE 6.5 pw.x set up the integration spheres once, around the
        starting positions, so in relax and MD runs the per-site charges and
        moments do not follow the atoms (fixed in QE 6.6).
        """
        if not moments or self.data.get("calculation") not in _MOVING_KINDS:
            return None
        match = re.match(r"(\d+)\.(\d+)", self.data.get("version") or "")
        if not match or (int(match.group(1)), int(match.group(2))) >= (6, 6):
            return None
        return (
            f"pw.x {self.data['version']} computed these moments on spheres "
            "around the starting positions, not the current ones "
            "(fixed in QE 6.6)"
        )

    def parse_settings(self):
        """The run summary pw.x prints at the start, magnetization and timing.

        vc-relax prints the summary again for its final SCF, with the new
        volume, k points and threshold, so a later value replaces an earlier
        one. A volume printed after the last summary ("new unit-cell volume",
        from a run that stopped before its final SCF) replaces it too.
        """
        values = {}
        volume_line = -1
        for n, line in enumerate(self.lines):
            if n and n % 65536 == 0:
                self._step_fraction(0.5 * n / len(self.lines))
            for label, key in _SETTINGS:
                if key not in line or "=" not in line:
                    continue
                left, _, right = line.partition("=")
                if left.strip() != key:
                    continue
                values[label] = right.strip()
                if label == "Unit-cell volume":
                    volume_line = n
            match = _FUNCTIONAL.match(line)
            if match:
                values["Exchange-correlation"] = match.group(1)
            if "number of k points=" in line:
                values["k points"] = line.split("=", 1)[1].strip()
            _parallel_rows(line, values)
        if "Unit-cell volume" in values:
            # A new cell counts once pw.x has computed it (its "!" energy) or
            # printed it as the final structure; a run that stops at its step
            # limit prints one more cell that it never computed.
            pending = None
            final_block = False
            for line in self.lines[volume_line + 1 :]:
                match = _NEW_VOLUME.match(line)
                if match:
                    pending = f"{match.group(1)} (a.u.)^3"
                elif "Begin final coordinates" in line:
                    final_block = True
                elif line.startswith("!"):
                    final_block = False
                if pending and (final_block or line.startswith("!")):
                    values["Unit-cell volume"] = pending
                    pending = None
        settings = [[label, value] for label, value in values.items()]
        self.data["settings"] = settings
        magnet = {}
        moments = []
        vector = None
        nc_site = None
        # A noncollinear run reports its starting guess before the first SCF;
        # an nscf or bands run has no SCF, and reports the density it read.
        computed = "Self-consistent Calculation" not in self.raw_content
        for line in self.lines:
            computed = computed or "Self-consistent Calculation" in line
            match = _MAGNET.match(line)
            if match:
                magnet[match.group(1)] = _f(match.group(2))
                if match.group(1) == "total":
                    vector = None
                continue
            match = _MAGNET_VECTOR.match(line)
            if match:
                # Noncollinear: the key holds one number, so keep the
                # vector's length rather than drop it.
                vector = [_f(match.group(k)) for k in (1, 2, 3)]
                magnet["total"] = math.sqrt(sum(v * v for v in vector))
                continue
            if "Magnetic moment per site" in line:
                moments = []
                continue
            match = _SITE_MOMENT.search(line) or _SITE_MOMENT_6.search(line)
            if match:
                moments.append(
                    {
                        "atom_idx": _atom_index(match.group(1), len(moments)),
                        "charge": _f(match.group(2)),
                        "magnetization": _f(match.group(3)),
                    }
                )
                continue
            match = _NC_ATOM.match(line) if computed else None
            if match:
                index = _atom_index(
                    match.group(1), moments[-1]["atom_idx"] + 1 if moments else 0
                )
                if index == 0 or (moments and index <= moments[-1]["atom_idx"]):
                    moments = []  # a new report starts
                nc_site = {"atom_idx": index, "charge": None}
                continue
            if nc_site is None:
                continue
            match = _NC_CHARGE.match(line)
            if match:
                nc_site["charge"] = _f(match.group(1))
                continue
            match = _NC_MAGN.match(line)
            if match:
                m = [_f(match.group(k)) for k in (1, 2, 3)]
                nc_site["vector"] = m
                nc_site["magnetization"] = math.sqrt(sum(v * v for v in m))
                if nc_site["charge"] is not None:
                    moments.append(nc_site)
                nc_site = None
        self.data["total_magnetization"] = magnet.get("total")
        self.data["total_magnetization_vector"] = vector
        self.data["absolute_magnetization"] = magnet.get("absolute")
        self.data["site_moments"] = moments
        self.data["site_moments_warning"] = self._stale_moments_warning(moments)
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
        """The last complete k-point list (cartesian, 2pi/alat) with its weights.

        A vc-relax prints the list again for its final SCF in the new cell,
        whose k points the eigenvalues belong to; a list cut short by a run
        still being written is passed over for the one before it.
        """
        listings = []
        for i, line in enumerate(self.lines):
            if "number of k points=" not in line:
                continue
            declared = _NKS.search(line)
            points = []
            for j in range(i + 1, len(self.lines)):
                row = self.lines[j]
                match = _KLIST.search(row)
                if match:
                    k = [_f(match.group(n)) for n in (1, 2, 3)]
                    points.append({"k": k, "weight": _f(match.group(4))})
                elif points:
                    break
                elif row.strip() and "coord" not in row:
                    break
            complete = declared is None or len(points) == int(declared.group(1))
            listings.append((complete, points))
        for complete, points in reversed(listings):
            if complete:
                return points
        return listings[0][1] if listings else []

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
                coords = _k_coordinates(line)
                values = []
                j = i + 1
                while j < len(lines):
                    row = lines[j].strip()
                    if not row:
                        if values:
                            break
                        j += 1
                        continue
                    if not _FLOAT.search(row) or "occupation" in row or "=" in row:
                        break
                    fields = _eigen_row(lines[j])
                    values.extend(fields if fields is not None else _regex_row(row))
                    j += 1
                if values and j >= len(lines):
                    # The text ends inside this k point's rows (a blank line
                    # follows a finished one): bands may still be missing.
                    break
                if values:
                    if len(coords) != 3:
                        # Kept in place: the other spin's points and the k-point list count on it.
                        logging.warning(
                            "QE: k point %d of the %s eigenvalue listing in %s has no three"
                            " coordinates; kept with unknown ones",
                            len(kpoints[channel]) + 1,
                            channel,
                            self.filename or "the output",
                        )
                        coords = [math.nan] * 3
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
