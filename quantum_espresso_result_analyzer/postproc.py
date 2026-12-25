"""Readers for the files Quantum ESPRESSO's post-processing programs write.

pw.x output holds no projections, phonons or optical constants; each comes
from a program run after it, writing its own files:

=================  ==========================================  ============
program            file                                        kind
=================  ==========================================  ============
projwfc.x          ``prefix.pdos_tot`` + ``prefix.pdos_atm#..``  ``pdos``
projwfc.x          its standard output (projections per band)  ``projwfc``
dos.x              ``fildos`` (DOS, integrated DOS, E_F)       ``dos``
bands.x            ``filband`` (+ ``.rap``), standard output   ``filband``
matdyn.x           ``flfrq`` (frequencies along the q path)    ``freq``
matdyn.x           ``fldos`` (phonon DOS, per atom)            ``phdos``
matdyn.x           ``flvec`` / ``fleig`` (modes at each q)     ``modes``
ph.x / dynmat.x    ``fildyn`` at Gamma, dynmat.x output        ``dyn``
epsilon.x          ``epsr_*.dat``, ``epsi_*.dat``, ...         ``eps``
ph.x               its standard output, with ``fpol``          ``fpol``
pp.x               cube / XSF grid (``output_format`` 6 / 5)   ``volumetric``
neb.x              its standard output, ``prefix.path``        ``neb``
=================  ==========================================  ============

The grids and NEB runs are read in volumetric.py and neb.py.

Every function is pure: no Qt, no plotting, no numpy.
"""

import glob
import logging
import math
import os
import re

from . import klabels, neb, volumetric
from .constants import BOHR_TO_ANGSTROM

CM1_PER_THZ = 33.35641
MEV_PER_CM1 = 0.12398419843
NM_PER_EV = 1239.841984
EV_PER_RY = 13.605693123
_HBAR_C_EV_CM = 1.973269804e-5

_MAX_BYTES = 200_000_000
_FLOAT = r"[-+]?\d*\.\d+(?:[EeDd][-+]?\d+)?|[-+]?\d+"

KIND_TITLES = {
    "pdos": "Projected DOS (projwfc.x)",
    "projwfc": "Fat bands / projections (projwfc.x output)",
    "dos": "DOS (dos.x)",
    "filband": "Band symmetry (bands.x)",
    "freq": "Phonon dispersion (matdyn.x)",
    "phdos": "Phonon DOS (matdyn.x)",
    "dyn": "Gamma-point modes, IR / Raman (ph.x, dynmat.x)",
    "modes": "Phonon modes along the q path (matdyn.x flvec / fleig)",
    "eps": "Dielectric function (epsilon.x)",
    "fpol": "Frequency-dependent polarizability (ph.x fpol)",
    "volumetric": "Volumetric data, work function (pp.x cube / XSF)",
    "neb": "Nudged elastic band (neb.x)",
}


def _read(path):
    if os.path.getsize(path) > _MAX_BYTES:
        raise ValueError(f"{os.path.basename(path)} is too large to read")
    with open(path, encoding="utf-8", errors="replace") as f:
        return f.read()


def _head(path, size=4096):
    try:
        with open(path, encoding="utf-8", errors="replace") as f:
            return f.read(size)
    except OSError:
        return ""


def _floats(line):
    """The numbers on a line; Fortran D exponents read as E."""
    out = []
    for token in line.replace("D", "E").replace("d", "e").split():
        try:
            out.append(float(token))
        except ValueError:
            return None
    return out


# A Fortran f/E field always has its decimal point, so fields that touch
# ("-1203.4567-1203.4567", 6f10.4 with large negative values) still split.
_PLOT_NUMBER = re.compile(r"[-+]?\d*\.\d*(?:[EeDd][-+]?\d+)?")
_PLOT_LINE = re.compile(r"\s*(?:(?:" + _PLOT_NUMBER.pattern + r")\s*)*")


def _plot_floats(line):
    """The numbers on a value line of a ``&plot`` file, or None if it holds other text."""
    if not _PLOT_LINE.fullmatch(line):
        return None
    out = []
    for token in _PLOT_NUMBER.findall(line):
        try:
            out.append(float(token.replace("D", "E").replace("d", "e")))
        except ValueError:
            return None
    return out


def _program(head):
    match = re.search(r"^\s*Program (\S+) v\.", head, re.MULTILINE)
    return match.group(1).upper() if match else None


# --------------------------------------------------------------------------
# Detection


def detect_kind(path):
    """The kind of post-processing file at *path* (see the table), or None."""
    name = os.path.basename(path)
    if re.search(r"\.pdos_tot$", name) or re.search(r"\.pdos_atm#\d+\(", name):
        return "pdos"
    if re.match(r"(epsr|epsi|eels|ieps|epstot)_.+\.dat$", name):
        return "eps"
    if volumetric.is_cube(path) or volumetric.is_xsf_grid(path):
        return "volumetric"
    if neb.is_path_file(path):
        return "neb"
    head = _head(path)
    program = _program(head)
    if program == "PROJWFC":
        return "projwfc"
    if program == "BANDS":
        return "filband"
    if program == "DYNMAT":
        return "dyn"
    if program == "NEB":
        return "neb"
    if program == "PHONON":
        return "fpol" if _holds(path, _POLARIZABILITY) else None
    stripped = head.lstrip()
    if stripped.startswith("Dynamical matrix file"):
        return "dyn"
    if stripped.startswith("diagonalizing the dynamical matrix"):
        return "dyn" if dynmat_writer(path) else "modes"
    if stripped.startswith("#") and "Int dos" in head.splitlines()[0]:
        return "dos"
    if stripped.startswith("#") and "Frequency" in head.splitlines()[0]:
        return "phdos"
    if stripped.startswith("&plot") and not stripped.startswith("&plot_rap"):
        if _is_sigma_file(path):
            return None
        return "freq" if _is_phonon_plot(path, head) else "filband"
    return None


_POLARIZABILITY = "Polarizability in cartesian axis at frequency"


def _holds(path, text):
    """True when a line of the file at *path* contains *text*."""
    try:
        with open(path, encoding="utf-8", errors="replace") as f:
            return any(text in line for line in f)
    except OSError:
        return False


def _is_sigma_file(path):
    """A bands.x ``lsigma`` file: ``<filband>.1``-``.4`` beside its filband, spin values, not energies."""
    match = re.match(r"(.+)\.[1-4]$", path)
    return bool(match) and _head(match.group(1)).lstrip().startswith("&plot")


def _is_matdyn_input(text):
    """A matdyn.x ``&input`` (q2r.x and dynmat.x inputs read a ``fildyn``)."""
    return (
        "&input" in text.lower()
        and bool(_namelist_value(text, "flfrc"))
        and not _namelist_value(text, "fildyn")
    )


def _file_value(text, key, default=None):
    """The file name a namelist gives for *key* (its default when absent)."""
    value = _namelist_value(text, key) or default
    return os.path.basename(value) if value else None


def _plot_writer(path):
    """The program ("freq" or "filband") an input beside *path* says wrote it, or None.

    matdyn.x writes ``flfrq`` (default ``matdyn.freq``), bands.x ``filband``
    (default ``bands.out``).
    """
    directory, name = os.path.split(path)
    for text in _inputs(directory).values():
        if _is_matdyn_input(text) and _file_value(text, "flfrq", "matdyn.freq") == name:
            return "freq"
        if (
            "&bands" in text.lower()
            and _file_value(text, "filband", "bands.out") == name
        ):
            return "filband"
    return None


def _is_phonon_plot(path, head):
    """A ``&plot`` file of matdyn.x (cm^-1) rather than bands.x (eV).

    The inputs beside it decide when one names the file; otherwise the name,
    the q line (matdyn.x 7.x adds the path length to the three coordinates)
    and the size of the values (phonons reach beyond 100 cm^-1).
    """
    writer = _plot_writer(path)
    if writer:
        return writer == "freq"
    name = os.path.basename(path).lower()
    if "freq" in name or name.endswith(".modes"):
        return True
    if os.path.exists(path + ".rap"):
        return False
    rows = [_plot_floats(line) or [] for line in head.splitlines()[1:]]
    if rows and len(rows[0]) == 4:
        return True
    values = [v for row in rows for v in row]
    return bool(values) and max(abs(v) for v in values) > 100.0


def find_files(directory):
    """[(kind, path)] for the post-processing files in *directory*.

    The projected DOS of one run is many files; only its ``pdos_tot`` is listed.
    """
    out = []
    try:
        names = sorted(os.listdir(directory))
    except OSError:
        return out
    for name in names:
        path = os.path.join(directory, name)
        if not os.path.isfile(path) or name.endswith((".rap", ".gp", ".gnu", ".in")):
            continue
        if "pdos_atm#" in name:
            continue
        kind = detect_kind(path)
        if kind == "eps" and not name.startswith("epsr_"):
            continue  # one entry per epsilon.x run
        if kind:
            out.append((kind, path))
    # A neb.x run: its output, rather than its prefix.path as well.
    if any(k == "neb" and not p.endswith(".path") for k, p in out):
        out = [(k, p) for k, p in out if not (k == "neb" and p.endswith(".path"))]
    return out


# --------------------------------------------------------------------------
# Columns


def _row_floats(text):
    """The numbers of a table row; a field Fortran filled with ``*`` (overflow) is NaN."""
    values = _floats(text)
    if values is not None:
        return values
    out = []
    for token in text.split():
        if token.strip("*"):
            values = _floats(token)
            if values is None:
                return None
            out += values
        else:
            out.append(math.nan)
    return out


def read_columns(path):
    """(header line, [row of floats]) of a whitespace table with '#' comments.

    An overflowed field reads as NaN, so every row keeps its place and the
    columns of sibling files stay aligned.
    """
    header = ""
    rows = []
    for number, line in enumerate(_read(path).splitlines(), start=1):
        text = line.strip()
        if not text:
            continue
        if text.startswith("#"):
            if not header:
                header = text
            continue
        values = _row_floats(text)
        if values:
            rows.append(values)
        else:
            logging.warning(
                "Post-processing: line %d of %s is not a row of numbers; left out",
                number,
                path,
            )
    return header, rows


def _column(rows, i):
    return [r[i] if i < len(r) else 0.0 for r in rows]


# --------------------------------------------------------------------------
# projwfc.x: projected DOS


_ATM = re.compile(r"\.pdos_atm#(\d+)\(([^)]+)\)_wfc#(\d+)\(([a-z])(?:_j([\d.]+))?\)$")
L_NAMES = {"s": 0, "p": 1, "d": 2, "f": 3}


def pdos_prefix(path):
    """``si`` for ``si.pdos_tot`` or ``si.pdos_atm#1(Si)_wfc#2(p)``."""
    name = os.path.basename(path)
    cut = name.find(".pdos_")
    return os.path.join(os.path.dirname(path), name[:cut]) if cut >= 0 else None


def _header_tokens(header):
    """The column names of a ``#`` header, lower case (``dosup(e)``, ``ik``, ..)."""
    return header.lstrip("#").lower().split()


def _is_spin_header(tokens):
    """A collinear spin-polarized run: separate up and down DOS columns.

    A noncollinear run without spin-orbit has one DOS column followed by
    ``pdosup(E) pdosdw(E)``, which are not channels of their own.
    """
    return "dosup(e)" in tokens or "ldosup(e)" in tokens


def read_pdos(path):
    """The projected DOS of one projwfc.x run, from any of its files.

    Returns {"energies", "spin": bool, "total": {channel: [..]},
    "sum": {channel: [..]}, "projections": [{atom, element, wfc, l, j,
    channel: [..]}], "skipped": [file names]} with channels "none" or
    "up"/"down". "total" is the DOS, "sum" the sum of the projections (it
    misses the spilling); "skipped" lists projection files whose energies do
    not match the total's.
    """
    prefix = pdos_prefix(path)
    if prefix is None:
        raise ValueError("Not a projwfc.x PDOS file")
    tot = prefix + ".pdos_tot"
    if not os.path.isfile(tot):
        raise ValueError(f"{os.path.basename(tot)} not found")
    header, rows = read_columns(tot)
    if not rows:
        raise ValueError(f"{os.path.basename(tot)} holds no data")
    tokens = _header_tokens(header)
    if tokens[:1] == ["ik"]:
        raise ValueError(
            f"{os.path.basename(tot)} was written with kresolveddos = .true.: "
            "one DOS per k point, not a projected DOS this reader sums. "
            "Run projwfc.x without kresolveddos for the projected DOS."
        )
    spin = _is_spin_header(tokens)
    out = {"energies": _column(rows, 0), "spin": spin, "projections": [], "skipped": []}
    if spin:
        out["total"] = {"up": _column(rows, 1), "down": _column(rows, 2)}
        out["sum"] = {"up": _column(rows, 3), "down": _column(rows, 4)}
    else:
        out["total"] = {"none": _column(rows, 1)}
        if "pdosup(e)" in tokens:  # noncollinear, no spin-orbit
            out["sum"] = {
                "none": [a + b for a, b in zip(_column(rows, 2), _column(rows, 3))]
            }
        else:
            out["sum"] = {"none": _column(rows, 2)}
    for atm in sorted(glob.glob(glob.escape(prefix) + ".pdos_atm#*")):
        match = _ATM.search(os.path.basename(atm))
        if not match:
            continue
        atom, element, wfc, l_name, j = match.groups()
        ahdr, arows = read_columns(atm)
        if len(arows) != len(rows):
            logging.warning(
                "Projected DOS: %s has %d energies, %s has %d; projection left out",
                atm,
                len(arows),
                tot,
                len(rows),
            )
            out["skipped"].append(os.path.basename(atm))
            continue
        entry = {
            "atom": int(atom),
            "element": element.strip(),
            "wfc": int(wfc),
            "l": l_name,
            "j": float(j) if j else None,
        }
        if spin:
            entry["up"], entry["down"] = _column(arows, 1), _column(arows, 2)
        elif "ldosup(e)" in _header_tokens(ahdr):
            # Noncollinear without spin-orbit: the local DOS comes as its two
            # spinor components, and the projection is their sum.
            entry["none"] = [
                a + b for a, b in zip(_column(arows, 1), _column(arows, 2))
            ]
        else:
            entry["none"] = _column(arows, 1)
        out["projections"].append(entry)
    out["projections"].sort(key=lambda p: (p["atom"], p["wfc"]))
    return out


def atom_label(species, atom):
    """The name of one atom: "Fe11", or "Fe1#1" for atom 1 of a species "Fe1".

    Without the mark, atom 1 of "Fe1" and atom 11 of "Fe" share a name.
    """
    mark = "#" if species[-1:].isdigit() else ""
    return f"{species}{mark}{atom}"


def group_pdos(pdos, by):
    """{label: {channel: [..]}} summed by "element", "atom", "element_l" or "atom_l"."""
    groups = {}
    channels = ("up", "down") if pdos["spin"] else ("none",)
    for p in pdos["projections"]:
        if by == "element":
            label = p["element"]
        elif by == "atom":
            label = atom_label(p["element"], p["atom"])
        elif by == "element_l":
            label = f"{p['element']} {p['l']}"
        else:
            label = f"{atom_label(p['element'], p['atom'])} {p['l']}"
        if p["j"] is not None and by in ("element_l", "atom_l"):
            label += f" j={p['j']:g}"
        target = groups.setdefault(
            label, {c: [0.0] * len(pdos["energies"]) for c in channels}
        )
        for c in channels:
            target[c] = [a + b for a, b in zip(target[c], p[c])]
    return groups


# --------------------------------------------------------------------------
# dos.x


def read_dosx(path):
    """{"energies", "dos": {channel: [..]}, "integrated": [..], "fermi", "fermi_spin"} of dos.x.

    With tot_magnetization fixed, dos.x writes the spin up and down Fermi
    energies (dos.f90: " EFermi = ",2f8.3): "fermi" is then the higher of
    the two and "fermi_spin" holds both; otherwise "fermi_spin" is None.
    """
    header, rows = read_columns(path)
    if not rows:
        raise ValueError(f"{os.path.basename(path)} holds no data")
    match = re.search(
        r"EFermi\s*=\s*(" + _FLOAT + r")(?:\s+(" + _FLOAT + r"))?\s*eV", header
    ) or re.search(r"EFermi\s*=\s*(" + _FLOAT + ")()", header)
    levels = [float(v) for v in match.groups() if v] if match else []
    out = {
        "energies": _column(rows, 0),
        "fermi": max(levels) if levels else None,
        "fermi_spin": {"up": levels[0], "down": levels[1]} if len(levels) == 2 else None,
    }
    if _is_spin_header(_header_tokens(header)):
        out["dos"] = {"up": _column(rows, 1), "down": _column(rows, 2)}
        out["integrated"] = _column(rows, 3)
    else:
        out["dos"] = {"none": _column(rows, 1)}
        out["integrated"] = _column(rows, 2)
    return out


# --------------------------------------------------------------------------
# &plot files: bands.x filband and matdyn.x flfrq


def read_plot_file(path):
    """{"kpoints": [[x,y,z]], "values": [[per band]]} of a ``&plot`` file."""
    lines = _read(path).splitlines()
    head = next((l for l in lines if l.strip()), "")
    match = re.search(r"nbnd\s*=\s*(\d+)\s*,\s*nks\s*=\s*(\d+)", head)
    if not match:
        raise ValueError(f"{os.path.basename(path)} has no &plot header")
    nbnd, nks = int(match.group(1)), int(match.group(2))
    numbers = []
    for line in lines[lines.index(head) + 1 :]:
        values = _plot_floats(line)
        if values is None:
            break
        if not values:
            continue
        numbers.append(values)
    kpoints, values = [], []
    i = 0
    while len(kpoints) < nks and i < len(numbers):
        kpoints.append(numbers[i][:3])
        i += 1
        row = []
        while len(row) < nbnd and i < len(numbers):
            row += numbers[i]
            i += 1
        values.append(row[:nbnd])
    if not kpoints or len(values[-1]) < nbnd:
        raise ValueError(f"{os.path.basename(path)} is incomplete")
    return {"kpoints": kpoints, "values": values, "nbnd": nbnd}


def read_rap(path):
    """{"high_symmetry": [bool per k], "rap": [[int per band]]} of ``filband.rap``."""
    lines = _read(path).splitlines()
    head = next((l for l in lines if l.strip()), "")
    match = re.search(r"nbnd_rap\s*=\s*(\d+)\s*,\s*nks_rap\s*=\s*(\d+)", head)
    if not match:
        raise ValueError("No &plot_rap header")
    nbnd = int(match.group(1))
    flags, raps = [], []
    rows = iter(lines[lines.index(head) + 1 :])
    for line in rows:
        fields = line.split()
        if not fields:
            continue
        flags.append(fields[-1].upper().startswith("T"))
        rap = []
        while len(rap) < nbnd:
            try:
                rap += [int(v) for v in next(rows).split()]
            except (StopIteration, ValueError):
                break
        raps.append(rap)
    return {"high_symmetry": flags, "rap": raps}


_XK = re.compile(
    r"xk=\(\s*(" + _FLOAT + r"),\s*(" + _FLOAT + r"),\s*(" + _FLOAT + r")\s*\)"
)
_SYM = re.compile(
    r"e\(\s*(\d+)\s*-\s*(\d+)\)\s*=\s*(" + _FLOAT + r")\s*eV\s+(\d+)\s*-->\s*(.*)$"
)


def read_bands_symmetry(path):
    """[{"k": [x,y,z], "group": str, "levels": [(first, last, E, names)]}] of bands.x.

    One entry per k point bands.x printed, in order; *names* are the
    notations bands.x gives for the representation (``A_1g G_1 G_1+``),
    each written ``2×A_1g`` when the representation occurs twice in the level.
    """
    out = []
    current = None
    for line in _read(path).splitlines():
        match = _XK.search(line)
        if match:
            current = {
                "k": [float(v) for v in match.groups()],
                "group": "",
                "levels": [],
            }
            out.append(current)
            continue
        if current is None:
            continue
        if "Band symmetry" in line:
            current["group"] = (
                line.split("Band symmetry,", 1)[-1].split("point group")[0].strip()
            )
            continue
        match = _SYM.search(line)
        if match:
            first, last, energy, _dim, names = match.groups()
            names = names.split()
            if names and names[0].isdigit():
                # sym_band.f90: "--> ",i3," ",a15 when the representation occurs more than once.
                count = names.pop(0)
                names = [f"{count}×{name}" for name in names]
            current["levels"].append((int(first), int(last), float(energy), names))
    return out


def _bands_inputs(directory):
    """{input path: filband name} of the bands.x inputs in *directory*."""
    return {
        p: _file_value(text, "filband", "bands.out")
        for p, text in _inputs(directory).items()
        if "&bands" in text.lower()
    }


def _filband_of_output(output, inputs):
    """The filband named by the input with *output*'s stem, or None."""
    stem = os.path.normpath(os.path.splitext(output)[0])
    return next((inputs[stem + e] for e in _INPUT_EXT if stem + e in inputs), None)


def bands_companion(path):
    """(filband path, bands.x output path) of a bands.x run, from either.

    The bands.x input with the output's stem names the filband; from the
    filband, the output is the one of the input that names it.
    """
    directory = os.path.dirname(path)
    inputs = _bands_inputs(directory)
    if _program(_head(path)) == "BANDS":
        stdout = path
        written = _filband_of_output(path, inputs)
        if written is not None:
            candidates = [os.path.join(directory, written)]
        else:
            match = re.search(r"filband\s*=\s*['\"]?([^'\"\s,]+)", _read(path))
            candidates = [os.path.join(directory, match.group(1))] if match else []
            # A filband another bands.x input names belongs to that run, and
            # with no input to say which, only a filband that is the only one
            # left can be this run's: of two, either could be.
            claimed = set(inputs.values())
            unclaimed = [
                p
                for k, p in find_files(directory)
                if k == "filband"
                and p != path
                and os.path.basename(p) not in claimed
                and _head(p).lstrip().startswith("&plot")
            ]
            if len(unclaimed) == 1:
                candidates += unclaimed
        filband = next(
            (
                c
                for c in candidates
                if os.path.isfile(c) and _head(c).lstrip().startswith("&plot")
            ),
            None,
        )
        return filband, stdout
    name = os.path.basename(path)
    for inp, filband in inputs.items():
        out = _output_of(inp) if filband == name else None
        if out and _program(_head(out)) == "BANDS":
            return path, out
    named, unnamed = [], []
    for kind, candidate in find_files(directory):
        if kind != "filband" or _program(_head(candidate)) != "BANDS":
            continue
        written = _filband_of_output(candidate, inputs)
        if written == name:
            named.append(candidate)
        elif written is None:
            unnamed.append(candidate)
    if named:
        return path, named[0]
    # An output whose input is missing is this filband's only when it is the
    # only such output: of two, either could be.
    return path, unnamed[0] if len(unnamed) == 1 else None


# --------------------------------------------------------------------------
# projwfc.x standard output: projections per band (fat bands), Lowdin charges


_STATE = re.compile(
    r"state #\s*(\d+):\s*atom\s+(\d+)\s*\(\s*(\S+?)\s*\)\s*,\s*wfc\s+(\d+)\s*\((?:j=\s*[\d.]+\s+)?l=\s*(\d+)"
)
_KLINE = re.compile(
    r"^\s*k =\s+(" + _FLOAT + r")\s+(" + _FLOAT + r")\s+(" + _FLOAT + r")"
)
_ELINE = re.compile(r"==== e\(\s*(\d+)\)\s*=\s*(" + _FLOAT + r")\s*eV")
_COMP = re.compile(r"(" + _FLOAT + r")\*\[#\s*(\d+)\]")


def read_projwfc(path):
    """The projections projwfc.x printed for each band.

    Returns {"states": {n: (atom, element, wfc, l)}, "kpoints": [..],
    "energies": [[per band]], "weights": [[{state: weight}]], "spin": bool,
    "lowdin": [(atom, element, total, {orbital: charge})]}. pw.x lists the
    k points of a spin-polarized run twice, up then down; *spin* says so and
    each half is one channel.
    """
    text = _read(path)
    states = {}
    kpoints, energies, weights = [], [], []
    lowdin = []
    block = None
    in_lowdin = False
    for line in text.splitlines():
        match = _STATE.search(line)
        if match:
            n, atom, element, wfc, l_value = match.groups()
            states[int(n)] = (int(atom), element, int(wfc), int(l_value))
            continue
        match = _KLINE.match(line)
        if match:
            kpoints.append([float(v) for v in match.groups()])
            energies.append([])
            weights.append([])
            block = None
            continue
        match = _ELINE.search(line)
        if match and energies:
            energies[-1].append(float(match.group(2)))
            block = {}
            weights[-1].append(block)
            continue
        if block is not None and ("psi =" in line or line.strip().startswith("+")):
            for value, state in _COMP.findall(line):
                block[int(state)] = block.get(int(state), 0.0) + float(value)
            continue
        if line.startswith("Lowdin Charges"):
            in_lowdin, block = True, None
            continue
        if in_lowdin:
            atom_match = re.search(
                r"Atom #\s*(\d+): total charge =\s*(" + _FLOAT + ")", line
            )
            if atom_match:
                atom, total = int(atom_match.group(1)), float(atom_match.group(2))
                element = next((s[1] for s in states.values() if s[0] == atom), "")
                if not lowdin or lowdin[-1][0] != atom:
                    lowdin.append((atom, element, total, {}))
                for orb, value in re.findall(
                    r"(\w[\w-]*)\s*=\s*(" + _FLOAT + ")", line.split(":", 1)[1]
                ):
                    if orb != "charge":
                        lowdin[-1][3][orb] = float(value)
            elif "Spilling" in line:
                in_lowdin = False
    if not states or not kpoints:
        raise ValueError("No projections found in this projwfc.x output")
    n = len(kpoints)
    spin = n % 2 == 0 and n > 0 and kpoints[: n // 2] == kpoints[n // 2 :]
    return {
        "states": states,
        "kpoints": kpoints,
        "energies": energies,
        "weights": weights,
        "spin": spin,
        "lowdin": lowdin,
    }


def fat_weights(proj, by):
    """{label: [[weight per band] per k]} summed by "element", "atom", "element_l", "atom_l"."""
    l_names = "spdf"
    labels = {}
    for n, (atom, element, _wfc, l_value) in proj["states"].items():
        l_name = l_names[l_value] if l_value < 4 else str(l_value)
        labels[n] = {
            "element": element,
            "atom": atom_label(element, atom),
            "element_l": f"{element} {l_name}",
            "atom_l": f"{atom_label(element, atom)} {l_name}",
        }[by]
    out = {
        label: [[0.0] * len(per_k) for per_k in proj["weights"]]
        for label in dict.fromkeys(labels.values())
    }
    # One pass over the weights: rescanning every state per label made
    # "Atom + orbital" grow with the square of the number of atoms.
    for k, per_k in enumerate(proj["weights"]):
        for b, band in enumerate(per_k):
            for state, w in band.items():
                label = labels.get(state)
                if label is not None:
                    out[label][k][b] += w
    return out


# --------------------------------------------------------------------------
# matdyn.x


def read_freq(path):
    """{"qpoints", "frequencies": [[cm^-1 per branch]]} of matdyn's ``flfrq``."""
    data = read_plot_file(path)
    return {"qpoints": data["kpoints"], "frequencies": data["values"]}


def read_phdos(path):
    """{"frequencies", "dos", "partial": [per atom]} of matdyn's ``fldos`` (cm^-1)."""
    _header, rows = read_columns(path)
    if not rows:
        raise ValueError(f"{os.path.basename(path)} holds no data")
    width = min(len(r) for r in rows)
    return {
        "frequencies": _column(rows, 0),
        "dos": _column(rows, 1),
        "partial": [_column(rows, i) for i in range(2, width)],
    }


def convert_frequency(value_cm1, unit):
    """cm^-1 to "cm-1", "THz" or "meV"."""
    if unit == "THz":
        return value_cm1 / CM1_PER_THZ
    if unit == "meV":
        return value_cm1 * MEV_PER_CM1
    return value_cm1


def convert_phonon_dos(dos_per_cm1, unit):
    """A phonon DOS in states/cm^-1 to states per "cm-1", "THz" or "meV".

    The DOS is a density on the frequency axis, so it scales inversely to the
    frequency: its integral stays 3 nat in every unit.
    """
    if unit == "THz":
        return dos_per_cm1 * CM1_PER_THZ
    if unit == "meV":
        return dos_per_cm1 / MEV_PER_CM1
    return dos_per_cm1


def _namelist_value(text, key):
    match = re.search(
        r"\b" + key + r"\s*=\s*(?:'([^']*)'|\"([^\"]*)\"|([^\s,/]+))",
        klabels.strip_comments(text),
        re.IGNORECASE,
    )
    if not match:
        return None
    val = next(g for g in match.groups() if g is not None).strip()
    return val or None


def matdyn_input_for(freq_path):
    """(matdyn input path, its text) whose flfrq names *freq_path*, or (None, "")."""
    directory = os.path.dirname(freq_path)
    target = os.path.basename(freq_path)
    for candidate, text in _matdyn_inputs(directory):
        if _file_value(text, "flfrq", "matdyn.freq") == target:
            return candidate, text
    return None, ""


def _matdyn_inputs(directory):
    """[(path, text)] of the matdyn.x inputs in *directory*, any file name."""
    out = []
    for candidate in sorted(glob.glob(os.path.join(glob.escape(directory), "*"))):
        if not os.path.isfile(candidate) or os.path.getsize(candidate) > 1_000_000:
            continue
        text = _head(candidate, 20000)
        if _is_matdyn_input(text):
            out.append((candidate, text))
    return out


def _namelist_end(lines):
    """Index of the line that closes the first namelist, or None.

    The closing ``/`` may stand alone or end the line of the last setting;
    a ``/`` inside a quoted file name or a ``!`` comment does not count.
    """
    started = False
    for i, line in enumerate(lines):
        text = re.sub(r"'[^']*'|\"[^\"]*\"", "''", line).split("!", 1)[0].strip()
        if not started:
            if not text.startswith("&"):
                continue
            started = True
        if text.endswith("/"):
            return i
    return None


def _qpath(text, n_qpoints):
    """{"labels", "jumps"} of the q list after a matdyn namelist (``q_in_band_form``), or None."""
    if not text or not re.search(
        r"q_in_band_form\s*=\s*\.t", klabels.strip_comments(text), re.IGNORECASE
    ):
        return None
    lines = text.splitlines()
    end = _namelist_end(lines)
    if end is None:
        return None
    return klabels._path_from_block(lines[end + 1 :], n_qpoints)  # pylint: disable=protected-access


def _qpath_labels(text, n_qpoints):
    """{q index: label} from the q list after a matdyn namelist (``q_in_band_form``)."""
    path = _qpath(text, n_qpoints)
    return path["labels"] if path else {}


def matdyn_labels(freq_path, n_qpoints):
    """{q index: label} from the comments of matdyn's q path (``q_in_band_form``)."""
    _path, text = matdyn_input_for(freq_path)
    return _qpath_labels(text, n_qpoints)


def matdyn_jumps(freq_path, n_qpoints):
    """{q index before a jump} of matdyn's q path, or None without its input."""
    _path, text = matdyn_input_for(freq_path)
    path = _qpath(text, n_qpoints)
    return path["jumps"] if path else None


def _matdyn_writer(modes_path):
    """(matdyn input text, "flvec" or "fleig") of the run that wrote *modes_path*, or (None, None).

    flvec holds displacements, fleig the eigenvectors of the dynamical matrix
    (not divided by the square root of the mass); both are laid out alike.
    """
    directory, name = os.path.split(modes_path)
    for _candidate, text in _matdyn_inputs(directory):
        for key, default in (("flvec", "matdyn.modes"), ("fleig", "matdyn.eig")):
            if _file_value(text, key, default) == name:
                return text, key
    return None, None


def modes_labels(modes_path, n_qpoints):
    """{q index: label} from the q path of the matdyn input that wrote *modes_path*."""
    text, _key = _matdyn_writer(modes_path)
    return _qpath_labels(text, n_qpoints) if text else {}


def modes_jumps(modes_path, n_qpoints):
    """{q index before a jump} of the matdyn q path that wrote *modes_path*, or None."""
    text, _key = _matdyn_writer(modes_path)
    path = _qpath(text, n_qpoints) if text else None
    return path["jumps"] if path else None


def read_fc_header(path):
    """(ibrav, celldm list, nat) from a q2r.x force-constant or ph.x dyn file header."""
    for line in _read(path).splitlines()[:6]:
        values = _floats(line)
        if values and len(values) == 9:
            return int(values[2]), values[3:9], int(values[1])
    raise ValueError("No ibrav/celldm header found")


def cubic_axes(ibrav, celldm):
    """Real-space axes (rows) in units of alat for every QE ibrav (latgen.f90), else None.

    Supports ibrav 1..14, -3, -5, -9, -12, -13 and 91 with QE's celldm(2..6)
    conventions (b/a, c/a, cos(ab/bc), cos(ac), cos(ab)). Named for the cubic
    lattices the k-point names use; all others serve the 3D view of phonon modes.
    """
    if ibrav == 1:
        return [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    if ibrav == 2:
        return [[-0.5, 0.0, 0.5], [0.0, 0.5, 0.5], [-0.5, 0.5, 0.0]]
    if ibrav == 3:
        return [[0.5, 0.5, 0.5], [-0.5, 0.5, 0.5], [-0.5, -0.5, 0.5]]
    if ibrav == -3:
        return [[-0.5, 0.5, 0.5], [0.5, -0.5, 0.5], [0.5, 0.5, -0.5]]
    if len(celldm) < 4:
        return None
    b_a, c_a, c4 = celldm[1], celldm[2], celldm[3]
    c5 = celldm[4] if len(celldm) > 4 else 0.0
    c6 = celldm[5] if len(celldm) > 5 else 0.0
    if ibrav == 4 and c_a > 0:
        return [[1.0, 0.0, 0.0], [-0.5, math.sqrt(3.0) / 2.0, 0.0], [0.0, 0.0, c_a]]
    if ibrav == 5 and -0.5 < c4 < 1.0:
        tx = math.sqrt((1.0 - c4) / 2.0)
        ty = math.sqrt((1.0 - c4) / 6.0)
        tz = math.sqrt((1.0 + 2.0 * c4) / 3.0)
        return [[tx, -ty, tz], [0.0, 2.0 * ty, tz], [-tx, -ty, tz]]
    if ibrav == -5 and -0.5 < c4 < 1.0:
        t1 = math.sqrt(1.0 + 2.0 * c4)
        t2 = math.sqrt(1.0 - c4)
        u = (t1 - 2.0 * t2) / 3.0
        v = (t1 + t2) / 3.0
        return [[u, v, v], [v, u, v], [v, v, u]]
    if ibrav == 6 and c_a > 0:
        return [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, c_a]]
    if ibrav == 7 and c_a > 0:
        return [
            [0.5, -0.5, c_a / 2.0],
            [0.5, 0.5, c_a / 2.0],
            [-0.5, -0.5, c_a / 2.0],
        ]
    if ibrav == 8 and b_a > 0 and c_a > 0:
        return [[1.0, 0.0, 0.0], [0.0, b_a, 0.0], [0.0, 0.0, c_a]]
    if ibrav == 9 and b_a > 0 and c_a > 0:
        return [[0.5, 0.5 * b_a, 0.0], [-0.5, 0.5 * b_a, 0.0], [0.0, 0.0, c_a]]
    if ibrav == -9 and b_a > 0 and c_a > 0:
        return [[0.5, -0.5 * b_a, 0.0], [0.5, 0.5 * b_a, 0.0], [0.0, 0.0, c_a]]
    if ibrav == 91 and b_a > 0 and c_a > 0:
        return [
            [1.0, 0.0, 0.0],
            [0.0, 0.5 * b_a, -0.5 * c_a],
            [0.0, 0.5 * b_a, 0.5 * c_a],
        ]
    if ibrav == 10 and b_a > 0 and c_a > 0:
        return [
            [0.5, 0.0, 0.5 * c_a],
            [0.5, 0.5 * b_a, 0.0],
            [0.0, 0.5 * b_a, 0.5 * c_a],
        ]
    if ibrav == 11 and b_a > 0 and c_a > 0:
        return [
            [0.5, 0.5 * b_a, 0.5 * c_a],
            [-0.5, 0.5 * b_a, 0.5 * c_a],
            [-0.5, -0.5 * b_a, 0.5 * c_a],
        ]
    if ibrav == 12 and b_a > 0 and c_a > 0 and abs(c4) < 1.0:
        sen = math.sqrt(1.0 - c4 * c4)
        return [[1.0, 0.0, 0.0], [b_a * c4, b_a * sen, 0.0], [0.0, 0.0, c_a]]
    if ibrav == -12 and b_a > 0 and c_a > 0 and abs(c5) < 1.0:
        sen = math.sqrt(1.0 - c5 * c5)
        return [[1.0, 0.0, 0.0], [0.0, b_a, 0.0], [c_a * c5, 0.0, c_a * sen]]
    if ibrav == 13 and b_a > 0 and c_a > 0 and abs(c4) < 1.0:
        sen = math.sqrt(1.0 - c4 * c4)
        return [
            [0.5, 0.0, -0.5 * c_a],
            [b_a * c4, b_a * sen, 0.0],
            [0.5, 0.0, 0.5 * c_a],
        ]
    if ibrav == -13 and b_a > 0 and c_a > 0 and abs(c5) < 1.0:
        sen = math.sqrt(1.0 - c5 * c5)
        return [
            [0.5, 0.5 * b_a, 0.0],
            [-0.5, 0.5 * b_a, 0.0],
            [c_a * c5, 0.0, c_a * sen],
        ]
    if (
        ibrav == 14
        and b_a > 0
        and c_a > 0
        and abs(c4) < 1.0
        and abs(c5) < 1.0
        and abs(c6) < 1.0
    ):
        singam = math.sqrt(1.0 - c6 * c6)
        term = 1.0 + 2.0 * c4 * c5 * c6 - c4 * c4 - c5 * c5 - c6 * c6
        if term <= 0.0:
            return None
        tz = math.sqrt(term / (1.0 - c6 * c6))
        return [
            [1.0, 0.0, 0.0],
            [b_a * c6, b_a * singam, 0.0],
            [c_a * c5, c_a * (c4 - c5 * c6) / singam, c_a * tz],
        ]
    return None


def matdyn_lattice(freq_path):
    """(ibrav, axes in alat) from the force constants matdyn read, or (None, None)."""
    _path, text = matdyn_input_for(freq_path)
    flfrc = _namelist_value(text, "flfrc") if text else None
    if not flfrc:
        return None, None
    fc = os.path.join(os.path.dirname(freq_path), flfrc)
    try:
        ibrav, celldm, _nat = read_fc_header(fc)
    except (OSError, ValueError):
        return None, None
    return ibrav, cubic_axes(ibrav, celldm)


def phdos_beside(freq_path):
    """A matdyn phonon DOS file in the same directory, or None.

    The fldos (default ``matdyn.dos``) of a matdyn DOS run with the same
    force constants as the run that wrote *freq_path* comes first; a DOS
    file of other force constants is never taken for it.
    """
    directory = os.path.dirname(freq_path)
    _path, text = matdyn_input_for(freq_path)
    flfrc = _file_value(text, "flfrc") if text else None
    target = os.path.basename(freq_path)
    preferred, foreign = [], set()
    for _candidate, other in _matdyn_inputs(directory):
        if not re.search(
            r"\bdos\s*=\s*\.t", klabels.strip_comments(other), re.IGNORECASE
        ):
            continue
        fldos = _file_value(other, "fldos", "matdyn.dos")
        if (flfrc and _file_value(other, "flfrc") == flfrc) or _file_value(
            other, "flfrq", "matdyn.freq"
        ) == target:
            preferred.append(fldos)
        elif flfrc:
            foreign.add(fldos)
    for fldos in preferred:
        candidate = os.path.join(directory, fldos)
        if os.path.isfile(candidate) and detect_kind(candidate) == "phdos":
            return candidate
    # With no matdyn input to say which, only a DOS file that is the only
    # one left can be this run's: of two, either could be.
    left = [
        path
        for kind, path in find_files(directory)
        if kind == "phdos" and os.path.basename(path) not in foreign
    ]
    return left[0] if len(left) == 1 else None


# --------------------------------------------------------------------------
# ph.x dyn file at Gamma, dynmat.x output


_FREQ = re.compile(
    r"freq \(\s*(\d+)\)\s*=\s*("
    + _FLOAT
    + r")\s*\[THz\]\s*=\s*("
    + _FLOAT
    + r")\s*\[cm-1\]"
)
AMU_RY = 911.444243096  # ph.x masses are in Rydberg atomic units


def read_structure_header(lines, start=0):
    """The structure at the head of a ph.x dyn or q2r.x force-constant file.

    Returns ({"ibrav", "celldm", "alat" (Angstrom), "lattice" (Angstrom rows
    or None), "atoms": [(element, [x,y,z] Angstrom)], "masses" (amu)}, index of
    the first line after it).
    """
    i = start
    while i < len(lines):
        values = _floats(lines[i])
        if values and len(values) == 9:
            break
        i += 1
    if i == len(lines):
        raise ValueError("No ntyp/nat/ibrav/celldm header found")
    head = _floats(lines[i])
    ntyp, nat, ibrav = int(head[0]), int(head[1]), int(head[2])
    celldm = head[3:9]
    alat = celldm[0] * BOHR_TO_ANGSTROM
    i += 1
    if ibrav == 0:
        while i < len(lines) and _floats(lines[i]) is None:
            i += 1  # "Basis vectors"
        axes = [_floats(lines[i + n]) or [] for n in range(3) if i + n < len(lines)]
        if len(axes) != 3 or any(len(row) != 3 for row in axes):
            raise ValueError("Unreadable basis vectors")
        i += 3
    else:
        axes = cubic_axes(ibrav, celldm)
    species = {}
    if i + ntyp + nat > len(lines):
        raise ValueError("The structure header is cut short")
    for _n in range(ntyp):
        match = re.match(r"\s*(\d+)\s+'([^']*)'\s+(" + _FLOAT + ")", lines[i])
        if not match:
            raise ValueError("Unexpected species line")
        species[int(match.group(1))] = (
            match.group(2).strip(),
            float(match.group(3).replace("D", "E")) / AMU_RY,
        )
        i += 1
    atoms, masses = [], []
    for _n in range(nat):
        values = _floats(lines[i])
        if not values or len(values) < 5 or int(values[1]) not in species:
            raise ValueError("Unexpected atom line")
        name, mass = species[int(values[1])]
        atoms.append((name, [v * alat for v in values[2:5]]))
        masses.append(mass)
        i += 1
    lattice = [[v * alat for v in row] for row in axes] if axes else None
    structure = {
        "ibrav": ibrav,
        "celldm": celldm,
        "alat": alat,
        "lattice": lattice,
        "atoms": atoms,
        "masses": masses,
    }
    return structure, i


def _mode_blocks(lines, nat=None):
    """[{"q", "modes": [{"index", "thz", "cm1", "vector"}]}] from "q = (" / "freq (" blocks.

    *vector* is the displacement of each atom (complex x, y, z) as ph.x and
    matdyn.x print it: already divided by the square root of the mass, the
    whole pattern normalized to 1.
    """
    blocks = []
    for n, line in enumerate(lines):
        text = line.strip()
        if text.startswith("q =") or text.startswith("q = ("):
            q = [float(v) for v in re.findall(_FLOAT, text.split("=", 1)[1])[:3]]
            blocks.append({"q": q, "modes": []})
            continue
        match = _FREQ.search(line)
        if not match or not blocks:
            continue
        vector = []
        for row in lines[n + 1 :]:
            if not row.strip().startswith("("):
                break
            v = _floats(row.replace("(", " ").replace(")", " ")) or []
            vector.append(
                [complex(v[2 * c], v[2 * c + 1]) for c in range(3)]
                if len(v) >= 6
                else [0j] * 3
            )
            if nat and len(vector) == nat:
                break
        blocks[-1]["modes"].append(
            {
                "index": int(match.group(1)),
                "thz": float(match.group(2)),
                "cm1": float(match.group(3)),
                "vector": vector,
            }
        )
    return [b for b in blocks if b["modes"]]


def read_dyn(path):
    """Structure and modes of a ph.x dynamical-matrix file (one q point).

    Returns the structure (see read_structure_header) with "q", "modes" (see
    _mode_blocks) and "epsilon" (3x3 or None).
    """
    lines = _read(path).splitlines()
    if not lines or not lines[0].strip().startswith("Dynamical matrix file"):
        raise ValueError("Not a ph.x dynamical-matrix file")
    out, i = read_structure_header(lines, 1)
    rest = lines[i:]
    out["epsilon"] = None
    for n, line in enumerate(rest):
        if "Dielectric Tensor" in line:
            rows = [_floats(t) for t in rest[n + 1 : n + 6] if _floats(t)]
            out["epsilon"] = rows[:3] if len(rows) >= 3 else None
            break
    diag = next(
        (n for n, l in enumerate(rest) if "Diagonalizing the dynamical matrix" in l),
        None,
    )
    blocks = _mode_blocks(rest[diag:], len(out["atoms"])) if diag is not None else []
    if not blocks:
        raise ValueError("No diagonalized modes in the dynamical-matrix file")
    out["q"] = blocks[0]["q"]
    out["modes"] = blocks[0]["modes"]
    return out


def read_modes_file(path):
    """matdyn.x's ``flvec`` or ``fleig`` file.

    Returns {"qpoints": [{"q", "modes"}], "structure" or None, "eigenvectors":
    bool}. The structure comes from the force constants (``flfrc``) of the
    matdyn input that wrote this file, when it is beside it. The vectors of
    an ``fleig`` file are eigenvectors; with the masses of that structure
    they are turned into displacements, as flvec holds them.
    """
    blocks = _mode_blocks(_read(path).splitlines())
    if not blocks:
        raise ValueError("No modes in this matdyn.x file")
    structure, key = modes_structure(path)
    eigen = key == "fleig"
    if eigen and structure:
        masses = structure["masses"]
        for block in blocks:
            for mode in block["modes"]:
                mode["vector"] = [
                    [c / math.sqrt(m) for c in d] if m > 0 else d
                    for d, m in zip(mode["vector"], masses)
                ]
    return {"qpoints": blocks, "structure": structure, "eigenvectors": eigen}


def modes_structure(path):
    """(structure of the force constants behind a matdyn modes file or None, "flvec"/"fleig"/None)."""
    text, key = _matdyn_writer(path)
    flfrc = _namelist_value(text, "flfrc") if text else None
    if not flfrc:
        return None, key
    fc = os.path.join(os.path.dirname(path), flfrc)
    try:
        structure, _i = read_structure_header(_read(fc).splitlines())
    except (OSError, ValueError, IndexError, KeyError):
        return None, key
    return structure, key


def displacements(mode):
    """Displacement of each atom (complex x, y, z), the largest scaled to 1."""
    largest = max(
        (math.sqrt(sum(abs(c) ** 2 for c in d)) for d in mode["vector"]), default=0.0
    )
    scale = 1.0 / largest if largest > 0 else 0.0
    return [[c * scale for c in d] for d in mode["vector"]]


def supercell_translations(lattice, repeats):
    """The lattice vectors (Angstrom) of an a x b x c block of cells."""
    out = []
    for i in range(repeats[0]):
        for j in range(repeats[1]):
            for k in range(repeats[2]):
                out.append(
                    [
                        i * lattice[0][c] + j * lattice[1][c] + k * lattice[2][c]
                        for c in range(3)
                    ]
                )
    return out


def mode_frame(structure, mode, q, phase, amplitude, repeats=(1, 1, 1)):
    """(elements, coords, lattice) of the structure moved along *mode*.

    The atom of a cell at R moves by amplitude * Re(u exp(i(2 pi q.R/alat + phase))),
    so a mode at q != 0 shows its wave across a supercell. *q* is cartesian in
    2pi/alat, *amplitude* in Angstrom, *phase* in radians.
    """
    lattice = structure["lattice"] or [[1.0, 0, 0], [0, 1.0, 0], [0, 0, 1.0]]
    if not structure["lattice"]:
        repeats = (1, 1, 1)
    shifts = displacements(mode)
    # A cut-short vector leaves the remaining atoms at rest rather than dropping them.
    shifts += [[0j, 0j, 0j]] * (len(structure["atoms"]) - len(shifts))
    alat = structure["alat"]
    elements, coords = [], []
    for t in supercell_translations(lattice, repeats):
        arg = 2 * math.pi * sum(qc * tc for qc, tc in zip(q, t)) / alat + phase
        factor = complex(math.cos(arg), math.sin(arg))
        for (element, pos), u in zip(structure["atoms"], shifts):
            elements.append(element)
            coords.append(
                [pos[c] + t[c] + amplitude * (u[c] * factor).real for c in range(3)]
            )
    big = (
        [[v * n for v in row] for row, n in zip(lattice, repeats)]
        if structure["lattice"]
        else []
    )
    return elements, coords, big


def dynmat_corrections(path, has_epsilon):
    """What dynmat.x did to the modes of its output *path*, in words.

    ``asr`` is 'no' by default, and without a direction for q or without the
    dielectric tensor there is no LO-TO term.
    """
    text = _read(path)
    done = "applied" if "Acoustic Sum Rule:" in text else "not applied"
    words = f"acoustic sum rule {done}"
    if "TO-LO splitting will be absent" in text:
        return words + ", no LO-TO term"
    return words + (", LO-TO term applied" if has_epsilon else "")


def read_dynmat_out(path):
    """{"fildyn", "modes": [{"index", "cm1", "thz", "ir", "raman", "depol"}]} of dynmat.x."""
    text = _read(path)
    match = re.search(r"Reading Dynamical Matrix from file (\S+)", text)
    modes = []
    in_table = False
    header = ""
    for line in text.splitlines():
        if line.startswith("# mode"):
            in_table = True
            header = line
            continue
        if in_table:
            values = _floats(line)
            if not values or len(values) < 3:
                if modes:
                    break
                continue
            mode = {"index": int(values[0]), "cm1": values[1], "thz": values[2]}
            if "IR" in header and len(values) > 3:
                mode["ir"] = values[3]
            if "Raman" in header and len(values) > 5:
                mode["raman"] = values[4]
                mode["depol"] = values[5]
            modes.append(mode)
    if not modes:
        raise ValueError("No mode table in this dynmat.x output")
    return {"fildyn": match.group(1) if match else None, "modes": modes}


def _names_file(value, name):
    """Whether *value*, a file as a program printed it, is the file *name* here.

    The input may give it with a directory ("./sic.dynG").
    """
    return bool(value) and os.path.basename(value) == name


def dyn_companion(path):
    """(dyn file, dynmat.x output) for a Gamma-point run, from either one or dynmat.x's filout."""
    directory = os.path.dirname(path)
    if _program(_head(path)) == "DYNMAT":
        out = read_dynmat_out(path)
        fildyn = os.path.join(directory, out["fildyn"]) if out["fildyn"] else None
        return (fildyn if fildyn and os.path.isfile(fildyn) else None), path
    target = os.path.basename(path)
    named = dynmat_writer(path)
    if named:
        fildyn = os.path.join(directory, named)
        fildyn = fildyn if os.path.isfile(fildyn) else None
        for kind, candidate in find_files(directory):
            if kind == "dyn" and _program(_head(candidate)) == "DYNMAT":
                try:
                    if _names_file(read_dynmat_out(candidate)["fildyn"], named):
                        return fildyn, candidate
                except ValueError:
                    continue
        return fildyn, None
    for kind, candidate in find_files(directory):
        if kind == "dyn" and _program(_head(candidate)) == "DYNMAT":
            try:
                if _names_file(read_dynmat_out(candidate)["fildyn"], target):
                    return path, candidate
            except ValueError:
                continue
    return path, None


def _is_dynmat_input(text):
    """A dynmat.x ``&input``: it reads a ``fildyn`` and, unlike q2r.x, writes no ``flfrc``."""
    return (
        "&input" in text.lower()
        and bool(_namelist_value(text, "fildyn"))
        and not _namelist_value(text, "flfrc")
    )


def dynmat_writer(filout_path):
    """The fildyn of the dynmat.x input here whose ``filout`` is *filout_path*, or None."""
    directory, name = os.path.split(filout_path)
    for text in _inputs(directory).values():
        if _is_dynmat_input(text) and _file_value(text, "filout", "dynmat.out") == name:
            return _file_value(text, "fildyn")
    return None


def read_filout(path):
    """{"q", "modes"} that dynmat.x wrote to its ``filout``, or None without them."""
    lines = _read(path).splitlines()
    start = next(
        (n for n, l in enumerate(lines) if "diagonalizing the dynamical matrix" in l),
        None,
    )
    blocks = _mode_blocks(lines[start:]) if start is not None else []
    return blocks[0] if blocks else None


def dynmat_modes(dynmat_path, rows):
    """(dynmat.x's own modes after ASR and LO-TO, the file they came from) or (None, None).

    They are in its output when ``filout`` was blank, otherwise in ``filout``
    (default ``dynmat.out``). A file counts only when its frequencies are the
    ones of the table *rows*, so a stale or unrelated file is never used.
    """
    directory = os.path.dirname(dynmat_path)
    fildyn = read_dynmat_out(dynmat_path)["fildyn"]
    names = [
        _file_value(text, "filout", "dynmat.out")
        for text in _inputs(directory).values()
        if _is_dynmat_input(text) and _names_file(fildyn, _file_value(text, "fildyn"))
    ]
    candidates = [dynmat_path] + [
        os.path.join(directory, name) for name in names + ["dynmat.out"] if name
    ]
    for candidate in dict.fromkeys(candidates):
        if not os.path.isfile(candidate):
            continue
        try:
            block = read_filout(candidate)
        except (OSError, ValueError) as e:
            logging.warning("Phonon modes: reading dynmat.x modes from %s failed: %s", candidate, e)
            continue
        if block and len(block["modes"]) == len(rows) and all(
            abs(m["cm1"] - r["cm1"]) < 0.011 for m, r in zip(block["modes"], rows)
        ):
            return block, candidate
    return None, None


#: The names a pw.x run's files go by: its inputs, and its outputs as the
#: openers take them (ASE writes espresso.pwi and espresso.pwo).
_INPUT_EXT = (".in", ".pwi", ".inp")
_OUTPUT_EXT = (".out", ".pwo", ".log")


def _inputs(directory):
    """{input path: text} of the small text inputs in *directory*."""
    out = {}
    names = []
    for ext in _INPUT_EXT:
        names += sorted(glob.glob(os.path.join(glob.escape(directory), f"*{ext}")))
    for candidate in names:
        if os.path.isfile(candidate) and os.path.getsize(candidate) < 1_000_000:
            out[os.path.normpath(candidate)] = _head(candidate, 200_000)
    return out


def prefix_for(path):
    """The pw.x ``prefix`` a post-processing file belongs to, or None.

    Read from the program's input: the one with the output's stem, or the one
    whose filpdos / fildos / filband / flfrq names the file. projwfc.x names
    its PDOS files after the prefix when filpdos is not given.
    """
    return run_for(path)[0]


def run_for(path):
    """(prefix, outdir) of the pw.x run a post-processing file belongs to.

    Either may be None; outdir is None when no input of the file names it.
    """
    directory, name = os.path.split(path)
    inputs = _inputs(directory)
    for ext in _INPUT_EXT:
        text = inputs.get(os.path.normpath(os.path.splitext(path)[0] + ext))
        found = _prefix_of(text) if text is not None else None
        if found:
            return found, _outdir_of(text, directory)
    pdos = pdos_prefix(path)
    target = os.path.basename(pdos) if pdos else name
    for text in inputs.values():
        for key in ("filpdos", "fildos", "filband"):
            if _file_value(text, key) == target:
                return _prefix_of(text), _outdir_of(text, directory)
    return (os.path.basename(pdos) if pdos else None), None


def _outdir_of(text, directory):
    """The ``outdir`` an input names, as a normalized path, else *directory* ("./")."""
    value = _namelist_value(text, "outdir")
    return os.path.normcase(os.path.normpath(os.path.join(directory, value or ".")))


_PREFIX_NAMELISTS = ("&control", "&projwfc", "&dos", "&bands")


def _prefix_of(text):
    """The ``prefix`` of a pw.x / projwfc.x / dos.x / bands.x input.

    Each program defaults to ``pwscf`` when the input gives none; other
    inputs have no prefix (None).
    """
    found = _namelist_value(text, "prefix")
    if found:
        return found
    lower = text.lower()
    return "pwscf" if any(n in lower for n in _PREFIX_NAMELISTS) else None


#: pw.x with tot_magnetization fixed prints a Fermi energy for each spin.
_SPIN_FERMI = re.compile(
    r"the spin up/dw Fermi energies are\s+(" + _FLOAT + r")\s+(" + _FLOAT + r")\s*ev",
    re.IGNORECASE,
)
_FERMI = (
    _SPIN_FERMI,
    re.compile(r"the Fermi energy is\s+(" + _FLOAT + r")\s*ev", re.IGNORECASE),
    re.compile(r"highest occupied, lowest unoccupied level \(ev\):\s+(" + _FLOAT + ")"),
    re.compile(r"highest occupied level \(ev\):\s+(" + _FLOAT + ")"),
)


def fermi_for(directory, prefix, outdir=None):
    """(E_F or highest occupied level in eV, source file) for *prefix*, or (None, None).

    dos.x files of that prefix first (their header has E_F), then the pw.x
    outputs whose input has that prefix, an nscf run before an scf one.
    With *outdir*, runs written there come first: one folder may hold
    several systems run with the default prefix into different outdirs.
    """
    if not prefix:
        return None, None
    inputs = _inputs(directory)
    if outdir is not None:
        same = {
            path: text
            for path, text in inputs.items()
            if _outdir_of(text, directory) == outdir
        }
        found = _fermi_of_inputs(directory, prefix, same)
        if found[0] is not None:
            return found
    return _fermi_of_inputs(directory, prefix, inputs)


def bands_spin(filband):
    """"up" or "down": the channel bands.x wrote to *filband* (``spin_component``)."""
    directory, name = os.path.split(filband)
    for text in _inputs(directory).values():
        if "&bands" in text.lower() and _file_value(text, "filband", "bands.out") == name:
            value = _namelist_value(text, "spin_component") or "1"
            return "down" if value.strip() == "2" else "up"
    return "up"


def _output_of(input_path):
    """The pw.x output beside *input_path* with its stem, or None."""
    stem = os.path.splitext(input_path)[0]
    return next((stem + e for e in _OUTPUT_EXT if os.path.isfile(stem + e)), None)


def _pw_outputs(prefix, inputs, order):
    """The pw.x outputs of *prefix* in {input path: text}, by ``calculation`` in *order*."""
    runs = []
    for path, text in inputs.items():
        if "&control" not in text.lower() or _prefix_of(text) != prefix:
            continue
        calc = (_namelist_value(text, "calculation") or "scf").lower()
        out = _output_of(path) if calc in order else None
        if out:
            runs.append((order.index(calc), out))
    return [out for _order, out in sorted(runs)]


_IBRAV = re.compile(r"bravais-lattice index\s*=\s*(-?\d+)")
_AXIS = re.compile(r"^\s*a\([123]\) = \((.*)\)", re.MULTILINE)


def pw_lattice(path):
    """(ibrav, axes in alat) of the pw.x run that *path* belongs to, or (None, None).

    From the pw.x output with the prefix and outdir of the file's own input,
    of any outdir when none has that one.
    """
    directory = os.path.dirname(path)
    prefix, outdir = run_for(path)
    if not prefix:
        return None, None
    inputs = _inputs(directory)
    same = {p: t for p, t in inputs.items() if _outdir_of(t, directory) == outdir}
    order = ("bands", "nscf", "scf", "relax", "vc-relax")
    for chosen in (same, inputs):
        for out in _pw_outputs(prefix, chosen, order):
            text = _read(out)
            ibrav = _IBRAV.search(text)
            axes = [_floats(row) for row in _AXIS.findall(text)[:3]]
            if ibrav and len(axes) == 3 and all(a and len(a) == 3 for a in axes):
                return int(ibrav.group(1)), axes
    return None, None


def _fermi_of_inputs(directory, prefix, inputs):
    """fermi_for over the given {input path: text} only."""
    for path, text in inputs.items():
        fildos = _namelist_value(text, "fildos")
        if "&dos" in text.lower() and _prefix_of(text) == prefix:
            candidate = os.path.join(directory, fildos or f"{prefix}.dos")
            if os.path.isfile(candidate):
                try:
                    fermi = read_dosx(candidate)["fermi"]
                except (OSError, ValueError):
                    fermi = None
                if fermi is not None:
                    return fermi, candidate
    # A relaxation of the same prefix came before the scf run whose density and
    # eigenvalues the post-processing programs read.
    for out in _pw_outputs(prefix, inputs, ("nscf", "scf", "relax", "vc-relax")):
        text = _read(out)
        for pattern in _FERMI:
            found = pattern.findall(text)
            if found:
                last = found[-1]
                if isinstance(last, tuple):
                    return max(float(v) for v in last), out
                return float(last), out
    return None, None


def spin_fermi_levels(source):
    """{"up", "down"} Fermi energies in eV that *source* (dos.x or pw.x) gives, or None."""
    try:
        if not source.endswith(_OUTPUT_EXT):
            return read_dosx(source)["fermi_spin"]
        found = _SPIN_FERMI.findall(_read(source))
    except (OSError, ValueError) as exc:
        logging.warning(
            "Post-processing: reading the spin Fermi energies of %s failed: %s",
            source,
            exc,
        )
        return None
    return {"up": float(found[-1][0]), "down": float(found[-1][1])} if found else None


def lorentzian_spectrum(xs, centres, heights, width):
    """Sum of Lorentzians (FWHM *width*) with peak *heights* at *centres*."""
    half = width / 2.0
    return [
        sum(
            h * half * half / ((x - c) ** 2 + half * half)
            for c, h in zip(centres, heights)
        )
        for x in xs
    ]


# --------------------------------------------------------------------------
# epsilon.x


EPS_FILES = (
    ("epsr", "Re ε"),
    ("epsi", "Im ε"),
    ("eels", "EELS"),
    ("ieps", "ε(iω)"),
)


def read_epsilon(path):
    """{quantity: {"energies", "components": {"x"|"y"|"z": [..]}}} of one epsilon.x run.

    *path* is any of its files: ``epsr_<prefix>.dat`` and its siblings.
    """
    directory, name = os.path.split(path)
    match = re.match(r"(epsr|epsi|eels|ieps|epstot)_(.+\.dat)$", name)
    if not match:
        raise ValueError("Not an epsilon.x file")
    stem = match.group(2)
    out = {}
    for key, _title in EPS_FILES:
        candidate = os.path.join(directory, f"{key}_{stem}")
        if not os.path.isfile(candidate):
            continue
        _header, rows = read_columns(candidate)
        if not rows:
            continue
        comps = {
            axis: _column(rows, i + 1)
            for i, axis in enumerate("xyz")
            if len(rows[0]) > i + 1
        }
        out[key] = {"energies": _column(rows, 0), "components": comps}
    if not out:
        raise ValueError("No epsilon.x data found")
    return out


OPTICAL = ("n", "k", "alpha", "reflectivity")


def has_optical_constants(data):
    """True when *data* (read_epsilon) has Re and Im epsilon at the same energies."""
    if "epsr" not in data or "epsi" not in data:
        return False
    a, b = data["epsr"]["energies"], data["epsi"]["energies"]
    return len(a) == len(b) and not any(abs(x - y) > 1e-6 for x, y in zip(a, b))


def optical_constants(energies, eps_real, eps_imag):
    """The optical constants of one dielectric function (energies in eV).

    Returns {"n", "k", "alpha", "reflectivity"}: the complex refractive index
    n + ik = sqrt(eps), the absorption coefficient 2 omega k / c in cm^-1 and
    the reflectivity at normal incidence from vacuum.
    """
    out = {key: [] for key in OPTICAL}
    for energy, real, imag in zip(energies, eps_real, eps_imag):
        size = math.hypot(real, imag)
        n = math.sqrt(max((size + real) / 2.0, 0.0))
        k = math.sqrt(max((size - real) / 2.0, 0.0))
        out["n"].append(n)
        out["k"].append(k)
        out["alpha"].append(2.0 * energy * k / _HBAR_C_EV_CM)
        out["reflectivity"].append(((n - 1) ** 2 + k**2) / ((n + 1) ** 2 + k**2))
    return out


# --------------------------------------------------------------------------
# ph.x with fpol


def read_fpol(path):
    """[{"frequency", "alpha"}] of a ph.x output with ``fpol``, as printed.

    ``frequency`` is the imaginary frequency in Ry and ``alpha`` the 3x3
    polarizability in bohr^3; sorted by frequency.
    """
    lines = _read(path).splitlines()
    starts = [i for i, line in enumerate(lines) if _POLARIZABILITY in line]
    points = {}
    for i, end in zip(starts, starts[1:] + [len(lines)]):
        rows = []
        for line in lines[i + 1 : i + 8]:
            match = re.fullmatch(r"\s*\((.*)\)\s*", line)
            values = _plot_floats(match.group(1)) if match else None
            if values and len(values) == 3:
                rows.append(values)
        if len(rows) < 3:
            continue
        # The heading rounds the frequency to two decimals; the next one does not.
        frequency = _floats(lines[i].rsplit("frequency", 1)[1])
        for line in lines[i + 1 : min(end, i + 14)]:
            match = re.search(r"Frequency\s+(" + _FLOAT + r")i Ry", line)
            if match:
                frequency = [float(match.group(1))]
                break
        if frequency:
            points[frequency[0]] = rows[:3]
    if not points:
        raise ValueError("No frequency-dependent polarizability in this ph.x output")
    return [{"frequency": f, "alpha": points[f]} for f in sorted(points)]
