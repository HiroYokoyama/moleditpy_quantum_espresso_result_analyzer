"""Volumetric data written by pp.x: Gaussian cube and XSF files.

pp.x writes the quantity chosen by ``plot_num`` on the FFT grid, as a cube
file (``output_format = 6``) or an XSF file (``output_format = 5``), in
Quantum ESPRESSO's own units: a charge density in e/bohr^3, a potential in
Ry, the ELF dimensionless. Neither file says which quantity it holds, so the
pp.x input or output beside it is read for ``plot_num`` (through ``filepp``
when the plot step reads a file an earlier pp.x run wrote).

Here a charge is turned into e/Angstrom^3 and a potential into eV, the units
of the eigenvalues and of the Fermi energy pw.x prints: the vacuum level of
``plot_num = 11`` (V_bare + V_H) minus that Fermi energy is the work
function. Summing a charge over the grid times the volume of one voxel gives
the electrons in the cell. A quantity of unknown kind is left as written.

Files are written back in pp.x's units (e/bohr^3, Ry), so a difference of
charge densities opens in any program that reads pp.x cube files.
"""

import itertools
import os
import re

try:
    import numpy as np
except ImportError:  # the window is not offered without numpy
    np = None

from .constants import BOHR_TO_ANGSTROM, RY_TO_EV
from .elements import SYMBOLS, atomic_number
from .klabels import strip_comments

CHARGE = "charge"
POTENTIAL = "potential"
ELF = "elf"
OTHER = "other"

UNITS = {CHARGE: "e/Å³", POTENTIAL: "eV", ELF: "", OTHER: ""}

#: The units pp.x writes, for the text of a window.
QE_UNITS = {CHARGE: "e/bohr³", POTENTIAL: "Ry", ELF: "", OTHER: "as written"}

#: The same in plain ASCII, for the comment line of an exported cube file.
_QE_UNITS_ASCII = {CHARGE: "e/bohr^3", POTENTIAL: "Ry", ELF: "", OTHER: "as written"}

#: plot_num of pp.x -> (kind, name).
PLOT_NUM = {
    0: (CHARGE, "electron density"),
    1: (POTENTIAL, "total potential V_bare + V_H + V_xc"),
    2: (POTENTIAL, "local ionic potential V_bare"),
    6: (CHARGE, "spin polarization (rho up - rho down)"),
    7: (CHARGE, "|psi|^2 of the chosen states"),
    8: (ELF, "electron localization function"),
    9: (CHARGE, "density minus the superposition of atomic densities"),
    11: (POTENTIAL, "V_bare + V_H (electrostatic potential)"),
    12: (POTENTIAL, "sawtooth field potential"),
    17: (CHARGE, "all-electron valence density"),
    21: (CHARGE, "all-electron density"),
}

#: Value conversion from pp.x's units to the ones shown, by kind.
_SCALE = {
    CHARGE: 1.0 / BOHR_TO_ANGSTROM**3,
    POTENTIAL: RY_TO_EV,
    ELF: 1.0,
    OTHER: 1.0,
}

_CUBE_EXT = (".cube", ".cub")
_XSF_EXT = (".xsf",)
_MAX_BYTES = 500_000_000
#: How far into an XSF file its grid is looked for.
_XSF_HEAD_LINES = 200_000


def is_cube(path):
    """Whether *path* looks like a Gaussian cube file (by name, then header)."""
    return os.path.basename(path).lower().endswith(_CUBE_EXT) and _cube_header_ok(path)


def is_xsf_grid(path):
    """Whether *path* is an XSF file holding a 3D data grid."""
    if not os.path.basename(path).lower().endswith(_XSF_EXT):
        return False
    try:
        with open(path, encoding="utf-8", errors="replace") as f:
            # The structure comes first, a line per atom.
            for line in itertools.islice(f, _XSF_HEAD_LINES):
                if "BEGIN_DATAGRID_3D" in line or "BEGIN_BLOCK_DATAGRID_3D" in line:
                    return True
    except OSError:
        pass
    return False


def _cube_header_ok(path):
    try:
        with open(path, encoding="utf-8", errors="replace") as f:
            lines = [f.readline() for _ in range(6)]
    except OSError:
        return False
    try:
        int(lines[2].split()[0])
        for line in lines[3:6]:
            parts = line.split()
            int(parts[0])
            for v in parts[1:4]:
                float(v)
    except (IndexError, ValueError):
        return False
    return True


# --------------------------------------------------------------------------
# Which quantity: the pp.x input or output beside the file


_NAMELIST_VALUE = r"\s*=\s*(?:'([^']*)'|\"([^\"]*)\"|([^\s,/]+))"


def _value(text, key):
    match = re.search(
        r"\b" + re.escape(key) + _NAMELIST_VALUE, strip_comments(text), re.IGNORECASE
    )
    if not match:
        return None
    found = next(g for g in match.groups() if g is not None).strip()
    return found or None


def _small_text(path, size=200_000):
    try:
        if os.path.getsize(path) > 2_000_000:
            return ""
        with open(path, encoding="utf-8", errors="replace") as f:
            return f.read(size)
    except OSError:
        return ""


def _pp_inputs(directory):
    """[(path, text)] of the pp.x inputs in *directory* (an &inputpp or &plot namelist)."""
    out = []
    try:
        names = sorted(os.listdir(directory))
    except OSError:
        return out
    for name in names:
        path = os.path.join(directory, name)
        if not os.path.isfile(path) or name.lower().endswith(_CUBE_EXT + _XSF_EXT):
            continue
        text = _small_text(path, 20_000)
        lower = text.lower()
        if "&inputpp" in lower or ("&plot" in lower and "fileout" in lower):
            out.append((path, text))
    return out


_PP_PLOT_NUM = re.compile(r"Calling punch_plot, plot_num =\s*(\d+)")
_PP_FILEOUT = re.compile(r"Writing data to be plotted to file\s+(\S+)")


def _pp_outputs(directory):
    """[(path, plot_num or None, fileout)] of the pp.x outputs in *directory*."""
    out = []
    try:
        names = sorted(os.listdir(directory))
    except OSError:
        return out
    for name in names:
        path = os.path.join(directory, name)
        if not os.path.isfile(path) or not name.lower().endswith((".out", ".log")):
            continue
        text = _small_text(path)
        if "Program POST-PROC" not in text:
            continue
        written = _PP_FILEOUT.findall(text)
        number = _PP_PLOT_NUM.findall(text)
        for fileout in written:
            out.append((path, int(number[-1]) if number else None, fileout))
    return out


def pp_source(path):
    """What pp.x says about the file at *path*: {"plot_num", "prefix", "outdir", "source"}.

    ``plot_num`` is None when no input or output beside the file names it.
    The plot step may read a file (filepp) an earlier run wrote (filplot):
    then that run's plot_num and prefix count.
    """
    directory, name = os.path.split(path)
    found = {"plot_num": None, "prefix": None, "outdir": None, "source": None}
    inputs = _pp_inputs(directory)
    for candidate, text in inputs:
        if os.path.basename(_value(text, "fileout") or "") != name:
            continue
        found["source"] = candidate
        _fill(found, text, directory)
        filepp = _value(text, "filepp(1)") or _value(text, "filplot")
        if found["plot_num"] is None and filepp:
            for _other, other_text in inputs:
                if os.path.basename(_value(other_text, "filplot") or "") == (
                    os.path.basename(filepp)
                ):
                    _fill(found, other_text, directory)
                    break
        break
    if found["plot_num"] is None:
        for candidate, number, fileout in _pp_outputs(directory):
            if os.path.basename(fileout) == name and number is not None:
                found["plot_num"] = number
                found["source"] = found["source"] or candidate
                break
    return found


def _fill(found, text, directory):
    """plot_num, prefix and outdir from a pp.x input that runs its first step.

    Without plot_num (default -1) pp.x skips the first step and only plots
    filepp: its prefix then says nothing about the run.
    """
    number = _value(text, "plot_num")
    if number is None:
        return
    try:
        number = int(number)
    except ValueError:
        return
    if number < 0:
        return
    if found["plot_num"] is None:
        found["plot_num"] = number
    if found["prefix"] is None:
        found["prefix"] = _value(text, "prefix") or "pwscf"
        outdir = _value(text, "outdir") or "."
        found["outdir"] = os.path.normcase(
            os.path.normpath(os.path.join(directory, outdir))
        )


def kind_of_plot_num(plot_num):
    """CHARGE, POTENTIAL, ELF or OTHER for a pp.x plot_num (None: OTHER)."""
    return PLOT_NUM.get(plot_num, (OTHER, ""))[0]


# --------------------------------------------------------------------------
# Reading


def _symbol(z):
    return SYMBOLS[z - 1] if 1 <= z <= len(SYMBOLS) else "X"


def _numbers(text):
    return np.array(text.split(), dtype=float)


def read_cube(path):  # pylint: disable=too-many-locals
    """(structure, grid, values in pp.x's units with shape grid) of a cube file.

    The structure is in Angstrom; the cell is the grid's voxel vectors times
    the number of points (pp.x writes the whole periodic cell).
    """
    with open(path, encoding="utf-8", errors="replace") as f:
        lines = f.read().splitlines()
    if len(lines) < 7:
        raise ValueError("too short for a cube file")
    head = lines[2].split()
    nat = int(head[0])
    origin = np.array([float(v) for v in head[1:4]])
    grid, voxels = [], []
    for line in lines[3:6]:
        parts = line.split()
        grid.append(int(parts[0]))
        voxels.append([float(v) for v in parts[1:4]])
    if nat < 0:
        raise ValueError(
            "cube files with orbital lists (negative atom count) are not read"
        )
    # A positive count means Bohr; a negative one Angstrom.
    to_angstrom = BOHR_TO_ANGSTROM if grid[0] > 0 else 1.0
    grid = [abs(g) for g in grid]
    if min(grid) <= 0:
        raise ValueError(f"bad grid {grid}")
    atoms, coords = [], []
    for line in lines[6 : 6 + nat]:
        parts = line.split()
        atoms.append(_symbol(int(float(parts[0]))))
        coords.append([float(v) * to_angstrom for v in parts[2:5]])
    values = _numbers(" ".join(lines[6 + nat :]))
    n = grid[0] * grid[1] * grid[2]
    if values.size < n:
        raise ValueError(f"{values.size} values for a {grid} grid")
    data = values[:n].reshape(grid)  # x slowest, z fastest
    lattice = (np.array(voxels) * np.array(grid)[:, None] * to_angstrom).tolist()
    structure = {
        "atoms": atoms,
        "coords": coords,
        "lattice": lattice,
        "origin": (origin * to_angstrom).tolist(),
    }
    return structure, tuple(grid), data


def read_xsf(path):  # pylint: disable=too-many-locals
    """(structure, grid, values in pp.x's units) of the first 3D grid of an XSF file.

    XSF grids are "general": the last point of each direction repeats the
    first, so pp.x's N points are written as N + 1; the repeat is dropped.
    """
    with open(path, encoding="utf-8", errors="replace") as f:
        lines = f.read().splitlines()
    lattice, atoms, coords = None, [], []
    i = 0
    while i < len(lines):
        key = lines[i].strip().upper()
        if key == "PRIMVEC":
            lattice = [[float(v) for v in lines[i + j].split()[:3]] for j in (1, 2, 3)]
            i += 4
            continue
        if key == "PRIMCOORD":
            nat = int(lines[i + 1].split()[0])
            for line in lines[i + 2 : i + 2 + nat]:
                parts = line.split()
                label = parts[0]
                atoms.append(_symbol(int(label)) if label.isdigit() else label)
                coords.append([float(v) for v in parts[1:4]])
            i += 2 + nat
            continue
        if key.startswith("BEGIN_DATAGRID_3D"):
            break
        i += 1
    else:
        raise ValueError("no BEGIN_DATAGRID_3D block")
    general = [int(v) for v in lines[i + 1].split()[:3]]
    origin = [float(v) for v in lines[i + 2].split()[:3]]
    span = [[float(v) for v in lines[i + 3 + j].split()[:3]] for j in range(3)]
    body = []
    for line in lines[i + 6 :]:
        if line.strip().upper().startswith("END_DATAGRID"):
            break
        body.append(line)
    values = _numbers(" ".join(body))
    n = general[0] * general[1] * general[2]
    if values.size < n:
        raise ValueError(f"{values.size} values for a {general} grid")
    # x fastest in the file.
    full = values[:n].reshape(general[::-1]).transpose(2, 1, 0)
    data = full[:-1, :-1, :-1]
    grid = tuple(g - 1 for g in general)
    if min(grid) <= 0:
        raise ValueError(f"bad grid {general}")
    structure = {
        "atoms": atoms,
        "coords": coords,
        "lattice": span if span else lattice,
        "origin": origin,
    }
    return structure, grid, np.ascontiguousarray(data)


def read(path, kind=None):
    """{"path", "kind", "plot_num", "structure", "grid", "blocks", "volume", "unit", ...}.

    *blocks* holds one array of shape grid, in the units of ``unit`` (e/Å³ for
    a charge, eV for a potential). *kind* overrides what the pp.x files beside
    the grid say. Raises ValueError for a file that cannot be read.
    """
    if np is None:
        raise ValueError("numpy is needed to read volumetric data")
    if os.path.getsize(path) > _MAX_BYTES:
        raise ValueError(f"{os.path.basename(path)} is too large to read")
    if os.path.basename(path).lower().endswith(_XSF_EXT):
        structure, grid, data = read_xsf(path)
    else:
        structure, grid, data = read_cube(path)
    if not np.all(np.isfinite(data)):
        raise ValueError("non-finite values in the grid")
    source = pp_source(path)
    if kind is None:
        kind = kind_of_plot_num(source["plot_num"])
    lattice = np.array(structure["lattice"], dtype=float)
    volume = abs(float(np.linalg.det(lattice)))
    if volume <= 0:
        raise ValueError("the cell has no volume")
    return {
        "path": path,
        "kind": kind,
        "plot_num": source["plot_num"],
        "prefix": source["prefix"],
        "outdir": source["outdir"],
        "source": source["source"],
        "structure": structure,
        "grid": grid,
        "blocks": [data * _SCALE[kind]],
        "volume": volume,
        "unit": UNITS[kind],
    }


def with_kind(vol, kind):
    """*vol* read as another kind (the values rescaled from pp.x's units)."""
    raw = vol["blocks"][0] / _SCALE[vol["kind"]]
    return dict(vol, kind=kind, blocks=[raw * _SCALE[kind]], unit=UNITS[kind])


def quantity_name(vol):
    """What the grid holds, from plot_num, as text."""
    number = vol.get("plot_num")
    if number is None:
        return "unknown quantity (no pp.x input or output beside the file)"
    name = PLOT_NUM.get(number, (OTHER, "not a quantity this window converts"))[1]
    return f"plot_num {number}: {name}"


# --------------------------------------------------------------------------
# Analysis


def electrons(vol, block=0):
    """The integral of a charge grid over the cell (electrons); None for other kinds."""
    if vol["kind"] != CHARGE:
        return None
    return float(vol["blocks"][block].mean() * vol["volume"])


def _heights(lattice):
    lat = np.array(lattice, dtype=float)
    volume = abs(np.linalg.det(lat))
    return [
        volume / np.linalg.norm(np.cross(lat[(i + 1) % 3], lat[(i + 2) % 3]))
        for i in range(3)
    ]


def planar_average(vol, axis=2, block=0):
    """(positions along the normal of the planes, Angstrom; the average over each plane).

    Planes are spanned by the two other cell vectors; the position is the
    distance from the origin along their normal (the cell's height along
    *axis*), which for an orthogonal cell is the coordinate itself.
    """
    data = vol["blocks"][block]
    others = tuple(i for i in range(3) if i != axis)
    values = data.mean(axis=others)
    height = _heights(vol["structure"]["lattice"])[axis]
    positions = np.arange(len(values)) * height / len(values)
    return positions, values


def atom_heights(structure, axis=2):
    """Positions of the atoms along the normal of the planes of *axis*, in [0, height)."""
    lat = np.array(structure["lattice"], dtype=float)
    height = _heights(structure["lattice"])[axis]
    if not structure.get("coords"):
        return np.zeros(0), height  # a grid written without its atoms
    origin = np.array(structure.get("origin") or [0.0, 0.0, 0.0], dtype=float)
    cart = np.array(structure["coords"], dtype=float) - origin
    frac = cart @ np.linalg.inv(lat)
    return np.mod(frac[:, axis], 1.0) * height, height


def vacuum_gap(structure, axis=2):
    """(start, end, width) in Angstrom of the widest gap between atoms along *axis*.

    *end* may exceed the cell height: the gap then wraps across the cell face.
    """
    z, height = atom_heights(structure, axis)
    z = np.sort(z)
    gaps = np.diff(np.append(z, z[0] + height))
    i = int(np.argmax(gaps))
    return float(z[i]), float(z[i] + gaps[i]), float(gaps[i])


#: Fractions of the vacuum gap, from the upper surface, averaged as its level.
UPPER_WINDOW = (0.25, 0.40)

#: A vacuum narrower than this (Angstrom) is no vacuum: the work function is not given.
MIN_VACUUM = 6.0


def vacuum_levels(vol, axis=2, block=0):  # pylint: disable=too-many-locals
    """The electrostatic potential in the vacuum on both sides of a slab.

    The vacuum is the widest gap between atoms along *axis*. Its potential
    is averaged over 25-40 % of the gap from each surface (clear of the
    surface's own tail, and of the middle, where a dipole correction
    (tefield / dipfield) puts its step): the two sides then differ by the
    step, and are the same without one. *flat* is the larger variation
    within the two windows; a value of more than a few 10 meV means no
    plateau. Returns {"lower", "upper" (eV, the side above the slab's upper
    surface and below its lower one), "gap", "flat"}, or None for no vacuum.
    """
    if not vol["structure"]["atoms"]:
        return None
    start, _end, width = vacuum_gap(vol["structure"], axis)
    if width < MIN_VACUUM:
        return None
    positions, values = planar_average(vol, axis, block)
    height = _heights(vol["structure"]["lattice"])[axis]

    def at(z):
        return float(np.interp(np.mod(z, height), positions, values, period=height))

    def window(f0, f1):
        found = [at(start + width * f) for f in np.linspace(f0, f1, 25)]
        return sum(found) / len(found), max(found) - min(found)

    upper, upper_spread = window(*UPPER_WINDOW)
    lower, lower_spread = window(1 - UPPER_WINDOW[1], 1 - UPPER_WINDOW[0])
    flat = max(upper_spread, lower_spread)
    return {
        "upper": upper,
        "lower": lower,
        "gap": (start, start + width, width),
        "flat": flat,
    }


def difference(total, *parts):
    """A grid of *total* minus the sum of *parts* (same kind, cell and grid)."""
    for part in parts:
        if part["grid"] != total["grid"]:
            raise ValueError(
                f"grids differ: {os.path.basename(total['path'])} {total['grid']}, "
                f"{os.path.basename(part['path'])} {part['grid']}"
            )
        if not np.allclose(
            part["structure"]["lattice"], total["structure"]["lattice"], atol=1e-4
        ):
            raise ValueError(f"cells differ: {os.path.basename(part['path'])}")
        if part["kind"] != total["kind"]:
            raise ValueError(
                f"{os.path.basename(part['path'])} holds a {part['kind']}, "
                f"not a {total['kind']}"
            )
    data = total["blocks"][0] - sum(p["blocks"][0] for p in parts)
    return dict(total, blocks=[data], path=total["path"] + " (difference)")


def to_cube_text(vol, block=0, title=None):  # pylint: disable=too-many-locals
    """The grid as a Gaussian cube file in Bohr and pp.x's units (e/bohr³, Ry)."""
    data = vol["blocks"][block] / _SCALE[vol["kind"]]
    structure = vol["structure"]
    lat = np.array(structure["lattice"], dtype=float) / BOHR_TO_ANGSTROM
    origin = np.array(structure.get("origin") or [0.0, 0.0, 0.0]) / BOHR_TO_ANGSTROM
    grid = vol["grid"]
    lines = [
        title or os.path.basename(vol["path"]),
        (
            f"{vol['kind']} ({_QE_UNITS_ASCII[vol['kind']]}), "
            "written by the QE Result Analyzer"
        ),
        f"{len(structure['atoms']):5d}" + "".join(f"{v:12.6f}" for v in origin),
    ]
    for i in range(3):
        step = lat[i] / grid[i]
        lines.append(f"{grid[i]:5d}" + "".join(f"{v:12.6f}" for v in step))
    for atom, xyz in zip(structure["atoms"], structure["coords"]):
        z = atomic_number(atom) or 0
        lines.append(
            f"{z:5d}{float(z):12.6f}"
            + "".join(f"{v / BOHR_TO_ANGSTROM:12.6f}" for v in xyz)
        )
    flat = data.ravel()  # x slowest, z fastest, as cube files want
    nz = grid[2]
    for start in range(0, len(flat), nz):
        row = flat[start : start + nz]
        for i in range(0, nz, 6):
            lines.append("".join(f"{v:13.5E}" for v in row[i : i + 6]))
    return "\n".join(lines) + "\n"


def summary(vol, block=0):
    """[(label, value text)] of a grid."""
    data = vol["blocks"][block]
    unit = vol["unit"]
    rows = [
        ("Quantity", quantity_name(vol)),
        ("Grid", " x ".join(str(g) for g in vol["grid"])),
        ("Cell volume", f"{vol['volume']:.4f} Å³"),
        ("Minimum", f"{float(data.min()):.6g} {unit}".strip()),
        ("Maximum", f"{float(data.max()):.6g} {unit}".strip()),
        ("Mean", f"{float(data.mean()):.6g} {unit}".strip()),
    ]
    count = electrons(vol, block)
    if count is not None:
        rows.append(("Integral", f"{count:.4f} electrons"))
    return rows
