"""Nudged elastic band runs of neb.x: the energy along the path of the images.

neb.x writes, beside its standard output, files named after the engine's
``prefix``:

==============  ==========================================================
``prefix.path``  energy (Hartree) and positions (Bohr) of each image, last
                 iteration; read for the energies and positions
``prefix.axsf``  the same positions in Angstrom with the cell and the
                 elements; read for the cell and the elements
``prefix.xyz``   positions in Angstrom with the elements (no cell)
``prefix.dat``   reaction coordinate (0-1), E - E(first) (eV), error
``prefix.int``   a spline between the images: NOT read
==============  ==========================================================

The standard output gives what the files do not: the error (the force
perpendicular to the path) of each image, which images are frozen, the
climbing image and whether the run converged.

The reaction coordinate is the distance between neighbouring images (the
square root of the summed squared displacements of all atoms, across the
cell faces by the shortest image), added up from the first image; neb.x's
own path length is the same sum. The barrier is that of the highest image:
only the images are computed, so nothing between them is drawn or estimated
(a climbing image gives the saddle point itself).
"""

import math
import os
import re

from .constants import BOHR_TO_ANGSTROM, RY_TO_EV
from .klabels import strip_comments

#: Hartree in eV.
HARTREE_TO_EV = 2.0 * RY_TO_EV

_NUMBER = r"[-+]?\d*\.?\d+(?:[EeDd][-+]?\d+)?"
_TABLE_ROW = re.compile(
    r"^\s*(\d+)\s+(" + _NUMBER + r")\s+(" + _NUMBER + r")\s+([TF])\s*$"
)
_CLIMBING = re.compile(r"climbing image\s*=\s*(\d+)")
_PATH_LENGTH = re.compile(r"path length\s*=\s*(" + _NUMBER + r")\s*bohr")
_ACTIVATION = re.compile(r"activation energy \((->|<-)\)\s*=\s*(" + _NUMBER + r")\s*eV")
_PARSING = re.compile(r"Parsing file:\s*(\S+)")
_PREFIX = re.compile(r"\bprefix\s*=\s*['\"]([^'\"]+)['\"]", re.IGNORECASE)

_SUFFIXES = (".path", ".axsf", ".xyz", ".crd", ".dat", ".int")


def _read(path, size=None):
    try:
        with open(path, encoding="utf-8", errors="replace") as f:
            return f.read() if size is None else f.read(size)
    except OSError:
        return ""


def is_neb_output(path):
    """Whether *path* is the standard output of neb.x."""
    return bool(re.search(r"^\s*Program NEB v\.", _read(path, 4096), re.MULTILINE))


def is_path_file(path):
    """Whether *path* is a neb.x ``prefix.path`` file."""
    return path.endswith(".path") and _read(path, 64).lstrip().startswith(
        "RESTART INFORMATION"
    )


def _outputs(directory):
    """The neb.x outputs in *directory*."""
    try:
        names = sorted(os.listdir(directory))
    except OSError:
        return []
    out = []
    for name in names:
        full = os.path.join(directory, name)
        if (
            os.path.isfile(full)
            and not name.endswith((*_SUFFIXES, ".in"))
            and os.path.getsize(full) < 200_000_000
            and is_neb_output(full)
        ):
            out.append(full)
    return out


def _prefix_of_output(output):
    """The engine's prefix in the input neb.x parsed for *output*, or None."""
    directory = os.path.dirname(output)
    text = _read(output, 20_000)
    match = _PARSING.search(text)
    candidates = []
    if match:
        candidates.append(os.path.join(directory, os.path.basename(match.group(1))))
    candidates.append(os.path.splitext(output)[0] + ".in")
    for candidate in candidates:
        source = _read(candidate, 200_000)
        if source:
            found = _PREFIX.search(strip_comments(source))
            return found.group(1) if found else "pwscf"
    return None


def run_files(path):
    """{"output", "prefix", "directory"} of the neb.x run that *path* belongs to.

    *path* is the neb.x output or one of the ``prefix.*`` files.
    """
    directory = os.path.dirname(os.path.abspath(path))
    if is_neb_output(path):
        prefix = _prefix_of_output(path)
        if prefix is None:
            paths = [n for n in os.listdir(directory) if n.endswith(".path")]
            prefix = paths[0][:-5] if len(paths) == 1 else "pwscf"
        return {"output": path, "prefix": prefix, "directory": directory}
    prefix = os.path.splitext(os.path.basename(path))[0]
    output = None
    for candidate in _outputs(directory):
        if _prefix_of_output(candidate) == prefix:
            output = candidate
            break
    return {"output": output, "prefix": prefix, "directory": directory}


def _floats(parts):
    try:
        return [float(v.replace("D", "E").replace("d", "e")) for v in parts]
    except ValueError:
        return None


def read_path_file(path):
    """[{"energy_ev", "coords" (Angstrom)}] of the images in a ``prefix.path`` file.

    Only the "ENERGIES, POSITIONS AND GRADIENTS" section is read. Each
    image there is its energy, an FCP / GC-SCF line of three numbers when
    those are on, then one row per atom: position and gradient (six numbers,
    three fixing flags more for the first image). The "QUICK-MIN FIELDS"
    section of ``opt_scheme = 'quick-min'`` (the default) that follows has
    "Image:" lines of its own, with the previous positions: it is not an image.
    """
    lines = _read(path).splitlines()
    images = []
    i = 0
    started = False
    while i < len(lines):
        line = lines[i].strip()
        if line.startswith("ENERGIES, POSITIONS AND GRADIENTS"):
            started = True
        elif line.startswith("QUICK-MIN FIELDS"):
            break
        elif started and line.startswith("Image:"):
            energy = _floats(lines[i + 1].split()[:1]) if i + 1 < len(lines) else None
            if not energy:
                break
            coords = []
            j = i + 2
            while j < len(lines):
                parts = lines[j].split()
                values = _floats(parts[:6]) if len(parts) >= 6 else None
                if values is None:
                    if len(parts) == 3 and not coords and _floats(parts):
                        j += 1  # the FCP / GC-SCF line
                        continue
                    break
                coords.append([v * BOHR_TO_ANGSTROM for v in values[:3]])
                j += 1
            images.append({"energy_ev": energy[0] * HARTREE_TO_EV, "coords": coords})
            i = j
            continue
        i += 1
    return images


def read_axsf(path):
    """(cell rows in Angstrom or None, elements, [positions per image]) of a ``.axsf`` file."""
    lines = _read(path).splitlines()
    lattice, elements, frames = None, [], []
    i = 0
    while i < len(lines):
        key = lines[i].strip().upper()
        if key.startswith("PRIMVEC"):
            lattice = [[float(v) for v in lines[i + j].split()[:3]] for j in (1, 2, 3)]
            i += 4
            continue
        if key.startswith("PRIMCOORD"):
            nat = int(lines[i + 1].split()[0])
            atoms, coords = [], []
            for line in lines[i + 2 : i + 2 + nat]:
                parts = line.split()
                atoms.append(parts[0])
                coords.append([float(v) for v in parts[1:4]])
            if not elements:
                elements = atoms
            frames.append(coords)
            i += 2 + nat
            continue
        i += 1
    return lattice, elements, frames


def read_xyz_elements(path):
    """The elements of the first frame of a ``prefix.xyz`` file."""
    lines = _read(path).splitlines()
    if not lines:
        return []
    try:
        nat = int(lines[0].split()[0])
    except (IndexError, ValueError):
        return []
    return [line.split()[0] for line in lines[2 : 2 + nat] if line.split()]


def read_output(path):
    """What the neb.x output says of its last iteration.

    {"rows": {image: (energy eV, error eV/A, frozen)}, "climbing", "converged",
    "path_length_bohr", "activation": {"forward", "reverse"}}.
    """
    text = _read(path)
    out = {
        "rows": {},
        "climbing": None,
        "converged": None,
        "path_length_bohr": None,
        "activation": {},
    }
    if "neb: convergence achieved" in text:
        out["converged"] = True
    elif "reached the maximum number of steps" in text:
        out["converged"] = False
    blocks = text.split("image        energy (eV)        error (eV/A)        frozen")
    if len(blocks) > 1:
        last = blocks[-1]
        for line in last.splitlines()[1:]:
            match = _TABLE_ROW.match(line)
            if match:
                out["rows"][int(match.group(1))] = (
                    float(match.group(2)),
                    float(match.group(3)),
                    match.group(4) == "T",
                )
            elif out["rows"] and line.strip():
                break
        climbing = _CLIMBING.findall(last)
        out["climbing"] = int(climbing[0]) if climbing else None
        length = _PATH_LENGTH.findall(last)
        out["path_length_bohr"] = float(length[0]) if length else None
        before = blocks[-2]
        for direction, value in _ACTIVATION.findall(before):
            out["activation"]["forward" if direction == "->" else "reverse"] = float(
                value
            )
    return out


def _inverse3(m):
    a, b, c = m
    det = (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )
    if abs(det) < 1e-12:
        return None
    cof = [
        [
            b[1] * c[2] - b[2] * c[1],
            a[2] * c[1] - a[1] * c[2],
            a[1] * b[2] - a[2] * b[1],
        ],
        [
            b[2] * c[0] - b[0] * c[2],
            a[0] * c[2] - a[2] * c[0],
            a[2] * b[0] - a[0] * b[2],
        ],
        [
            b[0] * c[1] - b[1] * c[0],
            a[1] * c[0] - a[0] * c[1],
            a[0] * b[1] - a[1] * b[0],
        ],
    ]
    return [[v / det for v in row] for row in cof]


def distance(first, second, lattice=None):
    """Distance between two images (Angstrom), each atom by its shortest periodic image."""
    if not first or not second or len(first) != len(second):
        return None
    inv = _inverse3(lattice) if lattice else None
    total = 0.0
    for p, q in zip(first, second):
        d = [q[i] - p[i] for i in range(3)]
        if inv is not None:
            frac = [sum(d[c] * inv[c][k] for c in range(3)) for k in range(3)]
            frac = [f - round(f) for f in frac]
            d = [sum(frac[k] * lattice[k][c] for k in range(3)) for c in range(3)]
        total += sum(v * v for v in d)
    return math.sqrt(total)


def read_neb(path):
    """The images of the neb.x run *path* belongs to, or None.

    {"atoms", "lattice", "images", "climbing", "converged", "output",
    "path_length", "activation", forward_ev...}; each image: index (from 1),
    energy_ev, relative_ev (to image 1), coordinate (Angstrom), coords,
    error_ev_a, frozen.
    """
    run = run_files(path)
    base = os.path.join(run["directory"], run["prefix"])
    images = read_path_file(base + ".path") if os.path.isfile(base + ".path") else []
    lattice, atoms, frames = (
        read_axsf(base + ".axsf") if os.path.isfile(base + ".axsf") else (None, [], [])
    )
    if not atoms and os.path.isfile(base + ".xyz"):
        atoms = read_xyz_elements(base + ".xyz")
    info = read_output(run["output"]) if run["output"] else read_output("")
    if not images and info["rows"]:
        # No .path file: the energies of the output, with the .axsf positions.
        images = [
            {
                "energy_ev": info["rows"][n][0],
                "coords": frames[n - 1] if n - 1 < len(frames) else [],
            }
            for n in sorted(info["rows"])
        ]
    if not images:
        return None
    coordinate = 0.0
    for n, image in enumerate(images, start=1):
        image["index"] = n
        if n > 1:
            step = distance(images[n - 2]["coords"], image["coords"], lattice)
            coordinate += step or 0.0
        image["coordinate"] = coordinate
        row = info["rows"].get(n)
        image["error_ev_a"] = row[1] if row else None
        image["frozen"] = row[2] if row else None
    start = images[0]["energy_ev"]
    for image in images:
        image["relative_ev"] = image["energy_ev"] - start
    return {
        "atoms": atoms,
        "lattice": lattice,
        "images": images,
        "climbing": info["climbing"],
        "converged": info["converged"],
        "output": run["output"],
        "prefix": run["prefix"],
        "path_length": (
            None
            if info["path_length_bohr"] is None
            else info["path_length_bohr"] * BOHR_TO_ANGSTROM
        ),
        "activation": info["activation"],
        **barrier(images),
    }


def barrier(images):
    """{"forward_ev", "reverse_ev", "reaction_ev", "top_image"} from the image energies."""
    out = {
        "forward_ev": None,
        "reverse_ev": None,
        "reaction_ev": None,
        "top_image": None,
    }
    if len(images) < 2:
        return out
    top = max(images, key=lambda i: i["relative_ev"])
    out["top_image"] = top["index"]
    out["forward_ev"] = top["relative_ev"]
    out["reaction_ev"] = images[-1]["relative_ev"]
    out["reverse_ev"] = top["relative_ev"] - images[-1]["relative_ev"]
    return out
