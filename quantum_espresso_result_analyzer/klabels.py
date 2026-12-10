"""Names for the corners of a band-structure path.

pw.x prints only the coordinates of each k point (cartesian, units of
2pi/alat), never their names. Three sources are used, each optional:

- the path's corners themselves, found where the path changes direction;
- the names written as comments in the input's ``K_POINTS`` block
  (``0.5 0.5 0.5 10 ! L``), which pw.x ignores but people commonly write;
- the standard names of the cubic lattices (ibrav 1, 2 and 3), where alat is
  the cubic lattice constant and the names are unambiguous. Other lattices
  depend on how the cell was set up, so their corners keep their coordinates.

Every function here is pure: no Qt, no plotting.
"""

import itertools
import math
import os
import re

from .constants import BOHR_TO_ANGSTROM

GAMMA = "Γ"

#: Standard names in cartesian coordinates (2pi/a). Setyawan and Curtarolo,
#: Comput. Mater. Sci. 49, 299 (2010), with the cubic axes of pw.x's ibrav 1-3.
CUBIC_POINTS = {
    1: (("X", (0.0, 0.5, 0.0)), ("M", (0.5, 0.5, 0.0)), ("R", (0.5, 0.5, 0.5))),
    2: (
        ("X", (0.0, 1.0, 0.0)),
        ("L", (0.5, 0.5, 0.5)),
        ("W", (0.5, 1.0, 0.0)),
        ("K", (0.75, 0.75, 0.0)),
        ("U", (0.25, 1.0, 0.25)),
    ),
    3: (("H", (0.0, 0.0, 1.0)), ("N", (0.5, 0.5, 0.0)), ("P", (0.5, 0.5, 0.5))),
}

_TOL = 1e-4
_PATH_TYPES = ("tpiba_b", "crystal_b")
_GAMMA_SPELLINGS = {"g", "gamma", "gm", "\\gamma", "γ", "Γ"}


def path_vertices(kpoints, tol=1e-6):
    """Indices of the path's corners: both ends and every change of direction."""
    n = len(kpoints)
    if n == 0:
        return []
    if n == 1:
        return [0]
    out = [0]
    for i in range(1, n - 1):
        before = [b - a for a, b in zip(kpoints[i - 1], kpoints[i])]
        after = [b - a for a, b in zip(kpoints[i], kpoints[i + 1])]
        lb, la = math.hypot(*before), math.hypot(*after)
        if lb < tol or la < tol:
            out.append(i)
            continue
        cos = sum(x * y for x, y in zip(before, after)) / (lb * la)
        if cos < 1.0 - 1e-6:
            out.append(i)
    out.append(n - 1)
    return out


def bravais_index(data):
    """pw.x's ibrav from the run settings, or None."""
    for row in data.get("run_settings") or data.get("settings") or []:
        if len(row) >= 2 and row[0] == "Bravais-lattice index":
            try:
                return int(str(row[1]).split()[0])
            except (ValueError, IndexError):
                return None
    return None


def axes_in_alat(data):
    """The real-space axes in units of alat (rows), or None."""
    lattice = data.get("lattice") or []
    alat_bohr = data.get("alat_bohr")
    if len(lattice) != 3 or not alat_bohr:
        return None
    alat = alat_bohr * BOHR_TO_ANGSTROM
    return [[v / alat for v in row] for row in lattice]


def _equivalent(k, p, axes):
    """Whether k and p differ by a reciprocal lattice vector."""
    diff = [a - b for a, b in zip(k, p)]
    for axis in axes:
        phase = sum(d * x for d, x in zip(diff, axis))
        if abs(phase - round(phase)) > _TOL:
            return False
    return True


def _orbit(point):
    """The point under the 48 operations of the cubic group."""
    seen = set()
    for perm in itertools.permutations(point):
        for signs in itertools.product((1, -1), repeat=3):
            image = tuple(round(s * v, 6) for s, v in zip(signs, perm))
            if image not in seen:
                seen.add(image)
                yield image


def cubic_name(k, ibrav, axes):
    """Standard name of *k* in a cubic lattice, Γ in any lattice, or None.

    A point is first matched as written (so U stays U and K stays K, although
    the two are equivalent), then up to a reciprocal lattice vector.
    """
    if axes is None:
        return None
    if _equivalent(k, (0.0, 0.0, 0.0), axes):
        return GAMMA
    points = CUBIC_POINTS.get(ibrav)
    if not points:
        return None
    for name, point in points:
        for image in _orbit(point):
            if all(abs(a - b) < _TOL for a, b in zip(k, image)):
                return name
    for name, point in points:
        for image in _orbit(point):
            if _equivalent(k, image, axes):
                return name
    return None


def coordinate_label(k):
    """``(0.5, 0.5, 0.5)`` for a k point."""
    return "(" + ", ".join(f"{v:.3g}" if abs(v) > 1e-9 else "0" for v in k) + ")"


def clean_label(text):
    """A comment label as shown: G, Gamma or \\Gamma become Γ."""
    label = text.strip().strip("$").strip()
    if label.lower() in _GAMMA_SPELLINGS:
        return GAMMA
    return label


def input_candidates(output_path, named=None):
    """Input files that may belong to *output_path*, most likely first.

    pw.x does not echo its input, but it prints the file's name ("Reading input
    from si.in"): that file beside the output (or at the path as written), then
    the output's own stem with the usual suffixes.
    """
    out = []
    if named:
        if os.path.isabs(named):
            out.append(named)
        if output_path:
            out.append(os.path.join(os.path.dirname(output_path), os.path.basename(named)))
    if output_path:
        stem = os.path.splitext(output_path)[0]
        out += [stem + ext for ext in (".in", ".pwi", ".inp")]
    seen = set()
    return [p for p in out if not (p in seen or seen.add(p))]


def read_input_labels(input_path, n_kpoints, max_bytes=2_000_000):
    """{k index: label} from the comments of a ``*_b`` ``K_POINTS`` block.

    The i-th path point of the input is k point ``sum(weights before it)`` of
    the output. Returns {} when the file has no such block, no labels, or a
    path whose length does not match the *n_kpoints* pw.x computed.
    """
    try:
        if os.path.getsize(input_path) > max_bytes:
            return {}
        with open(input_path, encoding="utf-8", errors="replace") as f:
            lines = f.read().splitlines()
    except OSError:
        return {}
    for i, line in enumerate(lines):
        head = line.split("!")[0].split("#")[0].strip()
        match = re.match(r"K_POINTS\s*[({]?\s*(\w+)", head, re.IGNORECASE)
        if not match:
            continue
        if match.group(1).lower() not in _PATH_TYPES:
            return {}
        return _labels_from_block(lines[i + 1 :], n_kpoints)
    return {}


def _labels_from_block(lines, n_kpoints):
    rows = iter(lines)
    try:
        count = int(next(rows).split("!")[0].split("#")[0].split()[0])
    except (StopIteration, ValueError, IndexError):
        return {}
    labels = {}
    index = 0
    for n in range(count):
        try:
            line = next(rows)
        except StopIteration:
            return {}
        body, sep, comment = line.partition("!")
        if not sep:
            body, sep, comment = line.partition("#")
        fields = body.split()
        if len(fields) < 4:
            return {}
        label = clean_label(comment) if sep else ""
        if label:
            labels[index] = label
        if n < count - 1:
            try:
                index += int(float(fields[3]))
            except ValueError:
                return {}
    if index + 1 != n_kpoints:
        return {}
    return labels


def vertex_labels(kpoints, vertices, mode, input_labels=None, ibrav=None, axes=None):
    """{vertex index: label} for *mode* "names", "coordinates" or "none".

    Names come from *input_labels* first, then the cubic table; a corner with
    neither keeps its coordinates.
    """
    if mode == "none":
        return {}
    out = {}
    for i in vertices:
        k = kpoints[i]
        if mode == "coordinates":
            out[i] = coordinate_label(k)
            continue
        name = (input_labels or {}).get(i) or cubic_name(k, ibrav, axes)
        out[i] = name or coordinate_label(k)
    return out


def merged_ticks(xs, labels, tol=1e-9):
    """[(x, label)] with labels at the same x joined as ``K|U`` (a jump)."""
    ticks = []
    for i in sorted(labels):
        x = xs[i]
        if ticks and abs(ticks[-1][0] - x) < tol:
            if labels[i] != ticks[-1][1]:
                ticks[-1] = (x, ticks[-1][1] + "|" + labels[i])
            continue
        ticks.append((x, labels[i]))
    return ticks
