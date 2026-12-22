"""Names for the corners of a band-structure path.

pw.x prints only the coordinates of each k point (cartesian, units of
2pi/alat), never their names. Three sources are used, each optional:

- the path's corners themselves, found where the path changes direction;
- the names written as comments in the input's ``K_POINTS`` block
  (``0.5 0.5 0.5 10 ! L``), which pw.x ignores but people commonly write;
- the standard names of the cubic lattices (ibrav 1, 2, 3 and -3), where alat
  is the cubic lattice constant and the names are unambiguous. Other lattices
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
#: ibrav -3 (bcc with the other choice of primitive vectors) has the same
#: cubic reciprocal lattice, so it shares ibrav 3's names.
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


#: Half the last printed digit of the k coordinates in the eigenvalue listing
#: ("k = 0.3500 0.3500 0.3500"), the default precision of a path's points.
LISTING_PRECISION = 5e-5
#: The same for the k-point list printed with seven decimals.
LIST_PRECISION = 5e-8
#: A change of direction above this angle (radians) is always a corner, however
#: coarse the coordinates: real corners turn by far more.
_MAX_ANGLE_TOL = 0.35


_QUOTED_OR_COMMENT = re.compile(r"('[^'\n]*'|\"[^\"\n]*\")|!.*")


def strip_comments(text):
    """*text* of an input without its Fortran ``!`` comments (a quoted ! stays)."""
    return _QUOTED_OR_COMMENT.sub(lambda m: m.group(1) or "", text)


def _finite(k):
    return len(k) == 3 and all(math.isfinite(v) for v in k)


def path_kpoints(data):
    """The band k points, with the k-point list's seven decimals where they match.

    The eigenvalue listing prints k with four decimals, too coarse to tell a
    straight path from a corner; a bands run's k-point list ("k(  1) = (...)")
    lists the same points with seven. Returns (points, precision): the list's
    coordinates when it has one entry per band k point (or twice that, a
    spin-polarized listing) and agrees with the listing to its rounding,
    otherwise the listing itself.
    """
    bands = data.get("bands") or {}
    kpoints = [list(k) for k in bands.get("kpoints") or []]
    listed = [p.get("k") for p in data.get("kpoint_list") or []]
    n = len(kpoints)
    if not n or len(listed) not in (n, 2 * n):
        return kpoints, LISTING_PRECISION
    precise = []
    for coarse, fine in zip(kpoints, listed[:n]):
        if not fine or len(fine) != 3:
            return kpoints, LISTING_PRECISION
        for a, b in zip(coarse, fine):
            if (
                math.isfinite(a)
                and math.isfinite(b)
                and abs(a - b) > 2 * LISTING_PRECISION
            ):
                return kpoints, LISTING_PRECISION
        # A coordinate that overflowed one listing may be readable in the other.
        precise.append(list(fine) if _finite(fine) else coarse)
    return precise, LIST_PRECISION


def _direction_change(before, after, lb, la, precision):
    """Whether the path turns at a point, allowing for rounded coordinates."""
    cross = (
        before[1] * after[2] - before[2] * after[1],
        before[2] * after[0] - before[0] * after[2],
        before[0] * after[1] - before[1] * after[0],
    )
    dot = sum(x * y for x, y in zip(before, after))
    angle = math.atan2(math.hypot(*cross), dot)
    # Each component of a step is off by up to two roundings; that tilts a
    # step of length l by about 2*sqrt(3)*precision/l.
    tol = 1e-6 + 2 * math.sqrt(3) * precision * (1.0 / lb + 1.0 / la)
    return angle > min(tol, _MAX_ANGLE_TOL)


def path_vertices(kpoints, tol=1e-6, precision=LISTING_PRECISION):
    """Indices of the path's corners: both ends and every change of direction.

    *precision* is how far each coordinate may be from the true point (half
    the last printed digit), so that rounding does not make corners of a
    straight path. Points with a non-finite coordinate are left out.
    """
    finite = [i for i, k in enumerate(kpoints) if _finite(k)]
    n = len(finite)
    if n == 0:
        return []
    if n == 1:
        return finite
    out = [finite[0]]
    for j in range(1, n - 1):
        a, b, c = (kpoints[finite[j + d]] for d in (-1, 0, 1))
        before = [y - x for x, y in zip(a, b)]
        after = [y - x for x, y in zip(b, c)]
        lb, la = math.hypot(*before), math.hypot(*after)
        if lb < tol or la < tol:
            out.append(finite[j])
            continue
        if _direction_change(before, after, lb, la, precision):
            out.append(finite[j])
    out.append(finite[-1])
    return out


def _typical_step(kpoints):
    """The median length of the path's steps between finite points, or None."""
    steps = []
    for i in range(len(kpoints) - 1):
        if _finite(kpoints[i]) and _finite(kpoints[i + 1]):
            steps.append(math.dist(kpoints[i], kpoints[i + 1]))
    positive = sorted(d for d in steps if d > 0)
    return positive[len(positive) // 2] if positive else None


def _is_long_step(kpoints, i, typical, factor):
    return (
        typical is not None
        and i + 1 < len(kpoints)
        and _finite(kpoints[i])
        and _finite(kpoints[i + 1])
        and math.dist(kpoints[i], kpoints[i + 1]) > factor * typical
    )


def detect_jumps(kpoints, vertices, factor=4.0):
    """{i: the path jumps from point i to i + 1}, guessed without the input.

    A jump (``U 1`` then ``K`` in the input) puts two corners next to each
    other with one long step between them; a real segment between adjacent
    corners is as short as the path's other steps.
    """
    typical = _typical_step(kpoints)
    corners = set(vertices)
    return {
        i
        for i in range(len(kpoints) - 1)
        if i in corners
        and i + 1 in corners
        and _is_long_step(kpoints, i, typical, factor)
    }


def long_jumps(kpoints, candidates, factor=4.0):
    """The *candidates* (rows of weight 1 in the input) that are real jumps.

    A weight of 1 also makes a real segment of one step (``X 1`` then ``W``);
    only a step much longer than the path's others leaves the line.
    """
    typical = _typical_step(kpoints)
    certain = getattr(candidates, "certain", ())
    return {
        i
        for i in candidates
        if i in certain or _is_long_step(kpoints, i, typical, factor)
    }


class InputJumps(set):
    """Rows of weight 1 (jump candidates) and of weight 0, whose jumps are *certain*."""

    def __init__(self, items=(), certain=()):
        super().__init__(items)
        self.certain = frozenset(certain)


def path_jumps(kpoints, input_jumps=None, precision=LISTING_PRECISION):
    """{i: the path jumps from point i to i + 1} of a band (or phonon) path.

    *input_jumps* are the rows of weight 1 of the input's path, or None when
    no input matched the path; then two adjacent corners with a long step
    between them are taken for a jump.
    """
    if input_jumps is None:
        return detect_jumps(kpoints, path_vertices(kpoints, precision=precision))
    return long_jumps(kpoints, input_jumps) if input_jumps else set()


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
    points = CUBIC_POINTS.get(3 if ibrav == -3 else ibrav)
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
    path = read_input_path(input_path, n_kpoints, max_bytes)
    return path["labels"] if path else {}


def read_input_path(input_path, n_kpoints, max_bytes=2_000_000):
    """{"labels": {k index: label}, "jumps": {k index}} of a ``*_b`` block, or None.

    A path point with weight 1 is followed directly by the next one: the path
    jumps there (``U 1`` then ``K 10``), and *jumps* holds the index of the
    point before the jump. None when the file has no such block or a path
    whose length does not match the *n_kpoints* pw.x computed.
    """
    try:
        if os.path.getsize(input_path) > max_bytes:
            return None
        with open(input_path, encoding="utf-8", errors="replace") as f:
            lines = f.read().splitlines()
    except OSError:
        return None
    for i, line in enumerate(lines):
        head = line.split("!")[0].split("#")[0].strip()
        match = re.match(r"K_POINTS\s*[({]?\s*(\w+)", head, re.IGNORECASE)
        if not match:
            continue
        if match.group(1).lower() not in _PATH_TYPES:
            return None
        return _path_from_block(lines[i + 1 :], n_kpoints)
    return None


def _block_rows(lines):
    """The block's lines that hold data: comment-only and blank lines skipped."""
    for line in lines:
        if line.split("!")[0].split("#")[0].strip():
            yield line


def _labels_from_block(lines, n_kpoints):
    """{k index: label} of the block's rows, or {} (see read_input_labels)."""
    path = _path_from_block(lines, n_kpoints)
    return path["labels"] if path else {}


def _path_from_block(lines, n_kpoints):
    rows = _block_rows(lines)
    try:
        count = int(next(rows).split("!")[0].split("#")[0].split()[0])
    except (StopIteration, ValueError, IndexError):
        return None
    labels = {}
    jumps = set()
    certain = set()
    index = 0
    for n in range(count):
        try:
            line = next(rows)
        except StopIteration:
            return None
        body, sep, comment = line.partition("!")
        if not sep:
            body, sep, comment = line.partition("#")
        fields = body.split()
        # A point may be a letter of QE's label tables with its weight ("X 20").
        named = len(fields) >= 2 and fields[0][:1].isalpha()
        if len(fields) < 4 and not named:
            return None
        label = clean_label(comment) if sep else ""
        if named and not label:
            label = GAMMA if fields[0].lower() == "gg" else clean_label(fields[0])
        if label:
            labels[index] = label
        if n < count - 1:
            try:
                weight = int(float(fields[1] if named else fields[3]))
            except ValueError:
                return None
            if weight == 1:
                jumps.add(index)
            if weight == 0:
                # generate_k_along_lines: the next point follows at once, off the line.
                jumps.add(index)
                certain.add(index)
                weight = 1
            index += weight
    if index + 1 != n_kpoints:
        return None
    return {"labels": labels, "jumps": InputJumps(jumps, certain)}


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
