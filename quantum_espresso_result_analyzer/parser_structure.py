"""Structure parsing: the cell and the atoms, as given at the start and after each step."""

import re

from .constants import BOHR_TO_ANGSTROM

_NUMBER = r"[-+]?\d*\.?\d+(?:[EeDd][-+]?\d+)?"
_ALAT = re.compile(rf"lattice parameter \(alat\)\s*=\s*({_NUMBER})\s*a\.u\.")
_AXIS = re.compile(rf"a\(([123])\) = \(\s*({_NUMBER})\s*({_NUMBER})\s*({_NUMBER})\s*\)")
_TAU = re.compile(
    rf"^\s*\d+\s+(\S+)\s+tau\(\s*\d+\)\s*=\s*\(\s*({_NUMBER})\s*({_NUMBER})\s*({_NUMBER})"
)
_SPECIES = re.compile(r"^\s*(\S+)\s+[\d.]+\s+[\d.]+\s+([A-Z][a-z]?)\s*\(")
_CELL_BLOCK = re.compile(
    rf"^CELL_PARAMETERS\s*\(\s*(alat\s*=\s*({_NUMBER})|bohr|angstrom)\s*\)"
)
_POS_BLOCK = re.compile(r"^ATOMIC_POSITIONS\s*\(\s*(crystal|angstrom|bohr|alat)\s*\)")
_POS_ROW = re.compile(rf"^\s*(\S+)\s+({_NUMBER})\s+({_NUMBER})\s+({_NUMBER})")

#: Extra room around a molecule that marks it as isolated in its cell, Angstrom.
_ISOLATION_MARGIN = 3.0


def _float(text):
    """A Fortran number, D exponent included."""
    return float(text.replace("D", "E").replace("d", "e"))


def _matmul_row(frac, lattice):
    """Cartesian position of fractional coordinates *frac* in *lattice*."""
    return [sum(frac[i] * lattice[i][k] for i in range(3)) for k in range(3)]


def element_of(label, species=None):
    """The element of an atom label (``Fe1``, ``O_h``), from its pseudopotential when known."""
    if species and label in species:
        return species[label]
    match = re.match(r"[A-Za-z]{1,2}", label)
    if not match:
        return label
    letters = match.group(0)
    return letters[0].upper() + letters[1:].lower()


class _StructureParsingMixin:
    """Fills atoms, coords, lattice and the per-step structures."""

    def parse_structure(self):
        """The initial structure, every later one, and the final one."""
        lines = self.lines
        alat_bohr = None
        species = {}
        axes = {}
        start_labels, start_tau = [], []
        start_line = None
        for i, line in enumerate(lines):
            if alat_bohr is None:
                match = _ALAT.search(line)
                if match:
                    alat_bohr = _float(match.group(1))
            if "atomic species   valence    mass" in line:
                for row in lines[i + 1 :]:
                    match = _SPECIES.match(row)
                    if not match:
                        break
                    species[match.group(1)] = match.group(2)
            if not axes and "crystal axes: (cart. coord. in units of alat)" in line:
                for row in lines[i + 1 : i + 4]:
                    match = _AXIS.search(row)
                    if match:
                        axes[int(match.group(1))] = [
                            _float(v) for v in match.groups()[1:]
                        ]
            if not start_labels and "positions (alat units)" in line:
                start_line = i
                for row in lines[i + 1 :]:
                    match = _TAU.match(row)
                    if not match:
                        break
                    start_labels.append(match.group(1))
                    start_tau.append([_float(v) for v in match.groups()[1:]])
        if alat_bohr is None:
            return
        self.data["alat_bohr"] = alat_bohr
        self.data["species"] = species
        alat = alat_bohr * BOHR_TO_ANGSTROM
        lattice = []
        if len(axes) == 3:
            lattice = [[v * alat for v in axes[n]] for n in (1, 2, 3)]
        steps = []
        if start_labels:
            steps.append(
                {
                    "atoms": [element_of(l, species) for l in start_labels],
                    "coords": [[v * alat for v in t] for t in start_tau],
                    "lattice": lattice,
                    "line": start_line,
                }
            )
        steps.extend(self._later_structures(alat_bohr, lattice, species))
        self.data["structures"] = steps
        final = self._final_structure(alat_bohr, lattice, species)
        if final is None and steps:
            final = steps[-1]
        if final is None:
            return
        self.data["atoms"] = final["atoms"]
        self.data["coords"] = final["coords"]
        self.data["lattice"] = final["lattice"]
        self.data["isolated_molecule"] = is_isolated(final["coords"], final["lattice"])

    def _later_structures(self, alat_bohr, lattice, species, start=0, stop=None):
        """Each ATOMIC_POSITIONS block after *start*, with the cell then in force."""
        lines = self.lines[start:stop]
        steps = []
        current = lattice
        for i, line in enumerate(lines):
            cell = _CELL_BLOCK.match(line)
            if cell:
                current = self._read_cell(lines[i + 1 : i + 4], cell) or current
                continue
            positions = _POS_BLOCK.match(line)
            if positions:
                atoms, coords = self._read_positions(
                    lines[i + 1 :], positions.group(1), alat_bohr, current, species
                )
                if atoms:
                    steps.append(
                        {
                            "atoms": atoms,
                            "coords": coords,
                            "lattice": current,
                            "line": start + i,
                        }
                    )
        return steps

    def _final_structure(self, alat_bohr, lattice, species):
        """The structure between Begin and End final coordinates, or None."""
        begin = next(
            (
                i
                for i, l in enumerate(self.lines)
                if l.startswith("Begin final coordinates")
            ),
            None,
        )
        if begin is None:
            return None
        end = next(
            (
                i
                for i in range(begin, len(self.lines))
                if self.lines[i].startswith("End final coordinates")
            ),
            len(self.lines),
        )
        # The cell in force is the last one printed before the final block.
        before = self._later_structures(alat_bohr, lattice, species, 0, begin)
        current = before[-1]["lattice"] if before else lattice
        found = self._later_structures(alat_bohr, current, species, begin, end)
        return found[-1] if found else None

    @staticmethod
    def _read_cell(rows, match):
        """Three lattice vectors in Angstrom from the rows after a CELL_PARAMETERS line."""
        if match.group(1).startswith("alat"):
            scale = _float(match.group(2)) * BOHR_TO_ANGSTROM
        elif match.group(1) == "bohr":
            scale = BOHR_TO_ANGSTROM
        else:
            scale = 1.0
        vectors = []
        for row in rows:
            parts = row.split()
            if len(parts) < 3:
                return None
            try:
                vectors.append([_float(v) * scale for v in parts[:3]])
            except ValueError:
                return None
        return vectors if len(vectors) == 3 else None

    @staticmethod
    def _read_positions(rows, unit, alat_bohr, lattice, species):
        """Elements and Cartesian Angstrom coordinates of one ATOMIC_POSITIONS block."""
        atoms, coords = [], []
        for row in rows:
            match = _POS_ROW.match(row)
            if not match or match.group(1).startswith(("End", "CELL", "ATOMIC")):
                break
            xyz = [_float(match.group(k)) for k in (2, 3, 4)]
            if unit == "crystal":
                if len(lattice) != 3:
                    return [], []
                xyz = _matmul_row(xyz, lattice)
            elif unit == "bohr":
                xyz = [v * BOHR_TO_ANGSTROM for v in xyz]
            elif unit == "alat":
                xyz = [v * alat_bohr * BOHR_TO_ANGSTROM for v in xyz]
            atoms.append(element_of(match.group(1), species))
            coords.append(xyz)
        return atoms, coords


def is_isolated(coords, lattice):
    """Whether the atoms sit in their cell as one molecule with vacuum around it.

    Along each cell vector the atoms' fractional coordinates leave a largest
    empty interval (wrapping around, so a molecule cut by the cell boundary
    counts as whole); times the spacing of the lattice planes it is the
    vacuum between periodic images. Isolated when that is at least
    _ISOLATION_MARGIN along all three, for any cell shape.
    """
    if len(lattice) != 3 or not coords:
        return False
    inverse = _inverse(lattice)
    volume = abs(_det(lattice))
    if inverse is None or volume < 1e-9:
        return False
    fractions = [_matmul_row(c, inverse) for c in coords]
    for axis in range(3):
        j, k = (axis + 1) % 3, (axis + 2) % 3
        cross = _cross(lattice[j], lattice[k])
        spacing = volume / sum(v * v for v in cross) ** 0.5
        values = sorted(f[axis] % 1.0 for f in fractions)
        gaps = [b - a for a, b in zip(values, values[1:])]
        gaps.append(values[0] + 1.0 - values[-1])
        if max(gaps) * spacing < _ISOLATION_MARGIN:
            return False
    return True


def _cross(a, b):
    return [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]


def _det(m):
    return sum(m[0][i] * _cross(m[1], m[2])[i] for i in range(3))


def _inverse(m):
    """Inverse of a 3x3 matrix of row vectors, so that frac = cart @ inverse; None if singular."""
    det = _det(m)
    if abs(det) < 1e-12:
        return None
    # Columns of the inverse are the reciprocal vectors (b x c, c x a, a x b) / det.
    cols = [_cross(m[1], m[2]), _cross(m[2], m[0]), _cross(m[0], m[1])]
    return [[cols[c][r] / det for c in range(3)] for r in range(3)]
