"""Structure parsing: the cell and the atoms, as given at the start and after each step."""

import re

from .constants import BOHR_TO_ANGSTROM

try:  # materialized from the shared periodic-elements module
    from .elements import SYMBOLS as _SYMBOLS
except ImportError:  # pragma: no cover - keeps the parser usable standalone
    _SYMBOLS = (
        "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co"
        " Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb"
        " Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re"
        " Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es"
        " Fm Md No Lr"
    ).split()
_ELEMENTS = frozenset(_SYMBOLS)

_NUMBER = r"[-+]?\d*\.?\d+(?:[EeDd][-+]?\d+)?"
_ALAT = re.compile(rf"lattice parameter \(alat\)\s*=\s*({_NUMBER})\s*a\.u\.")
#: celldm(1) is alat with six decimals; the "lattice parameter" line has four.
_CELLDM1 = re.compile(rf"celldm\(1\)=\s*({_NUMBER})")
_AXIS = re.compile(rf"a\(([123])\) = \(\s*({_NUMBER})\s*({_NUMBER})\s*({_NUMBER})\s*\)")
#: The site number is I4 too: from 10000 atoms on both fields are asterisks.
_TAU = re.compile(
    rf"^\s*(?:\d+|\*+)\s+(\S+)\s+tau\(\s*(?:\d+|\*+)\)\s*=\s*\(\s*({_NUMBER})\s*({_NUMBER})\s*({_NUMBER})"
)
_NAT = re.compile(r"number of atoms/cell\s*=\s*(\d+)")
_SPECIES = re.compile(r"^\s*(\S+)\s+[\d.]+\s+[\d.]+\s+(\S+)")
_CELL_BLOCK = re.compile(
    rf"^CELL_PARAMETERS\s*\(\s*(alat\s*=\s*({_NUMBER})|bohr|angstrom)\s*\)"
)
_POS_BLOCK = re.compile(r"^ATOMIC_POSITIONS\s*\(\s*(crystal|angstrom|bohr|alat)\s*\)")
_POS_ROW = re.compile(rf"^\s*(\S+)\s+({_NUMBER})\s+({_NUMBER})\s+({_NUMBER})")
#: The if_pos flags pw.x prints after an atom with a fixed component.
_IF_POS = re.compile(rf"^\s*\S+(?:\s+{_NUMBER}){{3}}\s+([01])\s+([01])\s+([01])\s*$")

#: Extra room around a molecule that marks it as isolated in its cell, Angstrom.
_ISOLATION_MARGIN = 3.0


def _float(text):
    """A Fortran number, D exponent included."""
    return float(text.replace("D", "E").replace("d", "e"))


def _matmul_row(frac, lattice):
    """Cartesian position of fractional coordinates *frac* in *lattice*."""
    return [sum(frac[i] * lattice[i][k] for i in range(3)) for k in range(3)]


def element_symbol(text):
    """*text* as an element symbol in its usual case (``FE`` -> ``Fe``), or None."""
    symbol = text[:1].upper() + text[1:].lower()
    return symbol if symbol in _ELEMENTS else None


def element_of(label, species=None):
    """The element of an atom label (``Fe1``, ``O_h``, ``Hw``).

    From its pseudopotential when *species* knows the label.

    Two leading letters are the element only when they name one (``Fe1`` ->
    Fe); otherwise the first letter is (``Hw`` -> H, ``Ow`` -> O).
    """
    if species and label in species:
        return species[label]
    match = re.match(r"[A-Za-z]{1,2}", label)
    if not match:
        return label
    letters = match.group(0)
    guess = letters[0].upper() + letters[1:].lower()
    if len(letters) == 2 and guess not in _ELEMENTS and letters[0].upper() in _ELEMENTS:
        return letters[0].upper()
    return guess


def _species_element(label, psd):
    """The element of a species row: its pseudopotential's element when it names one."""
    return element_symbol(psd.split("(")[0]) or element_of(label)


class _StructureParsingMixin:
    """Fills atoms, coords, lattice and the per-step structures."""

    def parse_structure(self):
        """The initial structure, every later one, and the final one."""
        lines = self.lines
        alat_bohr = None
        celldm1 = None
        species = {}
        axes = {}
        start_labels, start_tau = [], []
        start_line = None
        nat = None
        self._has_final_block = False
        for i, line in enumerate(lines):
            if nat is None and "number of atoms/cell" in line:
                match = _NAT.search(line)
                if match:
                    nat = int(match.group(1))
            if alat_bohr is None:
                match = _ALAT.search(line)
                if match:
                    alat_bohr = _float(match.group(1))
            if celldm1 is None and "celldm(1)" in line:
                match = _CELLDM1.search(line)
                if match and _float(match.group(1)) > 0:
                    celldm1 = _float(match.group(1))
            if "atomic species   valence    mass" in line:
                for j in range(i + 1, len(lines)):
                    row = lines[j]
                    if not row.strip():
                        break
                    match = _SPECIES.match(row)
                    if match:
                        species[match.group(1)] = _species_element(
                            match.group(1), match.group(2)
                        )
            if not axes and "crystal axes: (cart. coord. in units of alat)" in line:
                for row in lines[i + 1 : i + 4]:
                    match = _AXIS.search(row)
                    if match:
                        axes[int(match.group(1))] = [
                            _float(v) for v in match.groups()[1:]
                        ]
            if not start_labels and "positions (alat units)" in line:
                start_line = i
                for j in range(i + 1, len(lines)):
                    match = _TAU.match(lines[j])
                    if not match:
                        break
                    start_labels.append(match.group(1))
                    start_tau.append([_float(v) for v in match.groups()[1:]])
        if celldm1 is not None and (
            alat_bohr is None or abs(celldm1 - alat_bohr) < 1e-3
        ):
            alat_bohr = celldm1  # the same alat, two more decimals
        if alat_bohr is None:
            return
        self.data["alat_bohr"] = alat_bohr
        self.data["species"] = species
        alat = alat_bohr * BOHR_TO_ANGSTROM
        lattice = []
        if len(axes) == 3:
            lattice = [[v * alat for v in axes[n]] for n in (1, 2, 3)]
        self._nat = nat
        steps = []
        start_end = (start_line or 0) + 1 + len(start_labels)
        if self._complete_block(start_labels, start_end):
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
        self.data["free_axes"] = self._free_axes()
        final = self._final_structure(alat_bohr, lattice, species)
        if (
            final is not None
            and len(steps) >= 2
            and steps[-1]["line"] == final["line"]
            and _same_structure(steps[-1], steps[-2])
        ):
            # A converged relax repeats its last geometry as the final block.
            steps.pop()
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
        lines = self.lines
        stop = len(lines) if stop is None else min(stop, len(lines))
        steps = []
        current = lattice
        for i in range(start, stop):
            line = lines[i]
            if not line.startswith(("CELL_PARAMETERS", "ATOMIC_POSITIONS")):
                continue
            cell = _CELL_BLOCK.match(line)
            if cell:
                rows = lines[i + 1 : min(i + 4, stop)]
                current = self._read_cell(rows, cell) or current
                continue
            positions = _POS_BLOCK.match(line)
            if positions:
                atoms, coords = self._read_positions(
                    lines, i + 1, stop, positions.group(1), alat_bohr, current, species
                )
                if self._complete_block(atoms, i + 1 + len(atoms)):
                    steps.append(
                        {
                            "atoms": atoms,
                            "coords": coords,
                            "lattice": current,
                            "line": i,
                        }
                    )
        return steps

    def _complete_block(self, atoms, after):
        """Whether a positions block holds every atom, not a block still being written.

        pw.x prints all nat atoms; without the starting structure to count
        them, a block is complete once a line follows its last row.
        """
        nat = getattr(self, "_nat", None)
        if nat is not None:
            return len(atoms) == nat
        return bool(atoms) and after < len(self.lines)

    def _free_axes(self):
        """Per atom, [x, y, z] that may move, from the if_pos flags; None if all may.

        pw.x prints the flags after each atom of an ATOMIC_POSITIONS block
        that has a fixed component, and the constraints hold for the whole
        run, so the first block with flags gives them.
        """
        for i, line in enumerate(self.lines):
            if not _POS_BLOCK.match(line):
                continue
            free = []
            for j in range(i + 1, len(self.lines)):
                row = self.lines[j]
                match = _POS_ROW.match(row)
                if not match or match.group(1).startswith(("End", "CELL", "ATOMIC")):
                    break
                flags = _IF_POS.match(row)
                free.append(
                    [flags.group(k) == "1" for k in (1, 2, 3)]
                    if flags
                    else [True, True, True]
                )
            if not all(all(axes) for axes in free):
                return free
        return None

    def _final_structure(self, alat_bohr, lattice, species):
        """The structure in the last Begin/End final coordinates block, or None.

        An lsda relax that reaches zero magnetization prints a final block,
        checks it with a new SCF, and may go on to a second one.
        """
        begin = next(
            (
                i
                for i in range(len(self.lines) - 1, -1, -1)
                if self.lines[i].startswith("Begin final coordinates")
            ),
            None,
        )
        if begin is None:
            return None
        self._has_final_block = True
        end = next(
            (
                i
                for i in range(begin, len(self.lines))
                if self.lines[i].startswith("End final coordinates")
            ),
            len(self.lines),
        )
        # The cell in force is the last one printed before the final block.
        before = [s for s in self.data["structures"] if s["line"] < begin]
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
            # 3F14.9: a value of -100 or less touches the one before it.
            parts = re.findall(_NUMBER, row)
            if len(parts) < 3:
                return None
            try:
                vectors.append([_float(v) * scale for v in parts[:3]])
            except ValueError:
                return None
        return vectors if len(vectors) == 3 else None

    @staticmethod
    def _read_positions(lines, first, stop, unit, alat_bohr, lattice, species):
        """Elements and Cartesian Angstrom coordinates of the block starting at *first*."""
        atoms, coords = [], []
        for j in range(first, stop):
            match = _POS_ROW.match(lines[j])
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


def _same_structure(a, b, tolerance=1e-6):
    """Whether two structures have the same atoms, positions and cell (Angstrom)."""
    if a["atoms"] != b["atoms"] or len(a["lattice"]) != len(b["lattice"]):
        return False
    pairs = list(zip(a["coords"], b["coords"])) + list(zip(a["lattice"], b["lattice"]))
    return all(
        abs(u - v) <= tolerance for p, q in pairs for u, v in zip(p, q)
    )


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
