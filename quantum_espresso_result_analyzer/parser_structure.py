"""Structure parsing: the cell and the atoms, as given at the start and after each step."""

import re

#: Bohr radius in Angstrom, the value Quantum ESPRESSO itself uses (BOHR_RADIUS_ANGS).
BOHR_TO_ANGSTROM = 0.52917720859

_ALAT = re.compile(r"lattice parameter \(alat\)\s*=\s*([-\d.Ee+]+)\s*a\.u\.")
_AXIS = re.compile(r"a\(([123])\) = \(\s*([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s*\)")
_TAU = re.compile(
    r"^\s*\d+\s+(\S+)\s+tau\(\s*\d+\)\s*=\s*\(\s*([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)"
)
_SPECIES = re.compile(r"^\s*(\S+)\s+[\d.]+\s+[\d.]+\s+([A-Z][a-z]?)\s*\(")
_CELL_BLOCK = re.compile(
    r"^CELL_PARAMETERS\s*\(\s*(alat\s*=\s*([-\d.]+)|bohr|angstrom)\s*\)"
)
_POS_BLOCK = re.compile(r"^ATOMIC_POSITIONS\s*\(\s*(crystal|angstrom|bohr|alat)\s*\)")
_NUMBER = r"[-+]?\d*\.?\d+(?:[EeDd][-+]?\d+)?"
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
                    alat_bohr = float(match.group(1))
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
                            float(v) for v in match.groups()[1:]
                        ]
            if not start_labels and "positions (alat units)" in line:
                start_line = i
                for row in lines[i + 1 :]:
                    match = _TAU.match(row)
                    if not match:
                        break
                    start_labels.append(match.group(1))
                    start_tau.append([float(v) for v in match.groups()[1:]])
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
            scale = float(match.group(2)) * BOHR_TO_ANGSTROM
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
    """Whether the atoms sit in their cell as one molecule with vacuum around it."""
    if len(lattice) != 3 or not coords:
        return False
    for axis in range(3):
        extent = max(c[axis] for c in coords) - min(c[axis] for c in coords)
        length = sum(v * v for v in lattice[axis]) ** 0.5
        if length < extent + _ISOLATION_MARGIN:
            return False
    return True
