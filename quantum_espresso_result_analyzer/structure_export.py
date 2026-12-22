"""CIF and POSCAR files of a structure with its cell.

Both carry the cell, which a plain XYZ file loses, so a relaxed structure can
go on to VESTA, ASE, VASP-style tools or a paper's supporting information.
Coordinates are written as pw.x left them, fractional and not wrapped into
the cell, so a molecule that crosses the cell boundary stays whole.
"""

from PySide6.QtWidgets import QFileDialog, QMessageBox

from .parser_structure import _det, _inverse
from .results import cell_parameters
from .utils import get_default_export_path, notify


def fractional(coords, lattice):
    """Fractional coordinates of Cartesian *coords* (Angstrom) in *lattice*, or None."""
    inverse = _inverse(lattice) if lattice and len(lattice) == 3 else None
    if inverse is None:
        return None
    return [
        [sum(xyz[i] * inverse[i][k] for i in range(3)) for k in range(3)]
        for xyz in coords
    ]


def _right_handed(lattice):
    """Return *lattice* with positive determinant (flipping a3 if left-handed)."""
    if lattice and len(lattice) == 3 and _det(lattice) < 0:
        return [
            list(lattice[0]),
            list(lattice[1]),
            [0.0 if v == 0 else -v for v in lattice[2]],
        ]
    return lattice


def _lattice_flags(axes, lattice, tol=1e-4):
    """Which lattice vectors lie wholly in the directions left free by *axes* (x, y, z).

    Selective dynamics flags act along the lattice vectors in Direct and in
    Cartesian mode, while if_pos acts along x, y and z.
    """
    return [
        all(free or abs(v) <= tol for free, v in zip(axes, vector))
        for vector in lattice
    ]


def held_more(free_axes, lattice):
    """Atom numbers whose if_pos no Selective dynamics flags can express in *lattice*."""
    if not free_axes or not lattice or len(lattice) != 3:
        return []
    return [
        n
        for n, axes in enumerate(free_axes, 1)
        if sum(_lattice_flags(axes, lattice)) < sum(map(bool, axes))
    ]


def _check(atoms, coords, lattice):
    if not atoms or len(atoms) != len(coords):
        raise ValueError("The structure has no atoms to write.")
    lattice = _right_handed(lattice)
    frac = fractional(coords, lattice)
    if frac is None:
        raise ValueError("The structure has no cell to write.")
    return frac, lattice


def to_cif(atoms, coords, lattice, title="structure"):
    """CIF text in space group P1, with fractional coordinates."""
    frac, lattice = _check(atoms, coords, lattice)
    params = cell_parameters(lattice)
    name = "".join(c if c.isalnum() or c in "_-." else "_" for c in title) or "structure"
    lines = [
        f"data_{name}",
        "_symmetry_space_group_name_H-M   'P 1'",
        "_symmetry_Int_Tables_number      1",
        f"_cell_length_a      {params['a']:.6f}",
        f"_cell_length_b      {params['b']:.6f}",
        f"_cell_length_c      {params['c']:.6f}",
        f"_cell_angle_alpha   {params['alpha']:.6f}",
        f"_cell_angle_beta    {params['beta']:.6f}",
        f"_cell_angle_gamma   {params['gamma']:.6f}",
        f"_cell_volume        {params['volume']:.6f}",
        "",
        "loop_",
        "_symmetry_equiv_pos_as_xyz",
        "  'x, y, z'",
        "",
        "loop_",
        "_atom_site_label",
        "_atom_site_type_symbol",
        "_atom_site_fract_x",
        "_atom_site_fract_y",
        "_atom_site_fract_z",
    ]
    counts = {}
    for element, (x, y, z) in zip(atoms, frac):
        counts[element] = counts.get(element, 0) + 1
        label = f"{element}{counts[element]}"
        lines.append(f"  {label:<6} {element:<3} {x:12.8f} {y:12.8f} {z:12.8f}")
    return "\n".join(lines) + "\n"


# pylint: disable-next=too-many-arguments,too-many-positional-arguments
def to_poscar(atoms, coords, lattice, title="structure", free_axes=None):
    """VASP 5 POSCAR text: the cell as given, atoms grouped by element, Direct.

    POSCAR needs each element's atoms together, so the atoms are reordered,
    keeping their order within each element. With *free_axes* (per atom,
    which of x, y, z may move) the file has Selective dynamics flags; an atom
    of ``held_more`` moves only along the lattice vectors its if_pos allows.
    """
    frac, lattice = _check(atoms, coords, lattice)
    order = []
    for element in atoms:
        if element not in order:
            order.append(element)
    indices = [i for element in order for i, a in enumerate(atoms) if a == element]
    fixed = free_axes and any(not all(axes) for axes in free_axes)
    lines = [title.replace("\n", " ") or "structure", "1.0"]
    for vector in lattice:
        lines.append("  " + " ".join(f"{v:16.10f}" for v in vector))
    lines.append("  " + " ".join(f"{e:>4}" for e in order))
    lines.append("  " + " ".join(f"{atoms.count(e):>4}" for e in order))
    if fixed:
        lines.append("Selective dynamics")
    lines.append("Direct")
    for i in indices:
        row = "  " + " ".join(f"{v:16.10f}" for v in frac[i])
        if fixed:
            axes = free_axes[i] if i < len(free_axes) else [True, True, True]
            row += "   " + " ".join("T" if free else "F" for free in _lattice_flags(axes, lattice))
        lines.append(row)
    return "\n".join(lines) + "\n"


# pylint: disable-next=too-many-arguments,too-many-positional-arguments
def structure_text(fmt, atoms, coords, lattice, title="structure", free_axes=None):
    """The text of *fmt* ("cif" or "poscar")."""
    if fmt == "cif":
        return to_cif(atoms, coords, lattice, title)
    if fmt == "poscar":
        return to_poscar(atoms, coords, lattice, title, free_axes)
    raise ValueError(f"Unknown format: {fmt}")


#: File-dialog filters, in the order offered.
FILTERS = (
    ("cif", "CIF (*.cif)"),
    ("poscar", "VASP POSCAR (POSCAR *.vasp)"),
)


def format_of(path, chosen_filter=""):
    """("cif" or "poscar") for a saved *path*: its extension, else the filter."""
    name = path.replace("\\", "/").rsplit("/", 1)[-1].lower()
    if name.endswith(".cif"):
        return "cif"
    if name.endswith(".vasp") or name.startswith(("poscar", "contcar")):
        return "poscar"
    for fmt, text in FILTERS:
        if text == chosen_filter:
            return fmt
    return "cif"


# pylint: disable-next=too-many-arguments,too-many-positional-arguments
def save_structure(path, chosen_filter, atoms, coords, lattice, title, free_axes=None):
    """Write the structure to *path* in the format its name or filter picks."""
    fmt = format_of(path, chosen_filter)
    text = structure_text(fmt, atoms, coords, lattice, title, free_axes)
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(text)
    return fmt


# pylint: disable-next=too-many-arguments,too-many-positional-arguments
def ask_and_save(parent, base_path, structure, title, free_axes=None, suffix="_final"):
    """Ask for a file and save *structure* ({atoms, coords, lattice}) there.

    Returns the path written, or None when cancelled or on an error (shown).
    """
    default = get_default_export_path(base_path or "", suffix=suffix, extension=".cif")
    path, chosen = QFileDialog.getSaveFileName(
        parent, "Export Structure", default, ";;".join(text for _, text in FILTERS)
    )
    if not path:
        return None
    try:
        fmt = save_structure(
            path,
            chosen,
            structure.get("atoms") or [],
            structure.get("coords") or [],
            structure.get("lattice") or [],
            title,
            free_axes,
        )
    except (OSError, ValueError) as e:
        QMessageBox.critical(parent, "Export Error", str(e))
        return None
    held = held_more(free_axes, structure.get("lattice")) if fmt == "poscar" else []
    if held:
        QMessageBox.warning(
            parent,
            "Fixed Atoms",
            "VASP fixes atoms along the lattice vectors, Quantum ESPRESSO along "
            "x, y and z. In this cell the two differ, so these atoms can move in "
            f"fewer directions in the POSCAR than in the run: "
            f"{', '.join(map(str, held[:20]))}{' ...' if len(held) > 20 else ''}",
        )
    notify(parent, f"Saved {path} ({'CIF' if fmt == 'cif' else 'POSCAR'})")
    return path
