"""Shared helpers: atomic JSON save, default export paths and host status-bar notify."""

import json
import logging
import math
import os
import stat
import time

# Known dummy / pseudo-atom labels used in quantum-chemistry output files.
_DUMMY_SYMBOLS: frozenset[str] = frozenset(
    {"*", "-", "X", "DA", "DU", "DUM", "DUMMY", "Q", "BQ", "LP"}
)


def get_default_export_path(base_path, suffix="_analyzed", extension=""):
    """
    Generates a default export path based on the input file path.
    Example: 'job.out' -> 'job_analyzed.csv'
    """
    if not base_path:
        return ""
    dirname = os.path.dirname(base_path)
    filename_base = os.path.splitext(os.path.basename(base_path))[0]
    new_filename = f"{filename_base}{suffix}{extension}"
    return os.path.join(dirname, new_filename)


def _replace_with_retry(tmp_path, path, attempts=5, delay=0.05):
    """``os.replace`` with Windows-specific recovery.

    On Windows the destination is opened by the replace itself, so a virus
    scanner, search indexer or backup agent holding a transient handle makes
    it fail with ``PermissionError`` (WinError 5) even though nothing is
    wrong. A read-only destination — common when the plugin was unpacked
    from a zip that carried the attribute — fails the same way but never
    recovers on its own, so clear it before the final try.
    """
    last = None
    for attempt in range(attempts):
        try:
            os.replace(tmp_path, path)
            return
        except PermissionError as exc:
            last = exc
            if attempt == attempts - 2 and os.path.exists(path):
                # Transient-lock retries are exhausted; treat it as a
                # read-only destination for the last attempt.
                try:
                    os.chmod(path, stat.S_IWRITE | stat.S_IREAD)
                except OSError:
                    logging.debug("Could not clear read-only on %s", path)
            time.sleep(delay * (attempt + 1))
    raise last


def save_json_atomic(path, data, indent=2):
    """Write *data* as JSON via a temp file + ``os.replace``.

    A direct ``open(path, "w")`` truncates the file first, so a crash or
    I/O error mid-write destroys the previous contents (saved NMR merges,
    dialog settings). Writing to a sibling temp file and atomically
    replacing keeps the old file intact until the new one is complete.

    The temp file is removed if the write or the replace fails, so a failing
    save cannot leave a growing pile of ``*.json.tmp`` beside the real file.
    """
    tmp_path = f"{path}.tmp"
    try:
        with open(tmp_path, "w", encoding="utf-8") as f:
            json.dump(data, f, indent=indent)
        _replace_with_retry(tmp_path, path)
    except (OSError, TypeError, ValueError):
        try:
            os.remove(tmp_path)
        except OSError:
            logging.debug("Could not remove temp file %s", tmp_path)
        raise


def normalize_atom_symbol(raw: str) -> str:
    """Return a valid RDKit atom symbol for *raw*, mapping dummy labels to '*'.

    Handles:
    - Labels with a colon suffix  e.g. ``X:1`` → ``*``
    - Known dummy labels          e.g. ``DA``, ``DU``, ``BQ`` → ``*``
    - Unknown / non-periodic      e.g. ``Xx`` → ``*``
    - Normal elements             e.g. ``Fe``, ``C`` → returned as-is (capitalised)
    """
    sym = raw.strip()
    # Strip colon-suffixed labels like "X:1" or "C:2"
    if ":" in sym:
        sym = sym.split(":")[0]
    if sym.upper() in _DUMMY_SYMBOLS:
        return "*"
    sym = sym.capitalize()
    try:
        from rdkit import Chem

        if Chem.GetPeriodicTable().GetAtomicNumber(sym) <= 0:
            return "*"
    except (ImportError, RuntimeError, AttributeError, ValueError):
        return "*"
    return sym


def determine_bonds_without_dummies(mol, charge: int = 0, bond_orders: bool = True):
    """Run RDKit bond determination on *mol* (an RWMol), skipping dummy atoms.

    Non-fatal: failures are logged. Pass bond_orders=False during animation
    playback to avoid per-frame latency.
    """
    try:
        from rdkit import Chem
        from rdkit.Chem import rdDetermineBonds
        from rdkit.Geometry import Point3D  # pylint: disable=no-name-in-module

        conf = mol.GetConformer()

        # Build index map: sub_idx -> orig_idx (only real atoms)
        real_indices = [
            i
            for i in range(mol.GetNumAtoms())
            if mol.GetAtomWithIdx(i).GetSymbol() != "*"
        ]

        if not real_indices:
            return  # nothing to do

        # Build sub-molecule with only real atoms
        sub = Chem.RWMol()  # pylint: disable=no-member
        sub_conf = Chem.Conformer(len(real_indices))  # pylint: disable=no-member
        for sub_i, orig_i in enumerate(real_indices):
            sym = mol.GetAtomWithIdx(orig_i).GetSymbol()
            sub.AddAtom(Chem.Atom(sym))  # pylint: disable=no-member
            pos = conf.GetAtomPosition(orig_i)
            sub_conf.SetAtomPosition(sub_i, Point3D(pos.x, pos.y, pos.z))
        sub.AddConformer(sub_conf)

        # Bond determination on the sub-molecule
        rdDetermineBonds.DetermineConnectivity(sub)
        if bond_orders:
            try:
                rdDetermineBonds.DetermineBondOrders(sub, charge=charge)
            except (RuntimeError, ValueError) as e:
                logging.debug(
                    "DetermineBondOrders failed, falling back to connectivity: %s", e
                )

        # Copy bonds back to the original molecule
        for bond in sub.GetBonds():
            orig_i = real_indices[bond.GetBeginAtomIdx()]
            orig_j = real_indices[bond.GetEndAtomIdx()]
            mol.AddBond(orig_i, orig_j, bond.GetBondType())

    # C++ library boundary: RDKit/VTK/pyvista exceptions do not map to Python types
    except Exception as exc:  # noqa: BLE001  # pylint: disable=broad-exception-caught
        logging.debug("determine_bonds_without_dummies: non-fatal: %s", exc)


def sync_main_window_file(mw, path: str, context=None) -> None:
    """Show *path* as the main window's current file.

    The host titles its window from ``current_file_path`` but only rebuilds
    the title on demand, so setting the path alone changes nothing on screen.
    ``update_window_title`` is what the host itself calls after running a
    plugin file opener; ``context.refresh_ui()`` is only the fallback, as it
    also recomputes the 2D formula label we have no business touching.
    """
    if mw is None:
        return
    im = getattr(mw, "init_manager", None)
    if im is None:
        return
    im.current_file_path = path

    sm = getattr(mw, "state_manager", None)
    refresh = getattr(sm, "update_window_title", None) if sm is not None else None
    if not callable(refresh):
        refresh = getattr(context, "refresh_ui", None) if context is not None else None
    if callable(refresh):
        try:
            refresh()
        except (AttributeError, RuntimeError) as exc:
            logging.warning("sync_main_window_file: %s", exc)


def list_qe_output_files(directory: str) -> list[str]:
    """Sorted names of the ``.out``, ``.log`` and ``.pwo`` files in *directory*.

    Only bare filenames are returned; an empty list when the directory cannot
    be listed.
    """
    try:
        return sorted(
            f
            for f in os.listdir(directory)
            if f.lower().endswith((".out", ".log", ".pwo"))
        )
    except OSError as exc:
        logging.debug("list_qe_output_files: cannot list '%s': %s", directory, exc)
        return []


def _host_context(owner):
    """Resolve the host PluginContext via context/parent_dlg/freq_dialog/parent()."""
    if owner is None:
        return None
    seen = []
    candidate = owner
    for _ in range(4):
        if candidate is None or any(candidate is s for s in seen):
            break
        seen.append(candidate)
        context = getattr(candidate, "context", None)
        if context is not None and hasattr(context, "show_status_message"):
            return context
        for hop in ("parent_dlg", "freq_dialog", "parent_dialog"):
            nxt = getattr(candidate, hop, None)
            if nxt is not None:
                break
        else:
            parent = getattr(candidate, "parent", None)
            nxt = parent() if callable(parent) else parent
        candidate = nxt
    return None


def notify(owner, message, timeout=3000):
    """Show *message* in the host status bar, else log it. Never raises."""
    try:
        context = _host_context(owner)
    except (AttributeError, TypeError, RuntimeError) as exc:
        logging.debug("Could not resolve the status-message owner: %s", exc)
        context = None
    if context is not None:
        try:
            context.show_status_message(message, timeout)
            return True
        except (AttributeError, TypeError, RuntimeError) as exc:
            logging.warning("Status message rejected by host: %s", exc)
    logging.info("%s", message)
    return False


def cell_property_json(lattice):
    """The suite-wide ``moleditpy_cell`` record for a 3x3 lattice (Angstrom).

    The periodic plugins (the Quantum ESPRESSO Input Generator among them)
    read this molecule property. None when the lattice cannot form a cell.
    """
    rows = [[float(v) for v in row] for row in lattice]
    if any(not math.isfinite(v) for row in rows for v in row):
        return None
    (ax, ay, az), (bx, by, bz), (cx, cy, cz) = rows
    volume = (
        ax * (by * cz - bz * cy) - ay * (bx * cz - bz * cx) + az * (bx * cy - by * cx)
    )
    if abs(volume) < 1e-6:
        return None
    record = {
        "version": 1,
        "lattice": [[round(v, 8) for v in row] for row in rows],
        "origin": [0.0, 0.0, 0.0],
        "pbc": [True, True, True],
    }
    return json.dumps(record, separators=(",", ":"))


def attach_cell_to(mol, lattice, enabled=True):
    """Store *lattice* on *mol* as ``moleditpy_cell`` when enabled and valid."""
    if not enabled or mol is None or not lattice or len(lattice) != 3:
        return
    record = cell_property_json(lattice)
    if record is not None:
        mol.SetProp("moleditpy_cell", record)


def cell_actor_names():
    """The names the shared cell preview gives the box's lines and axis labels."""
    from . import cell_preview  # pylint: disable=import-outside-toplevel

    prefix = cell_preview.ACTOR_PREFIX
    names = [f"{prefix}_line_{i}" for i in range(12)]
    return names + [f"{prefix}_label_{axis}" for axis in "abc"]


def supercell(atoms, coords, lattice, repeats, isolated=False):
    """The structure repeated *repeats* (a, b, c) times, as a shared-module Cell.

    Raises ValueError for repeats that are not positive integers, for more than
    100,000 atoms, and for a lattice that cannot form a cell.
    """
    import numpy as np  # pylint: disable=import-outside-toplevel

    from .cell_model import (  # pylint: disable=import-outside-toplevel
        Cell,
        CellAtom,
        cartesian_to_fractional,
        lattice_parameters,
        make_supercell,
        normalize_element,
    )

    if not atoms or len(atoms) != len(coords):
        raise ValueError("There is no structure to repeat.")
    if not lattice or len(lattice) != 3 or cell_property_json(lattice) is None:
        raise ValueError("The output has no cell to repeat.")
    rows = np.asarray(lattice, dtype=float)
    lengths, angles = lattice_parameters(rows)
    sites = []
    for i, (sym, xyz) in enumerate(zip(atoms, coords)):
        element = normalize_element(sym)
        cart = np.asarray(xyz, dtype=float)
        sites.append(
            CellAtom(
                label=f"{element}{i + 1}",
                element=element,
                fract=cartesian_to_fractional(cart, rows),
                cart=cart,
            )
        )
    cell = Cell(
        name="structure",
        lengths=lengths,
        angles=angles,
        lattice=rows,
        atoms=tuple(sites),
        source="molecule" if isolated else "pw.x",
    )
    return make_supercell(cell, repeats)


def draw_cell_box(context, lattice, main_window=None):
    """Draw *lattice* as a box in the host's 3D view, or remove the box.

    Uses the shared periodic cell preview, the box the CIF Viewer and the
    Quantum ESPRESSO Input Generator draw. Its actor names are fixed, so a new
    box replaces the previous one. Returns whether a box was drawn.
    """
    try:
        import numpy as np  # pylint: disable=import-outside-toplevel

        from . import cell_preview  # pylint: disable=import-outside-toplevel
        from .cell_model import Cell, lattice_parameters  # pylint: disable=import-outside-toplevel
    except ImportError:
        return False
    names = cell_actor_names()
    if not lattice or len(lattice) != 3 or cell_property_json(lattice) is None:
        cell_preview.clear_cell_box(context, names, main_window)
        return False
    rows = np.asarray(lattice, dtype=float)
    lengths, angles = lattice_parameters(rows)
    cell = Cell(name="cell", lengths=lengths, angles=angles, lattice=rows, atoms=())
    drawn = bool(cell_preview.draw_cell_box(context, cell, names, main_window))
    # The camera's clipping range was set for the atoms alone; without this the
    # parts of the box outside them are cut off.
    plotter = getattr(context, "plotter", None) or getattr(main_window, "plotter", None)
    if plotter is None:
        manager = getattr(main_window, "view_3d_manager", None)
        plotter = getattr(manager, "plotter", None)
    if drawn and plotter is not None:
        try:
            plotter.reset_camera_clipping_range()
            plotter.render()
        except Exception as e:  # pylint: disable=broad-exception-caught
            # VTK boundary: renderer errors do not map to Python types
            logging.debug("Could not reset the clipping range: %s", e)
    return drawn
