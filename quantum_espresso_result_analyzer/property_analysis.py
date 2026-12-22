"""Properties panel: run settings, final values, stress, magnetization, k points, timing.

Copied from the Gaussian Result Analyzer's Properties panel; the rows are the
ones a pw.x output has.
"""

from PySide6.QtWidgets import (
    QDialog,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QTabWidget,
    QVBoxLayout,
)

from .bandgap import gap_rows
from .energy_analysis import energy_rows
from .parser_electronic import RY_TO_EV
from .symmetry import space_group
from .tables import _make_table


def _space_group(data):
    """The space group of the structure shown, when spglib is installed; else None."""
    if data.get("isolated_molecule"):
        return None  # a molecule in a box: the box's group says nothing
    return space_group(data.get("atoms"), data.get("coords"), data.get("lattice"))


def property_rows(data):
    """[label, value] rows for the Properties table."""
    rows = []
    if data.get("version"):
        rows.append(["Quantum ESPRESSO version", str(data["version"])])
    if data.get("calculation"):
        rows.append(["Calculation", data["calculation"]])
    rows.append(["Status", data.get("termination_status", "")])
    rows.extend([label, value] for label, value in data.get("settings") or [])
    if data.get("symmetry"):
        rows.append(["Symmetry", data["symmetry"]])
    group = _space_group(data)
    if group:
        rows.append(
            [
                "Space group",
                (
                    f"{group['symbol']} (No. {group['number']}, {group['crystal_system']});"
                    " spglib, by element"
                ),
            ]
        )
    energy = data.get("final_energy_ry")
    if energy is not None:
        rows.append(["Total energy", f"{energy:.8f} Ry ({energy * RY_TO_EV:.6f} eV)"])
    corrected = data.get("makov_payne_energy_ry")
    if corrected is not None:
        rows.append(
            [
                "Total energy with Makov-Payne correction",
                f"{corrected:.8f} Ry ({corrected * RY_TO_EV:.6f} eV)",
            ]
        )
    if data.get("optimized_energy_ry") is not None:
        label = f"Final {data.get('optimized_quantity') or 'energy'}"
        rows.append([label, f"{data['optimized_energy_ry']:.10f} Ry"])
    bfgs = data.get("bfgs")
    if bfgs:
        rows.append(
            ["BFGS steps", f"{bfgs['steps']} ({bfgs['scf_cycles']} SCF cycles)"]
        )
    fermi = data.get("fermi_energy_ev")
    if fermi is not None:
        rows.append(["Fermi energy", f"{fermi:.4f} eV"])
    for spin, value in zip(("up", "down"), data.get("fermi_energies_ev") or []):
        rows.append([f"Fermi energy (spin {spin})", f"{value:.4f} eV"])
    if data.get("homo_ev") is not None:
        rows.append(["Highest occupied level", f"{data['homo_ev']:.4f} eV"])
    if data.get("lumo_ev") is not None:
        rows.append(["Lowest unoccupied level", f"{data['lumo_ev']:.4f} eV"])
    rows.extend(gap_rows(data))
    if data.get("total_force_ry") is not None:
        rows.append(["Total force", f"{data['total_force_ry']:.6f} Ry/Bohr"])
    if data.get("pressure_kbar") is not None:
        rows.append(["Pressure", f"{data['pressure_kbar']:.2f} kbar"])
    for axis, row in zip("xyz", data.get("stress_kbar") or []):
        rows.append(
            [
                f"Stress {axis}x {axis}y {axis}z",
                "  ".join(f"{v:9.2f}" for v in row) + " kbar",
            ]
        )
    if data.get("total_magnetization") is not None:
        text = f"{data['total_magnetization']:.2f} Bohr mag/cell"
        vector = data.get("total_magnetization_vector")
        if vector:
            text += " (length of " + " ".join(f"{v:.2f}" for v in vector) + ")"
        rows.append(["Total magnetization", text])
    if data.get("absolute_magnetization") is not None:
        rows.append(
            [
                "Absolute magnetization",
                f"{data['absolute_magnetization']:.2f} Bohr mag/cell",
            ]
        )
    atoms = data.get("atoms") or []
    for site in data.get("site_moments") or []:
        idx = site["atom_idx"]
        name = f"{atoms[idx]}{idx + 1}" if idx < len(atoms) else f"atom {idx + 1}"
        if site.get("vector"):
            moment = (
                f"|m| {site['magnetization']:.4f} ("
                + ", ".join(f"{v:.4f}" for v in site["vector"])
                + ")"
            )
        else:
            moment = f"{site['magnetization']:.4f}"
        # pw.x integrates both on a sphere around the atom: Bohr magnetons, electrons.
        rows.append(
            [f"Moment of {name}", f"{moment} Bohr mag (charge {site['charge']:.4f} e)"]
        )
    if data.get("site_moments") and data.get("site_moments_warning"):
        rows.append(["Moments note", data["site_moments_warning"]])
    missed = data.get("unconverged_scf") or []
    if missed:
        word = "cycles" if len(missed) > 1 else "cycle"
        cycles = ", ".join(str(n) for n in missed)
        rows.append(
            [
                "SCF above conv_thr",
                f"{word} {cycles}: stopped at electron_maxstep "
                "(scf_must_converge = .false.)",
            ]
        )
    if data.get("wall_time"):
        rows.append(["Wall time", data["wall_time"]])
    return rows


def kpoint_rows(data):
    """[n, kx, ky, kz, weight] rows of the k-point list (cartesian, 2pi/alat)."""
    return [
        [n, *(f"{v:.7f}" for v in p["k"]), f"{p['weight']:.7f}"]
        for n, p in enumerate(data.get("kpoint_list") or [], start=1)
    ]


def timing_rows(data):
    """[routine, called by, CPU, wall, calls] rows of the timing report."""
    return [
        [
            r["routine"],
            r["group"],
            r["cpu"],
            r["wall"],
            "" if r["calls"] is None else r["calls"],
        ]
        for r in data.get("timing") or []
    ]


class PropertiesDialog(QDialog):
    """Dialog listing the run settings and the scalar results of a pw.x run."""

    def __init__(self, parent, data):
        super().__init__(parent)
        self.setWindowTitle("Properties")
        self.resize(560, 560)

        layout = QVBoxLayout(self)
        tabs = QTabWidget()
        rows = property_rows(data)
        if rows:
            tabs.addTab(
                _make_table(["Property", "Value"], rows, weights=[2, 3]), "Summary"
            )
        else:
            tabs.addTab(QLabel("No properties found in this output."), "Summary")
        energy = energy_rows(data)
        if energy:
            tabs.addTab(_make_table(["Term", "Ry", "eV"], energy), "Energy Terms")
        kpoints = kpoint_rows(data)
        if kpoints:
            tabs.addTab(
                _make_table(
                    ["#", "kx (2π/alat)", "ky (2π/alat)", "kz (2π/alat)", "Weight"],
                    kpoints,
                ),
                f"k Points ({len(kpoints)})",
            )
        timing = timing_rows(data)
        if timing:
            tabs.addTab(
                _make_table(["Routine", "Group", "CPU", "Wall", "Calls"], timing),
                "Timing",
            )
        layout.addWidget(tabs)

        btn_row = QHBoxLayout()
        btn_row.addStretch()
        btn_close = QPushButton("Close")
        btn_close.clicked.connect(self.close)
        btn_row.addWidget(btn_close)
        layout.addLayout(btn_row)
