"""DOS window: a density of states built from the eigenvalues pw.x printed.

Each eigenvalue is broadened with a Gaussian and weighted by its k point's
weight ``wk``. pw.x's weights sum to 2 for a non-spin-polarized run (both spins
in one channel) and to 1 per channel for a spin-polarized one, so integrating
the curve up to the Fermi level gives the number of electrons in either case.

This is an estimate from the k points of the SCF grid, not dos.x output: with
few k points the curve is coarse, and a wider broadening hides that.
"""

import csv
import logging
import math

from matplotlib.backends.backend_qtagg import (
    FigureCanvasQTAgg as FigureCanvas,
)
from matplotlib.backends.backend_qtagg import (
    NavigationToolbar2QT as NavigationToolbar,
)
from matplotlib.figure import Figure
from PySide6.QtWidgets import (
    QCheckBox,
    QDialog,
    QDoubleSpinBox,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QMessageBox,
    QPushButton,
    QVBoxLayout,
)

try:
    import numpy as np
except ImportError:  # the pure-Python loop below does the same, slower
    np = None

from .bands_analysis import reference_level
from .results import dos_available  # noqa: F401  # pylint: disable=unused-import
from .utils import get_default_export_path, notify

_COLOURS = {"none": "#1f4e9c", "up": "#1f4e9c", "down": "#c0392b"}


def energy_grid(data, sigma, points=1200):
    """Energies (eV) from below the lowest to above the highest eigenvalue."""
    values = [
        e
        for per_k in data["bands"]["eigenvalues"].values()
        for row in per_k
        for e in row
        if math.isfinite(e)  # an eigenvalue that overflowed its field is NaN
    ]
    low, high = min(values) - 5 * sigma, max(values) + 5 * sigma
    step = (high - low) / (points - 1)
    return [low + i * step for i in range(points)]


def gaussian_dos(data, energies, sigma):
    """{channel: DOS (states/eV/cell)} on *energies*, Gaussian width *sigma* (eV)."""
    weights = [p["weight"] for p in data["kpoint_list"]]
    norm = 1.0 / (sigma * math.sqrt(2 * math.pi))
    out = {}
    for channel, per_k in data["bands"]["eigenvalues"].items():
        if not per_k:
            continue
        if np is not None:
            grid = np.asarray(energies, dtype=float)[:, None]
            total = np.zeros(len(energies))
            # One k point at a time keeps memory at (grid points x bands).
            for wk, row in zip(weights, per_k):
                levels = np.asarray(row, dtype=float)
                levels = levels[np.isfinite(levels)]
                u = (grid - levels[None, :]) / sigma
                total += wk * norm * np.exp(-0.5 * u * u).sum(axis=1)
            out[channel] = [float(v) for v in total]
            continue
        dos = [0.0] * len(energies)
        for wk, row in zip(weights, per_k):
            for e in row:
                if not math.isfinite(e):
                    continue
                for i, x in enumerate(energies):
                    u = (x - e) / sigma
                    if abs(u) < 6:
                        dos[i] += wk * norm * math.exp(-0.5 * u * u)
        out[channel] = dos
    return out


def integrate(energies, dos, upto):
    """Trapezoid integral of *dos* from the first energy to *upto*."""
    total = 0.0
    for i in range(1, len(energies)):
        if energies[i] > upto:
            break
        total += 0.5 * (dos[i] + dos[i - 1]) * (energies[i] - energies[i - 1])
    return total


class DOSDialog(QDialog):
    """Plots the broadened density of states, spin down drawn below the axis."""

    def __init__(self, parent, data):
        super().__init__(parent)
        self.data = data
        self.setWindowTitle("Density of States")
        self.resize(760, 560)
        self.reference, self.reference_name = reference_level(data)
        self.energies, self.dos = [], {}

        layout = QVBoxLayout(self)
        controls = QHBoxLayout()
        controls.addWidget(QLabel("Broadening (eV):"))
        self.spin_sigma = QDoubleSpinBox()
        self.spin_sigma.setRange(0.01, 2.0)
        self.spin_sigma.setSingleStep(0.05)
        self.spin_sigma.setDecimals(2)
        self.spin_sigma.setValue(0.2)
        self.spin_sigma.valueChanged.connect(self.update_plot)
        controls.addWidget(self.spin_sigma)
        self.chk_shift = QCheckBox(
            f"Zero at the {self.reference_name}"
            if self.reference_name
            else "Zero at E_F"
        )
        self.chk_shift.setEnabled(self.reference is not None)
        self.chk_shift.setChecked(self.reference is not None)
        self.chk_shift.toggled.connect(self.update_plot)
        controls.addWidget(self.chk_shift)
        controls.addStretch()
        btn_csv = QPushButton("Export CSV...")
        btn_csv.clicked.connect(self.export_csv)
        controls.addWidget(btn_csv)
        layout.addLayout(controls)

        self.lbl_info = QLabel("")
        layout.addWidget(self.lbl_info)
        self.figure = Figure(figsize=(6, 4), dpi=100)
        self.canvas = FigureCanvas(self.figure)
        self.ax = self.figure.add_subplot(111)
        layout.addWidget(NavigationToolbar(self.canvas, self))
        layout.addWidget(self.canvas, 1)

        btn_row = QHBoxLayout()
        btn_row.addStretch()
        btn_close = QPushButton("Close")
        btn_close.clicked.connect(self.close)
        btn_row.addWidget(btn_close)
        layout.addLayout(btn_row)
        self.update_plot()

    def update_plot(self, *_args):
        """Recompute the DOS for the current broadening and redraw it."""
        sigma = self.spin_sigma.value()
        self.energies = energy_grid(self.data, sigma)
        self.dos = gaussian_dos(self.data, self.energies, sigma)
        shift = (
            self.reference
            if self.reference is not None and self.chk_shift.isChecked()
            else 0.0
        )
        xs = [e - shift for e in self.energies]
        self.ax.clear()
        for channel, dos in self.dos.items():
            ys = [-v for v in dos] if channel == "down" else dos
            label = f"spin {channel}" if channel in ("up", "down") else None
            self.ax.plot(xs, ys, color=_COLOURS[channel], linewidth=1.3, label=label)
            self.ax.fill_between(xs, ys, color=_COLOURS[channel], alpha=0.15)
        if self.reference is not None:
            self.ax.axvline(self.reference - shift, color="#888888", linestyle=":")
            counts = [
                integrate(self.energies, dos, self.reference)
                for dos in self.dos.values()
            ]
            self.lbl_info.setText(
                f"States below the {self.reference_name}: "
                + " + ".join(f"{c:.2f}" for c in counts)
                + f" (broadening {sigma:.2f} eV, {len(self.data['kpoint_list'])} k points)"
            )
        if len(self.dos) > 1:
            self.ax.axhline(0, color="#444444", linewidth=0.8)
            self.ax.legend(loc="best", fontsize=9)
        self.ax.set_xlabel("E - E_ref (eV)" if shift else "Energy (eV)")
        self.ax.set_ylabel("DOS (states/eV/cell)")
        self.ax.set_title("Density of States (from pw.x's eigenvalues)")
        self.ax.grid(True, linestyle="--", alpha=0.4)
        self.figure.tight_layout()
        self.canvas.draw()

    def export_csv(self):
        """Write the energies and the DOS of each channel (unshifted energies)."""
        owner = self.parent()
        default_path = get_default_export_path(
            getattr(owner, "file_path", ""), suffix="_dos", extension=".csv"
        )
        path, _ = QFileDialog.getSaveFileName(
            self, "Export DOS", default_path, "CSV Files (*.csv)"
        )
        if not path:
            return
        channels = list(self.dos)
        try:
            with open(path, "w", newline="", encoding="utf-8") as f:
                writer = csv.writer(f)
                writer.writerow(
                    ["Energy (eV)"]
                    + [
                        "DOS (states/eV/cell)"
                        if c == "none"
                        else f"DOS spin {c} (states/eV/cell)"
                        for c in channels
                    ]
                )
                for i, e in enumerate(self.energies):
                    writer.writerow([e] + [self.dos[c][i] for c in channels])
            notify(owner, f"Saved {path}")
        except OSError as e:
            logging.error("Writing the DOS CSV failed: %s", e)
            QMessageBox.critical(self, "Export Error", str(e))
