"""DOS window: a density of states built from the eigenvalues pw.x printed.

Each eigenvalue is broadened with a Gaussian and weighted by its k point's
weight ``wk``. pw.x's weights sum to 2 for a non-spin-polarized run (both spins
in one channel) and to 1 per channel for a spin-polarized one, so integrating
the curve up to the Fermi level gives the number of electrons in either case.

This is an estimate from the k points of the SCF grid, not dos.x output: with
few k points the curve is coarse, and a wider broadening hides that.
"""

import bisect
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

from .bandgap import band_gap
from .bands_analysis import reference_levels
from .results import dos_available  # noqa: F401  # pylint: disable=unused-import
from .utils import get_default_export_path, notify

_COLOURS = {"none": "#1f4e9c", "up": "#1f4e9c", "down": "#c0392b"}


#: Grid step as a fraction of the broadening: a Gaussian needs a few points
#: across its width, or narrow peaks are missed or come out the wrong height.
STEPS_PER_SIGMA = 5
MIN_POINTS = 1200
MAX_POINTS = 200_000
#: Grid points times levels handled at once by numpy (memory bound).
_CHUNK = 2_000_000


def _finite_levels(data):
    return [
        e
        for per_k in data["bands"]["eigenvalues"].values()
        for row in per_k
        for e in row
        if math.isfinite(e)  # an eigenvalue that overflowed its field is NaN
    ]


def energy_grid(data, sigma, points=None):
    """Energies (eV) from below the lowest to above the highest eigenvalue.

    Without *points*, the step is at most sigma/5 (at least 1200 and at most
    200 000 points). [] when no eigenvalue is finite.
    """
    values = _finite_levels(data)
    if not values:
        return []
    low, high = min(values) - 5 * sigma, max(values) + 5 * sigma
    if points is None:
        needed = math.ceil((high - low) * STEPS_PER_SIGMA / sigma) + 1
        points = min(max(MIN_POINTS, needed), MAX_POINTS)
    step = (high - low) / (points - 1)
    return [low + i * step for i in range(points)]


def _numpy_dos(energies, weights, per_k, sigma, norm):
    """gaussian_dos for one channel with numpy.

    Each level only touches the grid points within 6 sigma of it, as the
    pure-Python loop does: evaluating every level on the whole grid froze the
    window for runs with many k points and bands.
    """
    grid = np.asarray(energies, dtype=float)
    levels, level_weights = [], []
    for wk, row in zip(weights, per_k):
        values = np.asarray(row, dtype=float)
        values = values[np.isfinite(values)]
        levels.append(values)
        level_weights.append(np.full(len(values), float(wk)))
    total = np.zeros(len(grid))
    levels = np.concatenate(levels) if levels else np.zeros(0)
    level_weights = np.concatenate(level_weights) if level_weights else np.zeros(0)
    if levels.size == 0:
        return [float(v) for v in total]
    first = np.searchsorted(grid, levels - 6 * sigma, side="left")
    last = np.searchsorted(grid, levels + 6 * sigma, side="right")
    width = int((last - first).max())
    if width <= 0:
        return [float(v) for v in total]
    offsets = np.arange(width)
    chunk = max(1, _CHUNK // width)
    for start in range(0, len(levels), chunk):
        stop = start + chunk
        index = first[start:stop, None] + offsets[None, :]
        inside = index < last[start:stop, None]
        index = np.where(inside, index, 0)
        u = (grid[index] - levels[start:stop, None]) / sigma
        inside &= np.abs(u) < 6
        values = np.where(
            inside, level_weights[start:stop, None] * norm * np.exp(-0.5 * u * u), 0.0
        )
        total += np.bincount(
            index.ravel(), weights=values.ravel(), minlength=len(grid)
        )
    return [float(v) for v in total]


def gaussian_dos(data, energies, sigma):
    """{channel: DOS (states/eV/cell)} on *energies*, Gaussian width *sigma* (eV)."""
    weights = [p["weight"] for p in data["kpoint_list"]]
    norm = 1.0 / (sigma * math.sqrt(2 * math.pi))
    out = {}
    for channel, per_k in data["bands"]["eigenvalues"].items():
        if not per_k:
            continue
        if np is not None:
            out[channel] = _numpy_dos(energies, weights, per_k, sigma, norm)
            continue
        dos = [0.0] * len(energies)
        for wk, row in zip(weights, per_k):
            for e in row:
                if not math.isfinite(e):
                    continue
                first = bisect.bisect_left(energies, e - 6 * sigma)
                last = bisect.bisect_right(energies, e + 6 * sigma)
                for i in range(first, last):
                    u = (energies[i] - e) / sigma
                    if abs(u) < 6:
                        dos[i] += wk * norm * math.exp(-0.5 * u * u)
        out[channel] = dos
    return out


def count_levels(data, sigma):
    """({channel: energy}, description) of where to count the occupied states.

    The Fermi energy of a metal (each spin's own when there are two); for an
    insulator midgap between the highest occupied and lowest unoccupied
    levels (each spin's own when fixed magnetization puts one spin's LUMO
    below the other's HOMO), or 5 sigma above the highest occupied level when
    pw.x printed no lowest unoccupied one. ({}, "") when the run gives no level.
    """
    levels, name = reference_levels(data)
    homo, lumo = data.get("homo_ev"), data.get("lumo_ev")
    if data.get("fermi_energy_ev") is None and homo is not None and levels:
        if lumo is not None and math.isfinite(lumo) and lumo >= homo:
            mid = 0.5 * (homo + lumo)
            return dict.fromkeys(levels, mid), f"States below midgap ({mid:.4f} eV)"
        gap = band_gap(data)
        if gap and gap.get("inverted"):
            mids = {
                channel: 0.5 * (part["vbm"]["energy"] + part["cbm"]["energy"])
                for channel, part in gap["channels"].items()
                if part.get("vbm") and part.get("cbm") and not part.get("metal")
            }
            if mids:
                parts = ", ".join(f"spin {c} {m:.4f}" for c, m in mids.items())
                return mids, f"States below each spin's midgap ({parts} eV)"
        top = homo + 5 * sigma
        return (
            dict.fromkeys(levels, top),
            f"States up to 5σ above the highest occupied level ({top:.4f} eV)",
        )
    if not levels:
        return {}, ""
    return levels, f"States below the {name}"


def states_below(data, levels, sigma):
    """{channel: number of states below its level}, the Gaussians integrated exactly.

    Each eigenvalue e of weight w contributes w * (1 + erf((E - e)/(sigma*sqrt 2)))/2;
    eigenvalues that are not finite are left out.
    """
    weights = [p["weight"] for p in data["kpoint_list"]]
    scale = 1.0 / (sigma * math.sqrt(2.0))
    out = {}
    for channel, per_k in data["bands"]["eigenvalues"].items():
        if not per_k or channel not in levels:
            continue
        level = levels[channel]
        total = 0.0
        for wk, row in zip(weights, per_k):
            for e in row:
                if math.isfinite(e):
                    total += wk * 0.5 * (1.0 + math.erf((level - e) * scale))
        out[channel] = total
    return out


def count_text(counts):
    """"8.00", or "spin up 4.10 + spin down 3.90 = 8.00" for two channels."""
    if len(counts) == 1:
        return f"{next(iter(counts.values())):.2f}"
    parts = " + ".join(f"spin {c} {n:.2f}" for c, n in counts.items())
    return f"{parts} = {sum(counts.values()):.2f}"


def reference_columns(references, name, channels):
    """[(header, offset)] of the shifted-energy columns of the DOS CSV.

    One column when every channel has the same reference level, one per
    channel when each spin has its own Fermi energy, none without a level.
    """
    levels = {c: references[c] for c in channels if c in references}
    if not levels:
        return []
    what = name or "reference level"
    if len(set(levels.values())) == 1:
        level = next(iter(levels.values()))
        return [(f"E - {what} (eV, {what} = {level:.4f} eV)", level)]
    return [
        (f"E - E_F spin {c} (eV, E_F spin {c} = {level:.4f} eV)", level)
        for c, level in levels.items()
    ]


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
        self.references, self.reference_name = reference_levels(data)
        self.reference = next(iter(self.references.values()), None)
        self.energies, self.dos = [], {}

        layout = QVBoxLayout(self)
        controls = QHBoxLayout()
        controls.addWidget(QLabel("Gaussian σ (eV):"))
        self.spin_sigma = QDoubleSpinBox()
        self.spin_sigma.setRange(0.01, 2.0)
        self.spin_sigma.setSingleStep(0.05)
        self.spin_sigma.setDecimals(2)
        self.spin_sigma.setValue(0.2)
        self.spin_sigma.setToolTip(
            "Standard deviation of the Gaussian put on each eigenvalue"
        )
        # Redraw once the value is entered, not at every typed digit.
        self.spin_sigma.setKeyboardTracking(False)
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
        self.dos = (
            gaussian_dos(self.data, self.energies, sigma) if self.energies else {}
        )
        shifted = self.references and self.chk_shift.isChecked()
        shift = dict(self.references) if shifted else {}
        self.ax.clear()
        if not self.energies:
            self.lbl_info.setText("No finite eigenvalues to build a DOS from.")
        for channel, dos in self.dos.items():
            offset = shift.get(channel, 0.0)
            xs = [e - offset for e in self.energies]
            ys = [-v for v in dos] if channel == "down" else dos
            label = f"spin {channel}" if channel in ("up", "down") else None
            self.ax.plot(xs, ys, color=_COLOURS[channel], linewidth=1.3, label=label)
            self.ax.fill_between(xs, ys, color=_COLOURS[channel], alpha=0.15)
        if self.references and self.energies:
            levels = {
                channel: self.references[channel] - shift.get(channel, 0.0)
                for channel in self.dos
                if channel in self.references
            }
            several = len(set(levels.values())) > 1
            for channel, level in levels.items():
                colour = _COLOURS.get(channel, "#888888") if several else "#888888"
                self.ax.axvline(level, color=colour, linestyle=":")
            upto, what = count_levels(self.data, sigma)
            counts = states_below(self.data, upto, sigma)
            self.lbl_info.setText(
                f"{what}: {count_text(counts)}"
                f" (Gaussian σ {sigma:.2f} eV, {len(self.data['kpoint_list'])} k points)"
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
        """Write the energies, shifted energies and the DOS of each channel."""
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
        shifted = reference_columns(self.references, self.reference_name, channels)
        try:
            with open(path, "w", newline="", encoding="utf-8") as f:
                writer = csv.writer(f)
                writer.writerow(
                    ["Energy (eV)"]
                    + [header for header, _ in shifted]
                    + [
                        "DOS (states/eV/cell)"
                        if c == "none"
                        else f"DOS spin {c} (states/eV/cell)"
                        for c in channels
                    ]
                )
                for i, e in enumerate(self.energies):
                    writer.writerow(
                        [e]
                        + [e - level for _, level in shifted]
                        + [self.dos[c][i] for c in channels]
                    )
            notify(owner, f"Saved {path}")
        except OSError as e:
            logging.error("Writing the DOS CSV failed: %s", e)
            QMessageBox.critical(self, "Export Error", str(e))
