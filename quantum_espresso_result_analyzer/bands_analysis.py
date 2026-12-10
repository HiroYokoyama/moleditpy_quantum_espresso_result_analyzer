"""Bands window: the eigenvalues pw.x printed at each k point.

For a ``bands`` run the k points follow the path given in the input, and the
plot is a band structure along the path length. For an SCF run they are the
irreducible k points of the grid, and the plot is a per-k-point listing.
Energies can be shifted so that the Fermi level (or the highest occupied
level) is zero.
"""

import csv
import logging
import math
import os

from matplotlib.backends.backend_qtagg import (
    FigureCanvasQTAgg as FigureCanvas,
)
from matplotlib.backends.backend_qtagg import (
    NavigationToolbar2QT as NavigationToolbar,
)
from matplotlib.figure import Figure
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QMessageBox,
    QPushButton,
    QVBoxLayout,
)

from . import klabels
from .utils import get_default_export_path, notify

_SPIN_STYLE = {
    "none": ("#1f4e9c", "-"),
    "up": ("#1f4e9c", "-"),
    "down": ("#c0392b", "--"),
}


def path_distances(kpoints):
    """Cumulative distance along the k points (units of 2pi/alat)."""
    out = []
    total = 0.0
    for i, k in enumerate(kpoints):
        if i:
            total += math.dist(k, kpoints[i - 1])
        out.append(total)
    return out


def reference_level(data):
    """(energy in eV, name) of the level to put at zero, or (None, "")."""
    if data.get("fermi_energy_ev") is not None:
        return data["fermi_energy_ev"], "Fermi energy"
    if data.get("homo_ev") is not None:
        return data["homo_ev"], "highest occupied level"
    return None, ""


def band_series(bands, use_distance=True, shift=0.0):
    """{channel: (xs, [band values per band index])} ready to draw."""
    kpoints = bands["kpoints"]
    xs = path_distances(kpoints) if use_distance else list(range(1, len(kpoints) + 1))
    series = {}
    for channel, per_k in bands["eigenvalues"].items():
        if not per_k:
            continue
        # A cut-off output can leave a channel with fewer k points (or bands).
        n_k = min(len(xs), len(per_k))
        n_bands = min(len(v) for v in per_k[:n_k]) if n_k else 0
        if not n_bands:
            continue
        lines = [[per_k[k][b] - shift for k in range(n_k)] for b in range(n_bands)]
        series[channel] = (xs[:n_k], lines)
    return series


class BandsDialog(QDialog):
    """Plots the eigenvalues of each band against the k points."""

    def __init__(self, parent, data, output_path=None):
        super().__init__(parent)
        self.data = data
        self.bands = data["bands"]
        self.ibrav = klabels.bravais_index(data)
        self.axes = klabels.axes_in_alat(data)
        self.input_path, self.input_labels = self._find_input_labels(output_path)
        self.setWindowTitle("Bands")
        self.resize(760, 560)
        is_path = data.get("calculation") == "nscf/bands"
        self.reference, self.reference_name = reference_level(data)

        layout = QVBoxLayout(self)
        controls = QHBoxLayout()
        controls.addWidget(QLabel("X axis:"))
        self.combo_x = QComboBox()
        self.combo_x.addItem("Path length (2π/alat)", True)
        self.combo_x.addItem("k-point index", False)
        self.combo_x.setCurrentIndex(0 if is_path else 1)
        self.combo_x.currentIndexChanged.connect(self.update_plot)
        controls.addWidget(self.combo_x)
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

        # k-point labels along the path; a grid of an SCF run has no corners.
        labels_row = QHBoxLayout()
        self.chk_corners = QCheckBox("Path corners")
        self.chk_corners.setToolTip("Vertical lines where the k path changes direction")
        self.chk_corners.setChecked(is_path)
        self.chk_corners.toggled.connect(self.update_plot)
        labels_row.addWidget(self.chk_corners)
        labels_row.addWidget(QLabel("Labels:"))
        self.combo_labels = QComboBox()
        self.combo_labels.addItem("Names", "names")
        self.combo_labels.addItem("Coordinates (2π/alat)", "coordinates")
        self.combo_labels.addItem("None", "none")
        self.combo_labels.setToolTip(
            "Names: from the input file's K_POINTS comments, else the standard "
            "names of cubic lattices (ibrav 1-3), else the coordinates"
        )
        self.combo_labels.setCurrentIndex(0 if is_path else 2)
        self.combo_labels.currentIndexChanged.connect(self.update_plot)
        labels_row.addWidget(self.combo_labels)
        self.chk_input = QCheckBox(
            f"Names from {os.path.basename(self.input_path)}"
            if self.input_path
            else "Names from the input file"
        )
        self.chk_input.setChecked(bool(self.input_labels))
        self.chk_input.setEnabled(bool(self.input_labels))
        self.chk_input.setToolTip(
            "K_POINTS comments such as '0.5 0.5 0.5 10 ! L'"
            if self.input_labels
            else "No input file beside the output with labelled K_POINTS (*_b) found"
        )
        self.chk_input.toggled.connect(self.update_plot)
        labels_row.addWidget(self.chk_input)
        labels_row.addStretch()
        for widget in (self.chk_corners, self.combo_labels, self.chk_input):
            widget.setEnabled(widget.isEnabled() and is_path)
        layout.addLayout(labels_row)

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

    def _find_input_labels(self, output_path):
        """(input path, {k index: label}) from the first labelled input beside it."""
        n_k = len(self.bands.get("kpoints") or [])
        named = self.data.get("input_file")
        for candidate in klabels.input_candidates(output_path, named):
            if os.path.isfile(candidate):
                labels = klabels.read_input_labels(candidate, n_k)
                if labels:
                    return candidate, labels
        return None, {}

    def k_ticks(self, xs):
        """[(x, label)] for the path corners under the current options."""
        kpoints = self.bands.get("kpoints") or []
        n = min(len(xs), len(kpoints))
        if not n:
            return []
        vertices = klabels.path_vertices(kpoints[:n])
        mode = self.combo_labels.currentData()
        if mode == "none":
            return [(xs[i], "") for i in vertices]
        labels = klabels.vertex_labels(
            kpoints,
            vertices,
            mode,
            self.input_labels if self.chk_input.isChecked() else None,
            self.ibrav,
            self.axes,
        )
        return klabels.merged_ticks(xs, labels)

    def _shift(self):
        if self.reference is not None and self.chk_shift.isChecked():
            return self.reference
        return 0.0

    def update_plot(self, *_args):
        """Redraw every band, spin channels in their own colour."""
        use_distance = bool(self.combo_x.currentData())
        shift = self._shift()
        self.ax.clear()
        for channel, (xs, lines) in band_series(
            self.bands, use_distance, shift
        ).items():
            colour, style = _SPIN_STYLE.get(channel, _SPIN_STYLE["none"])
            for n, ys in enumerate(lines):
                label = None
                if n == 0 and channel in ("up", "down"):
                    label = f"spin {channel}"
                self.ax.plot(
                    xs,
                    ys,
                    color=colour,
                    linestyle=style,
                    # One dot per computed k point: the path between them is
                    # only a straight line drawn by the plot.
                    marker="o",
                    markersize=3,
                    linewidth=1.2,
                    label=label,
                )
        xs_all = None
        for xs, _lines in band_series(self.bands, use_distance, shift).values():
            xs_all = xs
            break
        if xs_all and self.chk_corners.isEnabled():
            ticks = self.k_ticks(xs_all)
            if self.chk_corners.isChecked():
                for x, _label in ticks:
                    self.ax.axvline(x, color="#999999", linewidth=0.8, zorder=0)
            if any(label for _x, label in ticks):
                self.ax.set_xticks([x for x, _label in ticks])
                self.ax.set_xticklabels([label for _x, label in ticks])
            if ticks:
                self.ax.set_xlim(xs_all[0], xs_all[-1])
        if self.reference is not None:
            level = self.reference - shift
            self.ax.axhline(level, color="#888888", linestyle=":", linewidth=1)
        if "up" in self.bands["eigenvalues"]:
            self.ax.legend(loc="best", fontsize=9)
        self.ax.set_xlabel("Path length (2π/alat)" if use_distance else "k-point index")
        self.ax.set_ylabel("E - E_ref (eV)" if shift else "Energy (eV)")
        self.ax.set_title(
            "Band Structure" if use_distance else "Eigenvalues per k point"
        )
        self.ax.grid(True, linestyle="--", alpha=0.4)
        self.figure.tight_layout()
        self.canvas.draw()

    def export_csv(self):
        """Write one row per k point and channel, one column per band (eV, unshifted)."""
        owner = self.parent()
        default_path = get_default_export_path(
            getattr(owner, "file_path", ""), suffix="_bands", extension=".csv"
        )
        path, _ = QFileDialog.getSaveFileName(
            self, "Export Bands", default_path, "CSV Files (*.csv)"
        )
        if not path:
            return
        kpoints = self.bands["kpoints"]
        distances = path_distances(kpoints)
        try:
            with open(path, "w", newline="", encoding="utf-8") as f:
                writer = csv.writer(f)
                width = max(
                    (
                        len(v)
                        for per_k in self.bands["eigenvalues"].values()
                        for v in per_k
                    ),
                    default=0,
                )
                writer.writerow(
                    ["Spin", "k index", "kx", "ky", "kz", "Path length"]
                    + [f"Band {n + 1} (eV)" for n in range(width)]
                )
                for channel, per_k in self.bands["eigenvalues"].items():
                    for i, values in enumerate(per_k):
                        k = kpoints[i] if i < len(kpoints) else ["", "", ""]
                        d = distances[i] if i < len(distances) else ""
                        writer.writerow([channel, i + 1, *k, d, *values])
            notify(owner, f"Saved {path}")
        except OSError as e:
            logging.error("Writing the bands CSV failed: %s", e)
            QMessageBox.critical(self, "Export Error", str(e))
